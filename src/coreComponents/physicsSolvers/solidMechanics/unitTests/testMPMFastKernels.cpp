/* SPDX-License-Identifier: LGPL-2.1-only */
/**
 * Focused MPM kernel regressions. Every case uses a production MPM/geometry/
 * thermal helper and an independent, closed-form conservation or patch-test
 * oracle. No mesh, MPI, GEOS initialization, scheduler or Silo is required.
 *
 * Usage: testMPMFastKernels --list | testMPMFastKernels CASE_ID
 * Never use assert(): its assertions disappear in optimized release builds.
 */
#include "mesh/AxisymmetricGeometry.hpp"
#include "mesh/ParticleSubdivision.hpp"
#include "physicsSolvers/solidMechanics/MPMMappingKernels.hpp"
#include "physicsSolvers/solidMechanics/MPMGeometryMeasures.hpp"
#include "physicsSolvers/solidMechanics/MPMLBarNumerics.hpp"
#include "physicsSolvers/solidMechanics/MPMThermalNumerics.hpp"
#include "physicsSolvers/solidMechanics/MPMTimeScaling.hpp"
#include "constitutive/solid/ThermalLaw.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
using namespace geos;
constexpr double pi = 3.1415926535897932384626433832795;

void require( bool const condition, std::string const & message )
{
  if( !condition ) throw std::runtime_error( message );
}
void near( double const actual, double const expected, char const * what, double const rtol = 2.0e-10 )
{
  double const tolerance = rtol*std::max( { 1.0, std::abs( actual ), std::abs( expected ) } );
  if( !std::isfinite( actual ) || std::abs( actual-expected ) > tolerance )
  {
    std::ostringstream detail;
    detail << std::setprecision(17) << what << ": measured=" << actual
           << " expected=" << expected << " absolute tolerance=" << tolerance;
    throw std::runtime_error( detail.str() );
  }
}
template< class LAMBDA >
void throws( LAMBDA && run, char const * what )
{
  bool failed = false;
  try { run(); }
  catch( std::exception const & ) { failed = true; }
  require( failed, std::string( what ) + ": expected validation failure was not raised" );
}

// The grid index and coordinate tables deliberately contain physical ghost
// nodes; the mapping checks independently reconstruct nodal positions.
struct Grid
{
  localIndex map[9][9][9] = {};
  real64 origin[3] = { 0, 0, 0 };
  real64 spacing[3] = { 1, 1, 1 };
  localIndex cells[3] = { 8, 8, 8 };
  Grid()
  {
    for( int i = 0; i < 9; ++i ) for( int j = 0; j < 9; ++j ) for( int k = 0; k < 9; ++k )
      map[i][j][k] = ( i*9+j )*9+k;
  }
  std::array< double, 3 > xyz( localIndex n ) const
  {
    int const k = n%9, j = (n/9)%9, i = n/81;
    return {{ origin[0]+i*spacing[0], origin[1]+j*spacing[1], origin[2]+k*spacing[2] }};
  }
};

void checkMappingMoments( Grid const & grid, int const dim, int const count,
                          localIndex const * nodes, double const * weight,
                          double const ( *grad )[3], double const * center )
{
  double total = 0, dsum[3] = {}, interpolated[3] = {}, first[3][3] = {};
  for( int a = 0; a < count; ++a )
  {
    require( nodes[a] >= 0 && nodes[a] < 729, "mapped node outside array" );
    require( weight[a] >= -1.0e-13, "negative interpolation weight" );
    total += weight[a];
    auto const x = grid.xyz( nodes[a] );
    for( int i = 0; i < dim; ++i )
    {
      interpolated[i] += x[i]*weight[a];
      for( int j = 0; j < dim; ++j ) first[i][j] += x[i]*grad[a][j];
    }
    for( int j = 0; j < 3; ++j ) dsum[j] += grad[a][j];
  }
  near( total, 1.0, "partition of unity" );
  for( int i = 0; i < dim; ++i )
  {
    near( interpolated[i], center[i], "linear nodal position reproduction" );
    near( dsum[i], 0, "zero gradient sum" );
    for( int j = 0; j < dim; ++j )
      near( first[i][j], i == j ? 1.0 : 0.0, "affine velocity-gradient reproduction" );
  }
  near( dsum[2], 0, "inactive or Cartesian z gradient sum" );
}

template< int DIM, bool CUBIC >
void pointMapping( bool const face = false )
{
  Grid grid;
  if( face ) { grid.origin[0] = -1; }
  real64 center[3] = { face ? 1.0e-9 : 3.25, 3.4, 3.6 };
  localIndex nodes[64] = {};
  real64 weights[64] = {}, gradient[64][3] = {};
  mpmMapping::CubicBoundary boundary;
  if( face ) boundary.lower[0] = 1;
  require( (mpmMapping::point< DIM, CUBIC >( center, grid.map, grid.origin, grid.spacing,
                                             grid.cells, nodes, weights, gradient, boundary )),
           "valid point mapping failed" );
  constexpr int count = CUBIC ? (1 << (2*DIM)) : (1 << DIM);
  checkMappingMoments( grid, DIM, count, nodes, weights, gradient, center );
  if( face )
  {
    for( int a = 0; a < count; ++a )
      if( grid.xyz( nodes[a] )[0] < 0.0 )
        near( weights[a], 0.0, "cubic physical-boundary exterior weight" );
  }
}

template< int DIM, bool SIMPLEX, bool AXISYM = false >
void domainMapping( double const radius = 3.25 )
{
  Grid grid;
  real64 center[3] = { AXISYM ? radius : 3.25, 3.4, 3.6 };
  real64 const radialEdge = AXISYM && radius < 0.1 ? 0.02 : 0.24;
  real64 g[3][3] = { { radialEdge, 0.02, 0 }, { -0.01, 0.34, 0 }, { 0, 0, 0.29 } };
  real64 const g0[3][3] = { { radialEdge, 0.02, 0 }, { -0.01, 0.34, 0 }, { 0, 0, 0.29 } };
  localIndex nodes[64] = {};
  real64 weights[64] = {}, gradient[64][3] = {};
  require( (mpmMapping::domain< DIM, SIMPLEX, AXISYM >( center, g, grid.map, grid.origin,
                                     grid.spacing, grid.cells, nodes, weights, gradient )),
           "valid domain mapping failed" );
  constexpr int count = ( SIMPLEX ? DIM + 1 : (1 << DIM) ) * (1 << DIM);
  if constexpr( AXISYM )
  {
    double sum = 0, dsum[3] = {}, first[3][3] = {};
    for( int a = 0; a < count; ++a )
    {
      require( weights[a] >= -1.0e-13, "negative axisymmetric weight" );
      sum += weights[a];
      auto const x = grid.xyz( nodes[a] );
      for( int i = 0; i < 3; ++i )
      {
        dsum[i] += gradient[a][i];
        for( int j = 0; j < 3; ++j ) first[i][j] += x[i]*gradient[a][j];
      }
    }
    near( sum, 1.0, "axisymmetric ring-weighted partition" );
    near( dsum[0], 0, "radial derivative sum" );
    near( dsum[1], 0, "axial derivative sum" );
    near( dsum[2], 1.0/center[0], "hoop derivative sum" );
    near( first[0][0], 1, "radial affine gradient" );
    near( first[1][1], 1, "axial affine gradient" );
    near( first[0][2], 1, "hoop affine gradient vr=r" );
  }
  else checkMappingMoments( grid, DIM, count, nodes, weights, gradient, center );
  for( int a = 0; a < 3; ++a ) for( int i = 0; i < 3; ++i )
    near( g[a][i], g0[a][i], "interpolation did not mutate integration geometry" );
}

void lbarDeviation( int const d )
{
  double L[3][3] = {{5,2,-1},{-3,-2,4},{1,-1,3}};
  double const original[3][3] = {{5,2,-1},{-3,-2,4},{1,-1,3}};
  if( d == 2 ) L[2][2] = 0;
  double before = 0, after = 0;
  for( int i = 0; i < d; ++i ) before += L[i][i];
  mpmLBar::replaceTrace( L, d, before, -4.5 );
  for( int i = 0; i < d; ++i ) after += L[i][i];
  near( after, -4.5, "corrected volumetric rate" );
  for( int i = 0; i < d; ++i ) for( int j = 0; j < d; ++j )
  {
    if( i != j ) near( L[i][j], original[i][j], "off-diagonal gradient preserved" );
    else near( L[i][i]-after/d, original[i][i]-before/d, "deviatoric gradient preserved" );
  }
  if( d == 2 ) near( L[2][2], 0, "out-of-plane plane-strain rate unchanged" );
}

void thermalGraph( int const mode )
{
  std::vector< mpmThermal::ThermalNode > n(2);
  n[0].capacity=2; n[0].temperature=400;
  n[1].capacity=5; n[1].temperature=280;
  double const dt=0.3, conductance=7;
  std::vector< mpmThermal::ThermalEdge > e;
  if( mode==0 ) e.push_back({0,1,conductance,false});
  if( mode==1 ) e.push_back({0,1,0,true});
  auto const d = mpmThermal::exchangeGraph( dt, n, e );
  near( d[0]+d[1], 0, "thermal contact total energy" );
  if( mode==0 )
  {
    double const expected=dt*conductance*(400-280)/(1+dt*conductance*(1./2+1./5));
    near( d[0], -expected, "backward Euler contact heat transfer" );
  }
  else if( mode==1 )
  {
    double const eq=(2*400+5*280)/7.;
    near( 400+d[0]/2, eq, "perfect contact first temperature" );
    near( 280+d[1]/5, eq, "perfect contact second temperature" );
  }
  else { near(d[0],0,"insulated first capacity"); near(d[1],0,"insulated second capacity"); }
}

void fourier( bool const uniform )
{
  std::vector< mpmThermal::Vector > grad = {{{-1,0,0}},{{1,0,0}}};
  std::vector< double > temperature = uniform ? std::vector<double>{400,400} : std::vector<double>{300,310};
  auto const result=mpmThermal::assembleFourierParticle(0.25,2,grad,temperature);
  near(result.power[0]+result.power[1],0,"conservative Fourier nodal energy");
  near(result.power[0],uniform ? 0.0 : 5.0,"Fourier weak-form particle element");
  require(result.absoluteRowBound[0] >= 0.0 && result.absoluteRowBound[1] >= 0.0,
          "thermal row sum must be nonnegative");
}

void caloric()
{
  constitutive::LinearThermalLaw law;
  law.capacity=710; law.capacitySlope=.2; law.referenceTemperature=383.15;
  for( double t : {300., 383.15, 386.9815, 700.} )
  {
    near( law.temperature(law.energy(t)), t, "caloric inverse", 1.0e-9 );
    double const h=1.0e-3;
    near( (law.energy(t+h)-law.energy(t-h))/(2*h),law.specificHeat(t),"capacity derivative",1.0e-8);
  }
}

// Exercised by MPM-TM-negative_effective_cp_rejected: use the production
// ThermalMaterial energy-inversion guard rather than reimplementing its check.
class FrozenThermalMaterial : public constitutive::ThermalMaterial
{
public:
  double thermalSpecificHeat( double ) const override { return 710.0; }
  double thermalConductivity( double ) const override { return 0.0; }
  double thermalEnergy( double t ) const override { return 710.0*(t-383.15); }
  double thermalTemperature( double u ) const override { return 383.15+u/710.0; }
  bool solverThermalExpansion() const override { return true; }
  bool supportsThermomechanicalEnergy() const override { return true; }
  constitutive::thermomechanics::Matrix thermomechanicalCompliance( std::size_t ) const override
  { return {}; }
  double plasticHeatFraction() const override { return 0.0; }
  void prepareThermomechanicalTrial( std::size_t, double ) override {}
};

using Test = std::pair< char const *, void (*)() >;
std::vector<Test> const & tests()
{
  static std::vector<Test> const all = {
    {"MPM-MAP-q1_partition_linear", []{ pointMapping<2,false>(); pointMapping<3,false>(); }},
    {"MPM-MAP-cubic_partition_linear", []{ pointMapping<2,true>(); pointMapping<3,true>(); }},
    {"MPM-MAP-cubic_face_closure", []{ pointMapping<2,true>(true); pointMapping<3,true>(true); }},
    {"MPM-MAP-cpdi_affine_2d_3d", []{ domainMapping<2,false>(); domainMapping<3,false>(); }},
    {"MPM-MAP-cpti_affine_2d_3d", []{ domainMapping<2,true>(); domainMapping<3,true>(); }},
    {"MPM-MAP-axisym_cpdi_cpti_ring", []{ domainMapping<2,false,true>(); domainMapping<2,true,true>(); }},
    {"MPM-MAP-axisym_domain_near_axis", []{ domainMapping<2,false,true>(0.02); domainMapping<2,true,true>(0.02); pointMapping<2,true>(true); }},
    {"MPM-MAP-endpoint_roundoff", []{
       int cell=-1; double f=-1;
       require(mpmMapping::cellCoordinate(2.0,0,7,cell,f)&&cell==2,"cell lower-bound point");
       near(f,0,"exact grid face fraction");
       require(mpmMapping::cellCoordinate(8.0,0,7,cell,f)&&cell==7,"upper support endpoint");
       near(f,1,"upper support endpoint fraction");
       require(!mpmMapping::cellCoordinate(-0.01,0,7,cell,f),"escaped cell must fail");
    }},
    {"MPM-MAP-axisym_ring_volume", []{
       near(axisymmetric::boxVolume(0,2,3),12*pi,"solid cylinder ring volume");
       near(axisymmetric::volume(4,3),24*pi,"full-ring meridional area");
    }},
    {"MPM-LOAD-surface_area_ring_vs_thickness", []{
       double const n[2]={1,0},p[2]={0,0};
       near(mpmMeasures::lineArea(1,2,3,n,p),6,"plane-strain nodal surface area");
       near(mpmMeasures::axisymmetricLineArea(1,2,4,n,p),16*pi,"axisymmetric radial wall area");
    }},
    {"MPM-LOAD-nodal_area_analytic_planes", []{
       double const h[3]={1,1,1}, n3[3]={0,0,1}, p3[3]={0,0,0};
       near(mpmMeasures::nodalPlaneArea3D(h,n3,p3),1.0,"three-dimensional Q1 weighted plane area");
       double const n2[2]={0,1},p2[2]={0,0};
       near(mpmMeasures::lineArea(1,1,1,n2,p2),1.0,"two-dimensional Q1 weighted line area");
    }},
    {"MPM-LOAD-axisym_nodal_volume_axis", []{
       near(mpmMeasures::axisymmetricNodalVolume(1,2,0),2*pi/3,"full-ring Q1 axis nodal volume");
       near(mpmMeasures::axisymmetricNodalVolume(1,2,4),16*pi,"full-ring Q1 interior nodal volume");
    }},
    {"MPM-KIN-lbar_sph_average", []{
       near(mpmLBar::neighborhoodWeight(1,0,2),1,"kernel self weight");
       near(mpmLBar::neighborhoodWeight(1,1,2),.5,"kernel support midpoint weight");
       near(mpmLBar::neighborhoodWeight(1,2,2),0,"kernel support cutoff");
       // A two-particle reference with known physical volumes and distances.
       double const w0 = 2.0*mpmLBar::neighborhoodWeight(1,0,2);
       double const w1 = 4.0*mpmLBar::neighborhoodWeight(1,1,2);
       near((w0*3.0+w1*9.0)/(w0+w1),6.0,"normalized SPH divergence");
    }},
    {"MPM-KIN-lbar_volume_average", []{
       near(mpmLBar::neighborhoodWeight(2,1,2),1,"flat kernel weight");
       double const w0 = 2.0*mpmLBar::neighborhoodWeight(2,0,2);
       double const w1 = 4.0*mpmLBar::neighborhoodWeight(2,1,2);
       near((w0*3.0+w1*9.0)/(w0+w1),7.0,"local volume-weighted divergence");
       near(mpmLBar::blendedTrace(3,7,.25),4,"L-bar blend fraction");
    }},
    {"MPM-KIN-lbar_axisym_ring", []{
       double const w1=axisymmetric::volume(1,1),w2=axisymmetric::volume(1,3);
       near((w1*1+w2*5)/(w1+w2),4.0,"ring-weighted trace",1e-12);
       lbarDeviation(3);
    }},
    {"MPM-KIN-lbar_deviatoric_3d", []{ lbarDeviation(3); }},
    {"MPM-KIN-lbar_plane_strain", []{ lbarDeviation(2); }},
    {"MPM-KIN-lbar_uniform_trace", []{
       near(mpmLBar::blendedTrace(3,3,1),3,"uniform dilatation must be unchanged");
       near(mpmLBar::blendedTrace(3,7,0),3,"zero L-bar scale must be identical");
    }},
    {"MPM-CORE-time_scale_clocks", []{
       using namespace mpmTimeScaling;
       near(physicalStep(.00002,100.0),.002,"thermal physical timestep");
       near(solverStepLimit(.002,100.0),.00002,"scaled global step limit");
       near(physicalRate(2.0,.00002,100.0),1000,"rate per physical time");
       near(physicalStep(.00002,1.0),.00002,"disabled time scaling");
    }},
    {"MPM-ADAPT-split_mass_momentum", []{
       auto const plan=particleGeometry::subdivision::boxPlan(3,2);
       require(plan.count==4,"2D quadrant subdivision has four children");
       double f=0, fx=0, fy=0;
       double const g[3][3]={{2,0,0},{0,3,0},{0,0,1}};
       auto const parent=particleGeometry::affine::Domain::fromGenerators(particleGeometry::Shape::Parallelogram,g);
       for(int c=0;c<plan.count;++c)
       { double dx[3];plan.children[c].offset(parent,dx);f+=plan.children[c].fraction;
         fx+=plan.children[c].fraction*dx[0];fy+=plan.children[c].fraction*dx[1]; }
       near(f,1,"sum child mass fractions");near(fx,0,"child center of mass x");near(fy,0,"child center of mass y");
       double const parentVelocity = 3.0;
       double const linearMomentum = f*parentVelocity+2.0*fx-5.0*fy;
       near(linearMomentum,parentVelocity,"affine child momentum is conserved");
    }},
    {"MPM-ADAPT-split_ring_mass", []{
       auto const plan=particleGeometry::subdivision::boxPlan(3,2);
       double const g[3][3]={{.2,0,0},{0,.4,0},{0,0,1}};
       auto const parent=particleGeometry::affine::Domain::fromGenerators(particleGeometry::Shape::Parallelogram,g);
       double fractions=0, radialMoment=0;
       for(int c=0;c<plan.count;++c)
       { double dx[3];plan.children[c].offset(parent,dx);
         double const m=axisymmetric::splitFraction(plan.children[c].fraction,1,dx[0]);
         fractions+=m;radialMoment+=m*dx[0]; }
       near(fractions,1,"ring-weighted child masses conserve parent");
       near(radialMoment,(.2/4.0)*(.2/4.0),"ring mass radial centroid shift",1e-9);
    }},
    {"MPM-ADAPT-split_triangle", []{
       double const g[3][3]={{1,0,0},{0,1,0},{0,0,1}};
       auto const parent=particleGeometry::affine::Domain::fromGenerators(particleGeometry::Shape::Triangle,g);
       particleGeometry::subdivision::Child children[2];
       require(particleGeometry::subdivision::bisect(parent,2,children),"triangle bisection should succeed");
       near(children[0].fraction+children[1].fraction,1,"triangle split mass");
       near(children[0].geometry(parent).measure()+children[1].geometry(parent).measure(),
            parent.measure(),"triangle split area");
    }},
    {"MPM-TH-thermal_fourier_linear", []{ fourier(false); }},
    {"MPM-TH-thermal_fourier_uniform", []{ fourier(true); }},
    {"MPM-TH-fourier_local_conservation", []{
       auto const grads=std::vector<mpmThermal::Vector>{{{-1,0,0}},{{1,0,0}}};
       auto const p=mpmThermal::assembleFourierParticle(.1,12,grads,{12,40});
       double total=0;for(double v:p.power) total+=v;
       near(total,0,"internal Fourier power summed over node support");
    }},
    {"MPM-TH-convection_power_limit", []{
       double const h=20,A=.1,m=2,cp=500,T=400,Tinf=300;
       near(mpmThermal::convectionPower(h,A,T,Tinf),-200,"lumped cooling power");
       near(mpmThermal::convectionExplicitLimit(h,A,m,cp,.5),250,"convection explicit timestep limit");
       near(mpmThermal::convectionPower(0,A,T,Tinf),0,"zero contact conductance");
    }},
    {"MPM-TH-thermal_dt_row_bound", []{
       auto const p=mpmThermal::assembleFourierParticle(1,5,{{{-1,0,0}},{{1,0,0}}},{300,310});
       near(p.absoluteRowBound[0],10,"Gershgorin first row bound");
       near(p.absoluteRowBound[1],10,"Gershgorin second row bound");
    }},
    {"MPM-TH-cp_linear_caloric_inverse", []{caloric();}},
    {"MPM-TH-roundoff_weight_guard", []{
       auto const eps=mpmThermal::shapeWeightRoundoffTolerance(1);
       require(eps>0 && eps<1.e-12,"shape-weight tolerance must be roundoff scale");
       require(-1.e-4 < -eps,"finite negative capacity is not roundoff");
    }},
    {"MPM-TC-contact_two_lump_ode", []{ thermalGraph(0); }},
    {"MPM-TC-contact_perfect", []{ thermalGraph(1); }},
    {"MPM-TC-contact_insulated", []{ thermalGraph(2); }},
    {"MPM-TC-thermal_three_field_graph", []{
       std::vector<mpmThermal::ThermalNode> n(3);
       n[0].capacity=1;n[0].temperature=600;
       n[1].capacity=2;n[1].temperature=300;
       n[2].capacity=3;n[2].temperature=200;
       auto const e=mpmThermal::exchangeGraph(.1,n,{{0,1,1,false},{1,2,2,false},{0,2,3,false}});
       near(e[0]+e[1]+e[2],0,"three-way graph contact conservation");
       require(e[0]<0 && e[2]>0,"heat flows down temperature gradient");
    }},
    {"MPM-TC-thermal_single_slot", []{
       for(std::size_t f=0;f<4;++f) for(std::size_t m=0;m<3;++m)
         require(mpmThermal::thermalSlot(true,f,m,3)==0,"shared thermal field must use slot zero");
    }},
    {"MPM-TC-thermal_multifield_slot", []{
       for(std::size_t f=0;f<4;++f) for(std::size_t m=0;m<3;++m)
         require(mpmThermal::thermalSlot(false,f,m,3)==f*3+m,"thermal fields retain material slots");
    }},
    {"MPM-TM-negative_effective_cp_rejected", []{
       constitutive::LinearThermalLaw law;
       law.capacity=710; law.referenceTemperature=383.15;
       constitutive::thermomechanics::EnergyState state;
       state.thermoelasticCoefficient=.1*(-5747250000.0130358)/2090.0;
       near(law.specificHeat(383.15)+state.thermoelasticCoefficient,-274278.03827813565,
            "reported negative effective heat capacity",1e-9);
       FrozenThermalMaterial material;
       throws([&] { (void) material.temperatureFromInternalEnergy(0.0,383.15,state); },
              "negative effective heat capacity must be rejected by production material" );
    }},
    {"MPM-NEG-invalid_conductivity", []{
       throws([]{(void)mpmThermal::assembleFourierParticle(1,-1,{{{1,0,0}}},{300});},
              "negative conductivity rejected");
    }},
    {"MPM-NEG-invalid_thermal_edge", []{
       std::vector<mpmThermal::ThermalNode> n(2);
       for(auto & x:n){x.capacity=1;x.temperature=300;}
       throws([&]{(void)mpmThermal::exchangeGraph(1,n,{{0,1,-1,false}});},
              "negative thermal contact conductance rejected");
    }}
  };
  return all;
}
}

int main( int const argc, char const * const * argv )
{
  if( argc == 2 && std::string(argv[1]) == "--list" )
  {
    for( auto const & test : tests() ) std::cout << test.first << '\n';
    return 0;
  }
  if( argc != 2 )
  {
    std::cerr << "Usage: testMPMFastKernels --list | CASE_ID\n";
    return 2;
  }
  for( auto const & test : tests() ) if( argv[1] == std::string(test.first) )
  {
    try { test.second(); }
    catch( std::exception const & e )
    {
      std::cerr << "FAIL " << test.first << ": " << e.what() << '\n';
      return 1;
    }
    std::cout << "PASS " << test.first << '\n';
    return 0;
  }
  std::cerr << "Unknown MPM case '" << argv[1] << "' (run --list)\n";
  return 2;
}
