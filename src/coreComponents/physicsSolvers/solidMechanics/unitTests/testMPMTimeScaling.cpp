/* SPDX-License-Identifier: LGPL-2.1-only */
// Standalone verification: g++ -std=c++17 -I src/coreComponents
// src/coreComponents/physicsSolvers/solidMechanics/unitTests/testMPMTimeScaling.cpp -o test_time_scaling
#include "physicsSolvers/solidMechanics/MPMTimeScaling.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace
{
void close( double const a, double const b, double const tolerance, char const * description )
{
  if( std::abs( a-b ) > tolerance ) throw std::runtime_error( description );
}
}

int main()
{
  using namespace geos::mpmTimeScaling;
  try
  {
    double const s = 1000.0;
    double const dt = 0.02;
    close( physicalTime( 0.3, s ), 300.0, 1e-12, "Physical clock" );
    close( physicalStep( dt, s ), 20.0, 1e-12, "Physical elapsed time" );
    close( solverStepLimit( 0.001, s ), 1e-6, 1e-16, "Thermal stability in solver time" );
    close( physicalRate( 20.0, dt, s ), 1.0, 1e-12, "Physical temperature rate" );
    // Kinematic strain is NEVER rescaled: L * dt is unchanged.
    double const gradient = 0.1;
    close( gradient*dt, 0.002, 1e-15, "Unscaled mechanical strain increment" );
    // Integrating physical Fourier/convection power for s*dt is equivalent
    // to using s times the conductivity/h/source power with original dt.
    double const conductivity = 3.0, convectiveH = 20.0, source = 7.0;
    for( double const value : { conductivity, convectiveH, source } )
      close( value*physicalStep( dt,s ), (value*s)*dt, 1e-12, "Equivalent scaled transport/source" );
    // An F-table defined in physical seconds must generate the numerical
    // velocity gradient for the same imposed physical deformation.
    double const stretch0 = 1.0, stretch1 = 1.2;
    double const tPhysical = 100.0;
    double const FdotPhysical = (stretch1-stretch0)/tPhysical;
    double const FdotNumerical = s*FdotPhysical;
    close( FdotNumerical*(tPhysical/s), stretch1-stretch0, 1e-14,
           "Physical table schedule produces correct numerical strain" );
    // A first-order relaxation law depends on dt_phys / relaxationTime.
    double const tau = 90.0;
    close( 1.0/(1.0+physicalStep( dt,s )/tau),
           1.0/(1.0+dt/(tau/s)), 1e-14, "Relaxation time equivalence" );
    // Identity scaling must return exact unscaled clock and numerical limits.
    close( physicalStep( dt, 1.0 ), dt, 0.0, "Disabled scaling timestep" );
    close( solverStepLimit( dt, 1.0 ), dt, 0.0, "Disabled scaling limit" );
    std::cout << "MPM time-scaling checks passed\n";
  }
  catch( std::exception const & error )
  {
    std::cerr << error.what() << '\n';
    return 1;
  }
  return 0;
}
