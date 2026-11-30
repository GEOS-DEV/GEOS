/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2016-2024 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2024 TotalEnergies
 * Copyright (c) 2018-2024 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2023-2024 Chevron
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

// Source includes
#include "constitutive/ConstitutiveManager.hpp"
#include "constitutive/solid/porosity/BiotPorosity.hpp"
#include "dataRepository/xmlWrapper.hpp"

// TPL includes
#include <gtest/gtest.h>
#include <conduit.hpp>

using namespace geos;
using namespace ::geos::constitutive;

namespace
{

/// Strong compaction: the volumetric strain increment (-3e-3) is larger than the reference porosity (1e-4)
real64 constexpr referencePorosity = 1.0e-4;
real64 constexpr volumetricStrainIncrement = -3.0e-3;

/// Porosity and derivatives after the compaction
struct PorosityUpdate
{
  real64 porosity;
  real64 dPorosity_dVolStrain;
  real64 dPorosity_dPressure;
  real64 dPorosity_dTemperature;
};

/// One BiotPorosity model, created from an input string, with one element and one quadrature point
struct BiotPorosityFixture
{
  explicit BiotPorosityFixture( string const & minimumPorosityAttribute ):
    rootGroup( "root", node ),
    constitutiveManager( "constitutive", &rootGroup ),
    disc( "discretization", &rootGroup )
  {
    string const inputStream =
      "<Constitutive>"
      "  <BiotPorosity name=\"porosity\" defaultReferencePorosity=\"" + std::to_string( referencePorosity ) + "\" "
      "                defaultGrainBulkModulus=\"1e27\" " + minimumPorosityAttribute + "/>"
      "</Constitutive>";

    xmlWrapper::xmlDocument xmlDocument;
    xmlWrapper::xmlResult xmlResult = xmlDocument.loadString( inputStream );
    GEOS_ERROR_IF( !xmlResult, "XML parsed with errors" );
    xmlWrapper::xmlNode xmlConstitutiveNode = xmlDocument.getChild( "Constitutive" );
    constitutiveManager.processInputFileRecursive( xmlDocument, xmlConstitutiveNode );
    constitutiveManager.postInputInitializationRecursive();

    disc.resize( 1 );
    model = &constitutiveManager.getConstitutiveRelation< BiotPorosity >( "porosity" );
    model->allocateConstitutiveData( disc, 1 );

    // reference state
    model->getPorosity_n()( 0, 0 ) = referencePorosity;
  }

  /// Apply the compaction to the point (0, 0) with the porosity update of the model.
  /// It runs on the host: call it before the first kernel that uses the model (CHAI does not know about later host writes).
  PorosityUpdate compact() const
  {
    BiotPorosity::KernelWrapper wrapper = model->createKernelUpdates();
    wrapper.updateBiotCoefficientAndAssignModuli( 0, 3.0e9, 2.0e9 );   // Biot coefficient = 1 - 3e9 / 1e27
    real64 strainIncrement[6]{};
    strainIncrement[0] = strainIncrement[1] = strainIncrement[2] = volumetricStrainIncrement / 3.0;
    PorosityUpdate u{};
    wrapper.updateFromPressureTemperatureAndStrain( 0, 0, 0.0, 0.0, strainIncrement,
                                                    u.dPorosity_dVolStrain, u.dPorosity_dPressure, u.dPorosity_dTemperature );
    u.porosity = wrapper.getPorosity( 0, 0 );
    return u;
  }

  conduit::Node node;
  dataRepository::Group rootGroup;
  ConstitutiveManager constitutiveManager;
  dataRepository::Group disc;
  BiotPorosity * model = nullptr;
};

} // namespace

TEST( BiotPorosityTests, linearUpdateWithoutBound )
{
  BiotPorosityFixture f( "" );
  PorosityUpdate const u = f.compact();

  // the linear update is not bounded
  EXPECT_NEAR( u.porosity, referencePorosity + volumetricStrainIncrement, 1e-15 );
  EXPECT_DOUBLE_EQ( u.dPorosity_dVolStrain, 1.0 );
}

TEST( BiotPorosityTests, positivePorosityIsAccepted )
{
  BiotPorosityFixture f( "" );
  EXPECT_NO_THROW( f.model->saveConvergedState() );
}

TEST( BiotPorosityTests, negativePorosityIsAnInputError )
{
  BiotPorosityFixture f( "" );

  // a converged state with a negative porosity stops the simulation
  PorosityUpdate const u = f.compact();
  ASSERT_LT( u.porosity, 0.0 );
  EXPECT_THROW( f.model->saveConvergedState(), InputError );
}

TEST( BiotPorosityTests, minimumPorosityBoundsThePorosity )
{
  real64 constexpr minimumPorosity = 1.0e-6;
  BiotPorosityFixture f( "minimumPorosity=\"" + std::to_string( minimumPorosity ) + "\"" );
  PorosityUpdate const u = f.compact();

  // the porosity stays at the bound and its derivatives vanish
  EXPECT_DOUBLE_EQ( u.porosity, minimumPorosity );
  EXPECT_DOUBLE_EQ( u.dPorosity_dVolStrain, 0.0 );
  EXPECT_DOUBLE_EQ( u.dPorosity_dPressure, 0.0 );
  EXPECT_DOUBLE_EQ( u.dPorosity_dTemperature, 0.0 );

  // the simulation continues
  EXPECT_NO_THROW( f.model->saveConvergedState() );
}

TEST( BiotPorosityTests, boundMustBeInZeroOne )
{
  EXPECT_THROW( BiotPorosityFixture f( "minimumPorosity=\"-1e-6\"" ), InputError );
  EXPECT_THROW( BiotPorosityFixture f( "minimumPorosity=\"1.5\"" ), InputError );
}
