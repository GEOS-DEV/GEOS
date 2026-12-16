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

#include "mainInterface/initialization.hpp"
#include "physicsSolvers/multiphysics/CoupledReservoirAndWellKernels.hpp"

#include <gtest/gtest.h>

using namespace geos;

/// Count the perforations with crossflow for a fixed set of component perforation rates
integer countCrossflowPerforations( bool const isProducer )
{
  localIndex constexpr numPerforations = 5;
  integer constexpr numComps = 3;

  // a positive rate is from the reservoir into the well
  real64 const rates[numPerforations][numComps] = { { 1.0, 2.0, 3.0 },
    { -1.0, -2.0, -3.0 },
    { 0.0, -1.0, 0.0 },
    { -1.0, -1.0, -1.0 },
    { 0.0, 0.0, 0.0 } };
  integer const isOpen[numPerforations] = { 1, 1, 1, 0, 1 };

  conduit::Node node;
  dataRepository::Group root( "root", node );
  PerforationData perforationData( "perforationData", &root );
  perforationData.registerField< fields::well::compPerforationRate >( "testCrossflowDetection" ).
    reference().resizeDimension< 1 >( numComps );
  perforationData.resize( numPerforations );

  arrayView2d< real64 > const compPerfRate = perforationData.getField< fields::well::compPerforationRate >();
  arrayView1d< integer > const perfStatus = perforationData.getField< fields::perforation::perforationStatus >();
  for( localIndex iperf = 0; iperf < numPerforations; ++iperf )
  {
    perfStatus[iperf] = isOpen[iperf];
    for( integer ic = 0; ic < numComps; ++ic )
    {
      compPerfRate[iperf][ic] = rates[iperf][ic];
    }
  }

  return coupledReservoirAndWellKernels::CrossflowDetectionKernel::
           launch< geos::parallelDevicePolicy<> >( numComps, isProducer, perforationData );
}

TEST( CrossflowDetection, producerCountsOpenPerforationsFlowingIntoReservoir )
{
  EXPECT_EQ( countCrossflowPerforations( true ), 2 );
}

TEST( CrossflowDetection, injectorCountsOpenPerforationsFlowingIntoWell )
{
  EXPECT_EQ( countCrossflowPerforations( false ), 1 );
}

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );
  geos::basicSetup( argc, argv );
  int const result = RUN_ALL_TESTS();
  geos::basicCleanup();
  return result;
}
