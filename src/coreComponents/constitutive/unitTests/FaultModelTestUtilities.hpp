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

/**
 * @file FaultModelTestUtilities.hpp
 * @brief Fixture and finite-difference helpers shared by the unit tests of the fault constitutive models
 *        (contact laws, hydraulic aperture and fracture permeability models).
 */

#ifndef GEOS_CONSTITUTIVE_UNITTESTS_FAULTMODELTESTUTILITIES_HPP_
#define GEOS_CONSTITUTIVE_UNITTESTS_FAULTMODELTESTUTILITIES_HPP_

#include "constitutive/ConstitutiveManager.hpp"
#include "dataRepository/xmlWrapper.hpp"
#include "functions/FunctionManager.hpp"

#include <gtest/gtest.h>
#include <conduit.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>

namespace geos
{
namespace testing
{

/**
 * @brief Fixture owning a ConstitutiveManager and a FunctionManager filled from an XML string.
 *
 * All the kernel wrappers are evaluated on the host, on one element (index 0).
 */
class FaultModelTestBase : public ::testing::Test
{
protected:

  FaultModelTestBase()
    : m_parent( std::make_unique< dataRepository::Group >( "parent", m_node ) ),
    m_functionManager( std::make_unique< FunctionManager >( FunctionManager::catalogName(), m_parent.get() ) ),
    m_constitutiveManager( std::make_unique< constitutive::ConstitutiveManager >(
                             constitutive::ConstitutiveManager::groupKeyStruct::constitutiveModelsString(), m_parent.get() ) ),
    m_discretization( std::make_unique< dataRepository::Group >( "discretization", m_parent.get() ) )
  {
    m_discretization->resize( 1 );
  }

  /**
   * @brief Read the Functions and Constitutive blocks of an XML string, without the constitutive post-input initialization
   * @param xmlInput the XML string
   */
  void readInput( string const & xmlInput )
  {
    xmlWrapper::xmlDocument xmlDocument;
    xmlWrapper::xmlResult const xmlResult = xmlDocument.loadString( xmlInput );
    ASSERT_TRUE( xmlResult ) << "XML parsed with errors: " << xmlResult.description() << " at offset " << xmlResult.offset;

    // The functions are read first: some models look their table up in postInputInitialization
    xmlWrapper::xmlNode xmlFunctionNode = xmlDocument.getChild( "Functions" );
    if( !xmlFunctionNode.empty() )
    {
      m_functionManager->processInputFileRecursive( xmlDocument, xmlFunctionNode );
      m_functionManager->postInputInitializationRecursive();
    }

    xmlWrapper::xmlNode xmlConstitutiveNode = xmlDocument.getChild( "Constitutive" );
    m_constitutiveManager->processInputFileRecursive( xmlDocument, xmlConstitutiveNode );
  }

  /**
   * @brief Read an XML string and run the constitutive post-input initialization
   * @param xmlInput the XML string
   */
  void initializeInput( string const & xmlInput )
  {
    readInput( xmlInput );
    m_constitutiveManager->postInputInitializationRecursive();
  }

  /**
   * @brief Get a model and allocate its data for one element with one quadrature point
   * @tparam MODEL the model type
   * @param name the model name
   * @return the model
   */
  template< typename MODEL >
  MODEL & allocateModel( string const & name )
  {
    MODEL & model = m_constitutiveManager->getConstitutiveRelation< MODEL >( name );
    model.allocateConstitutiveData( *m_discretization, 1 );
    return model;
  }

  /**
   * @brief Get a model without allocating its data
   * @tparam MODEL the model type
   * @param name the model name
   * @return the model
   */
  template< typename MODEL >
  MODEL & getModel( string const & name )
  {
    return m_constitutiveManager->getConstitutiveRelation< MODEL >( name );
  }

  conduit::Node m_node;
  std::unique_ptr< dataRepository::Group > m_parent;
  std::unique_ptr< FunctionManager > m_functionManager;
  std::unique_ptr< constitutive::ConstitutiveManager > m_constitutiveManager;
  std::unique_ptr< dataRepository::Group > m_discretization;
};

/**
 * @brief Fourth-order central finite difference of a scalar function
 * @param f the function
 * @param x the evaluation point
 * @param h the step, the function being evaluated at x - 2h, x - h, x + h and x + 2h
 * @return ( f( x - 2h ) - 8 f( x - h ) + 8 f( x + h ) - f( x + 2h ) ) / ( 12 h )
 */
template< typename FUNC >
real64 centralDifference( FUNC && f, real64 const x, real64 const h )
{
  return ( f( x - 2.0 * h ) - 8.0 * f( x - h ) + 8.0 * f( x + h ) - f( x + 2.0 * h ) ) / ( 12.0 * h );
}

/**
 * @brief Check that two values agree to a relative tolerance, with an absolute floor
 * @param actual the value under test
 * @param expected the reference value
 * @param relTol the relative tolerance, applied to the larger magnitude
 * @param absTol the absolute tolerance
 * @param name a label printed on failure
 */
inline void expectClose( real64 const actual,
                         real64 const expected,
                         real64 const relTol,
                         real64 const absTol,
                         string const & name )
{
  SCOPED_TRACE( name );
  real64 const tol = relTol * std::max( std::abs( actual ), std::abs( expected ) ) + absTol;
  EXPECT_LE( std::abs( actual - expected ), tol ) << "actual = " << actual << ", expected = " << expected;
}

/**
 * @brief Compare an analytical Jacobian with a finite-difference one, entry by entry, with a tolerance
 *        relative to the largest entry of both matrices (so that zero entries are checked too)
 * @param analytical the analytical Jacobian
 * @param finiteDifference the finite-difference Jacobian
 * @param relTol the relative tolerance
 * @param name a label printed on failure
 * @param absTol an absolute floor, for the rounding error of the finite differences when the whole matrix is (nearly) zero
 */
template< int M, int N >
void checkJacobian( real64 const ( &analytical )[M][N],
                    real64 const ( &finiteDifference )[M][N],
                    real64 const relTol,
                    string const & name,
                    real64 const absTol = 0.0 )
{
  real64 scale = 0.0;
  for( int i = 0; i < M; ++i )
  {
    for( int j = 0; j < N; ++j )
    {
      scale = std::max( scale, std::max( std::abs( analytical[i][j] ), std::abs( finiteDifference[i][j] ) ) );
    }
  }
  for( int i = 0; i < M; ++i )
  {
    for( int j = 0; j < N; ++j )
    {
      SCOPED_TRACE( name + " entry [" + std::to_string( i ) + "][" + std::to_string( j ) + "]" );
      EXPECT_LE( std::abs( analytical[i][j] - finiteDifference[i][j] ), relTol * scale + absTol )
        << "analytical = " << analytical[i][j] << ", finite difference = " << finiteDifference[i][j];
    }
  }
}

/**
 * @brief Bound on the rounding error of centralDifference: the stencil sums values of magnitude @p value,
 *        and contracted (fused multiply-add) arithmetic leaves a few ulps of them even for a constant function
 * @param value the magnitude of the function values
 * @param h the step
 * @return a bound on the rounding error of the finite difference
 */
inline real64 finiteDifferenceRoundingError( real64 const value, real64 const h )
{
  return 100.0 * std::numeric_limits< real64 >::epsilon() * std::abs( value ) / h;
}

} // namespace testing
} // namespace geos

#endif // GEOS_CONSTITUTIVE_UNITTESTS_FAULTMODELTESTUTILITIES_HPP_
