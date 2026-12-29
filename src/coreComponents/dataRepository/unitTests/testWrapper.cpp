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
#include "dataRepository/Group.hpp"
#include "dataRepository/Wrapper.hpp"

// TPL includes
#include <gtest/gtest.h>
#include <conduit.hpp>

using namespace geos;
using namespace dataRepository;

template< typename T >
class WrapperSetGet : public ::testing::Test
{
public:
  WrapperSetGet():
    m_node(),
    m_group( "root", m_node ),
    m_wrapper( "wrapper", m_group ),
    m_wrapperBase( m_wrapper )
  {}

  void testSizedFromParent( int const value )
  {
    {
      Wrapper< T > & rval = m_wrapper.setSizedFromParent( value );
      EXPECT_EQ( value, m_wrapper.sizedFromParent() );
      EXPECT_EQ( &rval, &m_wrapper );
    }

    {
      WrapperBase & rval = m_wrapperBase.setSizedFromParent( value );
      EXPECT_EQ( value, m_wrapperBase.sizedFromParent() );
      EXPECT_EQ( &rval, &m_wrapperBase );
    }
  }

  void testRestartFlags( RestartFlags const value )
  {
    {
      Wrapper< T > & rval = m_wrapper.setRestartFlags( value );
      EXPECT_EQ( value, m_wrapper.getRestartFlags() );
      EXPECT_EQ( &rval, &m_wrapper );
    }

    {
      WrapperBase & rval = m_wrapperBase.setRestartFlags( value );
      EXPECT_EQ( value, m_wrapperBase.getRestartFlags() );
      EXPECT_EQ( &rval, &m_wrapperBase );
    }
  }

  void testPlotLevel( PlotLevel const value )
  {
    {
      Wrapper< T > & rval = m_wrapper.setPlotLevel( value );
      EXPECT_EQ( value, m_wrapper.getPlotLevel() );
      EXPECT_EQ( &rval, &m_wrapper );
    }

    {
      WrapperBase & rval = m_wrapperBase.setPlotLevel( value );
      EXPECT_EQ( value, m_wrapperBase.getPlotLevel() );
      EXPECT_EQ( &rval, &m_wrapperBase );
    }
  }

  void testInputFlags( InputFlags const value )
  {
    {
      Wrapper< T > & rval = m_wrapper.setInputFlag( value );
      EXPECT_EQ( value, m_wrapper.getInputFlag() );
      EXPECT_EQ( &rval, &m_wrapper );
    }

    {
      WrapperBase & rval = m_wrapperBase.setInputFlag( value );
      EXPECT_EQ( value, m_wrapperBase.getInputFlag() );
      EXPECT_EQ( &rval, &m_wrapperBase );
    }
  }

  void testDescription( string const & value )
  {
    {
      Wrapper< T > & rval = m_wrapper.setDescription( value );
      EXPECT_EQ( value, m_wrapper.getDescription() );
      EXPECT_EQ( &rval, &m_wrapper );
    }

    {
      WrapperBase & rval = m_wrapperBase.setDescription( value );
      EXPECT_EQ( value, m_wrapperBase.getDescription() );
      EXPECT_EQ( &rval, &m_wrapperBase );
    }
  }

private:
  conduit::Node m_node;
  Group m_group;
  Wrapper< T > m_wrapper;
  WrapperBase & m_wrapperBase;
};

using WrapperSetGetTypes = ::testing::Types< int, array1d< real64 >, void *, std::function< void (void) > >;

TYPED_TEST_SUITE( WrapperSetGet, WrapperSetGetTypes, );

TYPED_TEST( WrapperSetGet, SizedFromParent )
{
  this->testSizedFromParent( true );
  this->testSizedFromParent( false );
}

TYPED_TEST( WrapperSetGet, RestartFlags )
{
  this->testRestartFlags( RestartFlags::NO_WRITE );
  this->testRestartFlags( RestartFlags::WRITE_AND_READ );
}

TYPED_TEST( WrapperSetGet, PlotLevel )
{
  this->testPlotLevel( PlotLevel::LEVEL_0 );
  this->testPlotLevel( PlotLevel::LEVEL_1 );
}

TYPED_TEST( WrapperSetGet, InputFlag )
{
  this->testInputFlags( InputFlags::OPTIONAL );
  this->testInputFlags( InputFlags::REQUIRED );
}

TYPED_TEST( WrapperSetGet, Description )
{
  this->testDescription( "First description." );
  this->testDescription( "Second description." );
}

class WrapperLimitsTest : public ::testing::Test
{
protected:
  WrapperLimitsTest():
    m_node(),
    m_group( "Problem", m_node )
  {}

  template< typename T >
  Wrapper< T > & makeWrapper( string const & name )
  {
    return m_group.template registerWrapper< T >( name );
  }

  conduit::Node m_node;
  Group m_group;
};

TEST_F( WrapperLimitsTest, IsLimitableTrait )
{
  static_assert( wrapperLimits::is_limitable_v< integer >, "integer must be limitable" );
  static_assert( wrapperLimits::is_limitable_v< real64 >, "real64 must be limitable" );
  static_assert( wrapperLimits::is_limitable_v< array1d< integer > >, "array1d< integer > must be limitable" );
  static_assert( wrapperLimits::is_limitable_v< array2d< real64 > >, "array2d< real64 > must be limitable" );
  static_assert( wrapperLimits::is_limitable_v< array3d< integer > >, "array3d< integer > must be limitable" );

  static_assert( std::is_same< wrapperLimits::limit_value_type_t< real64 >, real64 >::value, "" );
  static_assert( std::is_same< wrapperLimits::limit_value_type_t< array1d< real64 > >, real64 >::value, "" );
  static_assert( std::is_same< wrapperLimits::limit_value_type_t< array2d< integer > >, integer >::value, "" );
}

TEST_F( WrapperLimitsTest, ScalarSetGet )
{
  auto & w = makeWrapper< real64 >( "scalar" );
  w.setLimits( wrapperLimits::inclusive( 0.0 ), wrapperLimits::exclusive( 1.0 ), wrapperLimits::LimitsMode::Error );

  ASSERT_TRUE( w.getMinBound().has_value() );
  ASSERT_TRUE( w.getMaxBound().has_value() );
  EXPECT_DOUBLE_EQ( w.getMinBound()->value, 0.0 );
  EXPECT_TRUE( w.getMinBound()->isInclusive );
  EXPECT_DOUBLE_EQ( w.getMaxBound()->value, 1.0 );
  EXPECT_FALSE( w.getMaxBound()->isInclusive );
  EXPECT_EQ( w.getLimitsMode(), wrapperLimits::LimitsMode::Error );
}

TEST_F( WrapperLimitsTest, Array1dSetGet )
{
  auto & w = makeWrapper< array1d< real64 > >( "array1d" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );

  ASSERT_TRUE( w.getMinBound().has_value() );
  ASSERT_TRUE( w.getMaxBound().has_value() );
  EXPECT_DOUBLE_EQ( w.getMinBound()->value, 0.0 );
  EXPECT_DOUBLE_EQ( w.getMaxBound()->value, 1.0 );
  EXPECT_EQ( w.getLimitsMode(), wrapperLimits::LimitsMode::Error );
}

TEST_F( WrapperLimitsTest, ScalarValidateInRange )
{
  auto & w = makeWrapper< real64 >( "scalar" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );
  w.reference() = 0.5;
  EXPECT_NO_THROW( w.validateLimits() );
}

TEST_F( WrapperLimitsTest, ScalarValidateBelowMinThrows )
{
  auto & w = makeWrapper< real64 >( "scalar" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );
  w.reference() = -0.1;
  EXPECT_THROW( w.validateLimits(), InputError );
}

TEST_F( WrapperLimitsTest, ScalarValidateAboveMaxThrows )
{
  auto & w = makeWrapper< real64 >( "scalar" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );
  w.reference() = 1.1;
  EXPECT_THROW( w.validateLimits(), InputError );
}

TEST_F( WrapperLimitsTest, ScalarValidateInclusiveBoundary )
{
  auto & w = makeWrapper< real64 >( "scalar" );
  w.setLimits( wrapperLimits::inclusive( 0.0 ), wrapperLimits::inclusive( 1.0 ), wrapperLimits::LimitsMode::Error );

  w.reference() = 0.0;
  EXPECT_NO_THROW( w.validateLimits() );

  w.reference() = 1.0;
  EXPECT_NO_THROW( w.validateLimits() );
}

TEST_F( WrapperLimitsTest, ScalarValidateExclusiveBoundary )
{
  auto & w = makeWrapper< real64 >( "scalar" );
  w.setLimits( wrapperLimits::exclusive( 0.0 ), wrapperLimits::exclusive( 1.0 ), wrapperLimits::LimitsMode::Error );

  w.reference() = 0.0;
  EXPECT_THROW( w.validateLimits(), InputError );

  w.reference() = 0.5;
  EXPECT_NO_THROW( w.validateLimits() );

  w.reference() = 1.0;
  EXPECT_THROW( w.validateLimits(), InputError );
}

TEST_F( WrapperLimitsTest, Array1dValidateAllInRange )
{
  auto & w = makeWrapper< array1d< real64 > >( "array1d" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );

  array1d< real64 > & data = w.reference();
  data.resize( 4 );
  data[ 0 ] = 0.0;
  data[ 1 ] = 0.25;
  data[ 2 ] = 0.75;
  data[ 3 ] = 1.0;

  EXPECT_NO_THROW( w.validateLimits() );
}

TEST_F( WrapperLimitsTest, Array1dValidateOutOfRange )
{
  auto & w = makeWrapper< array1d< real64 > >( "array1d" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );

  array1d< real64 > & data = w.reference();
  data.resize( 4 );
  data[ 0 ] = 0.5;
  data[ 1 ] = 0.5;
  data[ 2 ] = 42.0;
  data[ 3 ] = 0.5;

  EXPECT_THROW( w.validateLimits(), InputError );
}

TEST_F( WrapperLimitsTest, Array1dValidateEmpty )
{
  auto & w = makeWrapper< array1d< real64 > >( "array1d" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );

  EXPECT_NO_THROW( w.validateLimits() );
}

TEST_F( WrapperLimitsTest, Array2dValidateAllInRange )
{
  auto & w = makeWrapper< array2d< real64 > >( "array2d" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );

  array2d< real64 > & data = w.reference();
  data.resize( 2, 3 );
  data( 0, 0 ) = 0.1;
  data( 0, 1 ) = 0.2;
  data( 0, 2 ) = 0.4;
  data( 1, 0 ) = 0.6;
  data( 1, 1 ) = 0.8;
  data( 1, 2 ) = 0.9;

  EXPECT_NO_THROW( w.validateLimits() );
}

TEST_F( WrapperLimitsTest, Array2dValidateOutOfRange )
{
  auto & w = makeWrapper< array2d< real64 > >( "array2d" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );

  array2d< real64 > & data = w.reference();
  data.resize( 2, 3 );
  data( 0, 0 ) = 0.5;
  data( 0, 1 ) = 0.5;
  data( 0, 2 ) = 0.5;
  data( 1, 0 ) = 4000.0;
  data( 1, 1 ) = 0.5;
  data( 1, 2 ) = 0.5;

  EXPECT_THROW( w.validateLimits(), InputError );
}

TEST_F( WrapperLimitsTest, Array2dValidateEmpty )
{
  auto & w = makeWrapper< array2d< real64 > >( "array2d" );
  w.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Error );

  EXPECT_NO_THROW( w.validateLimits() );
}

// ---------------------------------------------------------------------------------------------------------
// Constrained Wrapper members (C++20 concepts): availability and behaviour.
// ---------------------------------------------------------------------------------------------------------

template< typename W >
constexpr bool canGetDefaultValue = requires( W const & w ) { w.getDefaultValue(); };

template< typename W, typename V >
constexpr bool canSetDefaultValue = requires( W & w, V const & v ) { w.setDefaultValue( v ); };

template< typename W, typename V >
constexpr bool canSetApplyDefaultValue = requires( W & w, V const & v ) { w.setApplyDefaultValue( v ); };

TEST( WrapperConstraints, defaultValueApiAvailability )
{
  // Types with a default value.
  static_assert( canGetDefaultValue< Wrapper< int > > );
  static_assert( canSetDefaultValue< Wrapper< real64 >, real64 > );
  static_assert( canSetApplyDefaultValue< Wrapper< string >, string > );
  static_assert( canSetApplyDefaultValue< Wrapper< array1d< real64 > >, real64 > );
  static_assert( std::is_same_v< DefaultValueType< array2d< integer > >, integer > );

  // Types without a default value: Wrapper< T > still instantiates, the members are just unavailable.
  static_assert( !canGetDefaultValue< Wrapper< void * > > );
  static_assert( !canSetDefaultValue< Wrapper< void * >, NoDefaultValue > );
  static_assert( !canSetApplyDefaultValue< Wrapper< std::function< void( void ) > >, NoDefaultValue > );
  static_assert( std::is_same_v< DefaultValueType< void * >, NoDefaultValue > );
}

TEST( WrapperConstraints, referenceAsViewReturnTypes )
{
  // Viewable types return their view, other types a reference to the wrapped object.
  static_assert( std::is_same_v< decltype( std::declval< Wrapper< array1d< real64 > > & >().referenceAsView() ),
                                 arrayView1d< real64 > > );
  static_assert( std::is_same_v< decltype( std::declval< Wrapper< array1d< real64 > > const & >().referenceAsView() ),
                                 arrayView1d< real64 const > > );
  static_assert( std::is_same_v< decltype( std::declval< Wrapper< int > & >().referenceAsView() ), int & > );
  static_assert( std::is_same_v< decltype( std::declval< Wrapper< int > const & >().referenceAsView() ), int const & > );
}

TEST_F( WrapperLimitsTest, setApplyDefaultValueScalarAndArray )
{
  Wrapper< real64 > & scalar = makeWrapper< real64 >( "scalar" );
  scalar.setApplyDefaultValue( 2.5 );
  EXPECT_EQ( scalar.reference(), 2.5 );
  EXPECT_EQ( scalar.getDefaultValue(), 2.5 );

  Wrapper< array1d< integer > > & array = makeWrapper< array1d< integer > >( "array" );
  array.reference().resize( 4 );
  array.setApplyDefaultValue( 7 );
  EXPECT_EQ( array.getDefaultValue(), 7 );
  for( integer const v : array.reference() )
  {
    EXPECT_EQ( v, 7 );
  }

  // setDefaultValue does not touch the data.
  scalar.setDefaultValue( 1.0 );
  EXPECT_EQ( scalar.reference(), 2.5 );
  EXPECT_EQ( scalar.getDefaultValue(), 1.0 );
}

TEST_F( WrapperLimitsTest, scalarLikeWrappersAreNotSizedFromParent )
{
  EXPECT_EQ( makeWrapper< real64 >( "r" ).sizedFromParent(), 0 );
  EXPECT_EQ( makeWrapper< string >( "s" ).sizedFromParent(), 0 );
  EXPECT_EQ( makeWrapper< Path >( "p" ).sizedFromParent(), 0 );
  EXPECT_EQ( makeWrapper< R1Tensor >( "t" ).sizedFromParent(), 0 );
  EXPECT_EQ( makeWrapper< array1d< real64 > >( "a" ).sizedFromParent(), 1 );
}

TEST_F( WrapperLimitsTest, copyDataAssignsWhenPossible )
{
  Wrapper< array1d< real64 > > & src = makeWrapper< array1d< real64 > >( "src" );
  Wrapper< array1d< real64 > > & dst = makeWrapper< array1d< real64 > >( "dst" );
  src.reference().resize( 3 );
  src.reference().setValues< serialPolicy >( 4.0 );
  dst.copyData( src );
  ASSERT_EQ( dst.reference().size(), 3 );
  EXPECT_EQ( dst.reference()[ 2 ], 4.0 );
}

template< typename W >
constexpr bool canSetLimits = requires( W & w ) { w.setLimits( std::nullopt, std::nullopt ); };

template< typename W >
constexpr bool canGetBounds = requires( W const & w ) { w.getMinBound(); w.getMaxBound(); };

TEST( WrapperConstraints, limitsApiAvailability )
{
  static_assert( canSetLimits< Wrapper< real64 > > && canGetBounds< Wrapper< real64 > > );
  static_assert( canSetLimits< Wrapper< array2d< integer > > > && canGetBounds< Wrapper< array2d< integer > > > );

  static_assert( !canSetLimits< Wrapper< string > > && !canGetBounds< Wrapper< string > > );
  static_assert( !canSetLimits< Wrapper< array1d< string > > > && !canGetBounds< Wrapper< array1d< string > > > );
  static_assert( !canSetLimits< Wrapper< void * > > && !canGetBounds< Wrapper< void * > > );

  // Non-limitable types store no bounds at all.
  static_assert( std::is_empty_v< wrapperLimits::Limits< string > > );
  static_assert( !std::is_empty_v< wrapperLimits::Limits< real64 > > );
  static_assert( wrapperLimits::Limitable< array1d< real32 > > && !wrapperLimits::Limitable< R1Tensor > );
}

TEST_F( WrapperLimitsTest, limitsStringAndValidation )
{
  Wrapper< real64 > & scalar = makeWrapper< real64 >( "limited" );
  EXPECT_EQ( scalar.getLimitsString(), "" );
  scalar.setLimits( 0.0, 1.0 );
  EXPECT_EQ( scalar.getLimitsString(), "[0, 1]" );

  // Not limitable: no limits string and validateLimits() is a no-op.
  Wrapper< string > & str = makeWrapper< string >( "notLimited" );
  str.reference() = "anything";
  EXPECT_EQ( str.getLimitsString(), "" );
  EXPECT_NO_THROW( str.validateLimits() );

  // Indicative mode never throws.
  scalar.setLimits( 0.0, 1.0, wrapperLimits::LimitsMode::Indicative );
  scalar.reference() = 5.0;
  EXPECT_NO_THROW( scalar.validateLimits() );
}
