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
#include "codingUtilities/traits.hpp"
#include "common/Path.hpp"

// TPL includes
#include <gtest/gtest.h>

// System includes
#include <memory>
#include <set>
#include <sstream>

using namespace geos;
using namespace geos::traits;



IS_VALID_EXPRESSION( HasOperatorPlusEquals, T, std::declval< T & >() += T() );
TEST( testGeosxTraits, HasOperatorPlusEquals )
{
  static_assert( HasOperatorPlusEquals< int >, "Should be true." );
  static_assert( HasOperatorPlusEquals< string >, "Should be true." );

  static_assert( !HasOperatorPlusEquals< int const >, "Should be false." );
  static_assert( !HasOperatorPlusEquals< stdVector< int > >, "Should be false." );
}

IS_VALID_EXPRESSION_2( HasOperatorPlusEquals2, T, U, std::declval< T & >() += std::declval< U >() );
TEST( testGeosxTraits, HasOperatorPlusEquals2 )
{
  static_assert( HasOperatorPlusEquals2< double, int >, "Should be true." );
  static_assert( HasOperatorPlusEquals2< double, int const >, "Should be true." );
  static_assert( HasOperatorPlusEquals2< string, string >, "Should be true." );

  static_assert( !HasOperatorPlusEquals2< double const, int >, "Should be false." );
  static_assert( !HasOperatorPlusEquals2< R1Tensor, string >, "Should be false." );
  static_assert( !HasOperatorPlusEquals2< stdVector< int >, int >, "Should be false." );
}

HAS_MEMBER_FUNCTION_NO_RTYPE( at, 55 );
TEST( testGeosxTraits, HasMemberFunction_at )
{
  static_assert( HasMemberFunction_at< string >, "Should be true." );
  static_assert( HasMemberFunction_at< stdVector< int > >, "Should be true." );
  static_assert( HasMemberFunction_at< stdVector< double > >, "Should be true." );
  static_assert( HasMemberFunction_at< stdMap< int, string > >, "Should be true." );
  static_assert( HasMemberFunction_at< stdUnorderedMap< int, string > >, "Should be true." );

  static_assert( !HasMemberFunction_at< int >, "Should be false." );
  static_assert( !HasMemberFunction_at< stdMap< string, string > >, "Should be false." );
  static_assert( !HasMemberFunction_at< array1d< localIndex > >, "Should be false." );
}

HAS_MEMBER_FUNCTION_NO_RTYPE( insert,
                              std::declval< typename CLASS::const_iterator >(),
                              std::declval< typename CLASS::value_type >() );
TEST( testGeosxTraits, HasMemberFunction_insert )
{
  static_assert( HasMemberFunction_insert< stdVector< int > >, "Should be true." );
  static_assert( HasMemberFunction_insert< stdMap< string, int > >, "Should be true." );
  static_assert( HasMemberFunction_insert< std::list< stdVector< int > > >, "Should be true." );

  static_assert( !HasMemberFunction_insert< int >, "Should be false." );
  static_assert( !HasMemberFunction_insert< stdArray< int, 5 > >, "Should be false." );
}


TEST( testGeosxTraits, HasAlias_value_type )
{
  static_assert( HasAlias_value_type< array1d< double > >, "Should be true." );
  static_assert( HasAlias_value_type< array5d< array1d< R1Tensor > > >, "Should be true." );
  static_assert( HasAlias_value_type< stdVector< int > >, "Should be true." );
  static_assert( HasAlias_value_type< stdMap< string, string > >, "Should be true." );

  static_assert( !HasAlias_value_type< int >, "Should be false." );
  static_assert( !HasAlias_value_type< double >, "Should be false." );
}

TEST( testGeosxTraits, Pointer )
{
  static_assert( std::is_same< Pointer< int >, int * >::value, "Should be true." );
  static_assert( std::is_same< Pointer< R1Tensor >, R1Tensor * >::value, "Should be true." );
  static_assert( std::is_same< Pointer< stdVector< double > >, double * >::value, "Should be true." );
  static_assert( std::is_same< Pointer< string >, char * >::value, "Should be true." );
  static_assert( std::is_same< Pointer< array3d< string > >, string * >::value, "Should be true." );
  static_assert( std::is_same< Pointer< SortedArray< float > >, float const * >::value, "Should be true." );

  static_assert( std::is_same< ConstPointer< int >, int const * >::value, "Should be true." );
  static_assert( std::is_same< ConstPointer< R1Tensor >, R1Tensor const * >::value, "Should be true." );
  static_assert( std::is_same< ConstPointer< stdVector< double > >, double const * >::value, "Should be true." );
  static_assert( std::is_same< ConstPointer< string >, char const * >::value, "Should be true." );
  static_assert( std::is_same< ConstPointer< array3d< string > >, string const * >::value, "Should be true." );
  static_assert( std::is_same< ConstPointer< SortedArray< float > >, float const * >::value, "Should be true." );
}

TEST( testGeosxTraits, HasMemberFunction_data )
{
  static_assert( HasMemberFunction_data< array1d< double > >, "Should be true." );
  static_assert( HasMemberFunction_data< array5d< array1d< R1Tensor > > >, "Should be true." );
  static_assert( HasMemberFunction_data< stdVector< int > >, "Should be true." );

  static_assert( !HasMemberFunction_data< stdMap< string, string > >, "Should be false." );
  static_assert( !HasMemberFunction_data< int >, "Should be false." );
  static_assert( !HasMemberFunction_data< double >, "Should be false." );
}

TEST( testGeosxTraits, HasMemberFunction_size )
{
  static_assert( HasMemberFunction_size< array1d< double > >, "Should be true." );
  static_assert( HasMemberFunction_size< array5d< array1d< R1Tensor > > >, "Should be true." );
  static_assert( HasMemberFunction_size< stdVector< int > >, "Should be true." );
  static_assert( HasMemberFunction_size< stdMap< string, string > >, "Should be true." );

  static_assert( !HasMemberFunction_size< int >, "Should be false." );
  static_assert( !HasMemberFunction_size< double >, "Should be false." );
}

TEST( testGeosxTraits, HasMemberFunction_resize )
{
  static_assert( HasMemberFunction_resize< array1d< double > >, "Should be true." );
  static_assert( HasMemberFunction_resize< array5d< array1d< R1Tensor > > >, "Should be true." );
  static_assert( HasMemberFunction_resize< stdVector< int > >, "Should be true." );
  static_assert( HasMemberFunction_resize< ArrayOfArrays< int > >, "Should be true." );
  static_assert( HasMemberFunction_resize< ArrayOfSets< int > >, "Should be true." );

  static_assert( !HasMemberFunction_resize< stdMap< string, string > >, "Should be false." );
  static_assert( !HasMemberFunction_resize< int >, "Should be false." );
  static_assert( !HasMemberFunction_resize< double >, "Should be false." );

}

TEST( testGeosxTraits, CanStreamInto )
{
  static_assert( CanStreamInto< std::istringstream, int >, "Should be true." );
  static_assert( CanStreamInto< std::istringstream, double >, "Should be true." );
  static_assert( CanStreamInto< std::istringstream, string >, "Should be true." );

  static_assert( !CanStreamInto< std::istringstream, array1d< double > >, "Should be false." );
  static_assert( !CanStreamInto< std::istringstream, stdVector< int > >, "Should be false." );
}

TEST( testGeosxTraits, is_tensorT )
{
  static_assert( is_tensorT< R1Tensor >, "Should be true." );

  static_assert( !is_tensorT< int >, "Should be false." );
  static_assert( !is_tensorT< double >, "Should be false." );
  static_assert( !is_tensorT< void >, "Should be false." );
}


TEST( testGeosxTraits, is_string )
{
  static_assert( is_string< string >, "Should be true." );

  static_assert( !is_string< int >, "Should be false." );
  static_assert( !is_string< double >, "Should be false." );
  static_assert( !is_string< void >, "Should be false." );
}

TEST( testGeosxTraits, is_array )
{
  static_assert( is_array< array1d< int > >, "Should be true." );

  static_assert( !is_array< int >, "Should be false." );
  static_assert( !is_array< double >, "Should be false." );
  static_assert( !is_array< void >, "Should be false." );
}


struct Foo
{
  Foo & operator=( Foo const & ) = default;
  int m_value;
};

struct Bar
{
  Bar & operator=( Bar const & ) = delete;
  int m_value;
};

struct LvalueAssignable
{
  LvalueAssignable & operator=( LvalueAssignable const & ) & = default;
};

struct RvalueAssignable
{
  RvalueAssignable & operator=( RvalueAssignable const & ) && = default;
};

struct ForwardingAssignable
{
  template< typename U >
  ForwardingAssignable & operator=( U && )
  { return *this; }
};

enum enumFoo
{
  blah,
  yada
};

enum class enumClassFoo
{
  blah,
  yada
};

TEST( testGeosxTraits, hasCopyAssignment )
{
  static_assert( hasCopyAssignmentOp< enumFoo >, "Should be true." );
  static_assert( hasCopyAssignmentOp< enumClassFoo >, "Should be true." );
  static_assert( hasCopyAssignmentOp< int >, "Should be true." );
  static_assert( hasCopyAssignmentOp< real64 >, "Should be true." );
  static_assert( hasCopyAssignmentOp< Foo >, "Should be true." );
  static_assert( !hasCopyAssignmentOp< Bar >, "Should be false." );

  static_assert( hasCopyAssignmentOp< string >, "Should be true." );
  static_assert( hasCopyAssignmentOp< stdVector< int > >, "Should be true." );
  static_assert( hasCopyAssignmentOp< array1d< real64 > >, "Should be true." );
  static_assert( hasCopyAssignmentOp< R1Tensor >, "Should be true." );
  static_assert( !hasCopyAssignmentOp< string const >, "Should be false." );

  // Pointers are copied.
  static_assert( hasCopyAssignmentOp< int * >, "Should be true." );
  static_assert( hasCopyAssignmentOp< int const * >, "Should be true." );
  static_assert( hasCopyAssignmentOp< void ( * )() >, "Should be true." );
  static_assert( !hasCopyAssignmentOp< int * const >, "Should be false." );

  // The destination is an lvalue and the source is a const lvalue, as in Wrapper::copyData().
  static_assert( hasCopyAssignmentOp< LvalueAssignable >, "Should be true." );
  static_assert( hasCopyAssignmentOp< ForwardingAssignable >, "Should be true." );
  static_assert( !hasCopyAssignmentOp< RvalueAssignable >, "Should be false." );
  static_assert( !hasCopyAssignmentOp< std::unique_ptr< int > >, "Should be false: move-only." );
}

struct A
{};

struct B
{};

struct C
{};

TEST( testGeosxTraits, typeListIndex )
{
  static_assert( type_list_index< A, std::tuple< A, B > > == 0, "Should be true." );
  static_assert( type_list_index< B, std::tuple< A, B > > == 1, "Should be true." );
  static_assert( type_list_index< C, std::tuple< A, B > > == 2, "Should be true." );
  static_assert( type_list_index< A, std::tuple<> > == 0, "Should be true." );
}

// ---------------------------------------------------------------------------------------------------------
// Concepts (Concepts.hpp): equivalence with the legacy macro-based detectors they replace.
// ---------------------------------------------------------------------------------------------------------

namespace legacy
{
// Exact copies of the declarations traits.hpp used before the move to concepts.
HAS_MEMBER_FUNCTION( data, void const *, );
HAS_MEMBER_FUNCTION_NO_RTYPE( begin, );
HAS_MEMBER_FUNCTION_NO_RTYPE( end, );
HAS_MEMBER_FUNCTION_NO_RTYPE( setName, string() );
HAS_MEMBER_FUNCTION( size, localIndex, );
HAS_MEMBER_FUNCTION( capacity, localIndex, );
HAS_MEMBER_FUNCTION_NO_RTYPE( resize, 0 );
HAS_MEMBER_FUNCTION_NO_RTYPE( resizeDefault, 0, 0 );
HAS_MEMBER_FUNCTION_NO_RTYPE( reserve, localIndex( 55 ) );
HAS_MEMBER_FUNCTION_NO_RTYPE( reserveValues, localIndex( 55 ) );
IS_VALID_EXPRESSION_2( CanStreamInto, SRC, DST, std::declval< SRC & >() >> std::declval< DST & >() );
HAS_ALIAS( value_type );
}

/// Methods only callable on rvalues: discriminates declval< T >() from declval< T & >().
struct RvalueOnly
{
  int size() && { return 0; }
  int capacity() && { return 0; }
  int * data() && { return nullptr; }
  void resize( int ) && {}
};

/// Methods only callable on lvalues.
struct LvalueOnly
{
  int size() & { return 0; }
  int capacity() & { return 0; }
  int * data() & { return nullptr; }
  void resize( int ) & {}
};

/// Return types not convertible to what the legacy documentation claimed.
struct WeirdReturns
{
  string size() const { return {}; }
  string capacity() const { return {}; }
  double data() const { return 0; }
};

enum class EnumValueType { a };
struct EnumAlias
{ using value_type = EnumValueType; };

template< typename T >
constexpr bool sameAsLegacy()
{
  using namespace geos::concepts;
  return HasData< T > == legacy::HasMemberFunction_data< T > &&
         HasBegin< T > == legacy::HasMemberFunction_begin< T > &&
         HasEnd< T > == legacy::HasMemberFunction_end< T > &&
         Nameable< T > == legacy::HasMemberFunction_setName< T > &&
         HasSize< T > == legacy::HasMemberFunction_size< T > &&
         HasCapacity< T > == legacy::HasMemberFunction_capacity< T > &&
         Resizable< T > == legacy::HasMemberFunction_resize< T > &&
         ResizableDefault< T > == legacy::HasMemberFunction_resizeDefault< T > &&
         Reservable< T > == legacy::HasMemberFunction_reserve< T > &&
         ReservableValues< T > == legacy::HasMemberFunction_reserveValues< T > &&
         HasValueType< T > == legacy::HasAlias_value_type< T > &&
         StreamableInto< std::istringstream, T > == legacy::CanStreamInto< std::istringstream, T >;
}

template< typename ... T >
constexpr bool allSameAsLegacy()
{ return ( sameAsLegacy< T >() && ... ) && ( sameAsLegacy< T const >() && ... ); }

TEST( testGeosxTraits, conceptsMatchLegacyDetectors )
{
  static_assert( allSameAsLegacy< int, double, string, Path, R1Tensor, R2SymTensor,
                                  array1d< double >, array2d< real64 >, array3d< string >,
                                  arrayView1d< double >, arrayView1d< double const >,
                                  SortedArray< localIndex >, SortedArrayView< localIndex const >,
                                  ArrayOfArrays< int >, ArrayOfSets< int >,
                                  stdVector< int >, stdMap< string, string >, std::set< int >,
                                  RvalueOnly, LvalueOnly, WeirdReturns, EnumAlias, A >(),
                 "Concepts must give the same answers as the legacy macro detectors." );
}

TEST( testGeosxTraits, conceptsSemantics )
{
  using namespace geos::concepts;

  // HAS_MEMBER_FUNCTION-derived concepts test an rvalue, NO_RTYPE-derived ones an lvalue.
  static_assert( HasSize< RvalueOnly > && !HasSize< LvalueOnly >, "size() is tested on an rvalue." );
  static_assert( HasData< RvalueOnly > && !HasData< LvalueOnly >, "data() is tested on an rvalue." );
  static_assert( Resizable< LvalueOnly > && !Resizable< RvalueOnly >, "resize() is tested on an lvalue." );

  // Return types are not checked (legacy behaviour, despite the legacy documentation).
  static_assert( HasSize< WeirdReturns > && HasCapacity< WeirdReturns > && HasData< WeirdReturns >,
                 "Return types are not checked." );

  // Enum value_type is accepted (legacy behaviour, despite the legacy documentation).
  static_assert( HasValueType< EnumAlias >, "Enum value_type is accepted." );

  // resizeDefault is detected with two arguments (new size, default value).
  static_assert( ResizableDefault< array1d< double > > && ResizableDefault< array3d< string > >, "" );

  // Non-const members are not visible through T const.
  static_assert( Resizable< array1d< double > > && !Resizable< array1d< double > const >, "" );
  static_assert( ReservableValues< ArrayOfArrays< int > > && !ReservableValues< ArrayOfArrays< int > const >, "" );

  static_assert( Viewable< array1d< double > > && !Viewable< stdVector< double > >, "" );
  static_assert( Movable< array1d< double > > && !Movable< int >, "" );
  static_assert( RangeLike< stdVector< int > > && !RangeLike< int >, "" );
  static_assert( StreamableInto< std::istringstream, double > && !StreamableInto< std::istringstream, A >, "" );

  // The traits:: booleans are now defined from the concepts.
  static_assert( HasMemberFunction_size< array1d< double > > == HasSize< array1d< double > >, "" );
  static_assert( HasMemberFunction_toView< array1d< double > > == Viewable< array1d< double > >, "" );
}
