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
#include "dataRepository/DefaultValue.hpp"

// TPL includes
#include <gtest/gtest.h>

// System includes
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <typeindex>
#include <vector>

using namespace geos;
using namespace dataRepository;


TEST( testDefaultValue, testScalar )
{
  // The comparison with true is to avoid a linker error because has_default_value is constexpr.
  EXPECT_TRUE( DefaultValue< int >::has_default_value == true );
  EXPECT_TRUE( DefaultValue< long int >::has_default_value == true );
  EXPECT_TRUE( DefaultValue< long long int >::has_default_value == true );
  EXPECT_TRUE( DefaultValue< double >::has_default_value == true );
}

TEST( testDefaultValue, testArray )
{
  // The comparison with true is to avoid a linker error because has_default_value is constexpr.
  EXPECT_TRUE( DefaultValue< array1d< double > >::has_default_value == true );
  EXPECT_TRUE( DefaultValue< array2d< double > >::has_default_value == true );
  EXPECT_TRUE( DefaultValue< array3d< double > >::has_default_value == true );
  EXPECT_TRUE( DefaultValue< array1d< int > >::has_default_value == true );
  EXPECT_TRUE( DefaultValue< array1d< long int > >::has_default_value == true );
  EXPECT_TRUE( DefaultValue< array1d< long long int > >::has_default_value == true );
}

// ---------------------------------------------------------------------------------------------------------
// Concept-based DefaultValue (R13): equivalence with the legacy enable_if implementation.
// ---------------------------------------------------------------------------------------------------------

namespace legacy
{
// Exact copy of the selection logic used before the move to concepts.
template< typename T >
struct is_defaultable
{
  static constexpr bool value = std::is_arithmetic< T >::value ||
                                std::is_same< T, string >::value ||
                                std::is_same< T, Path >::value ||
                                traits::is_tensorT< T > ||
                                std::is_enum< T >::value;
};

template< typename T, typename ENABLE=void >
struct Helper
{
  static constexpr bool has_default_value = false;
  using value_type = void;
};

template< typename T >
struct Helper< T, std::enable_if_t< is_defaultable< T >::value > >
{
  static constexpr bool has_default_value = true;
  using value_type = T;
};

template< typename T >
struct Helper< T, std::enable_if_t< traits::HasAlias_value_type< T > &&
                                    is_defaultable< typename T::value_type >::value &&
                                    !traits::is_string< T > &&
                                    !traits::is_tensorT< T > > >
{
  static constexpr bool has_default_value = true;
  using value_type = typename T::value_type;
};
}

enum class Color { red, green };
enum Plain { a, b };
struct NoValueType {};
struct EnumContainer { using value_type = Color; };
struct ContainerOfContainers { using value_type = stdVector< int >; };

template< typename T >
constexpr bool sameAsLegacy()
{
  return DefaultValue< T >::has_default_value == legacy::Helper< T >::has_default_value &&
         std::is_same_v< typename DefaultValue< T >::value_type, typename legacy::Helper< T >::value_type >;
}

template< typename ... T >
constexpr bool allSameAsLegacy()
{ return ( sameAsLegacy< T >() && ... ); }

TEST( testDefaultValue, conceptsMatchLegacy )
{
  static_assert( allSameAsLegacy< int, unsigned char, bool, real32, real64, localIndex, globalIndex,
                                  string, Path, R1Tensor, R1Tensor32, R2SymTensor, Color, Plain,
                                  array1d< real64 >, array2d< integer >, array3d< string >, array1d< R1Tensor >,
                                  array1d< Path >, array1d< Color >, array1d< array1d< real64 > >,
                                  SortedArray< localIndex >, ArrayOfArrays< real64 >,
                                  stdVector< int >, stdVector< string >, stdVector< stdVector< int > >,
                                  stdMap< string, real64 >, std::map< int, int >,
                                  void *, std::function< void( void ) >, NoValueType, EnumContainer,
                                  ContainerOfContainers, int const >(),
                 "DefaultValue must classify types as the legacy implementation did." );
}

TEST( testDefaultValue, concepts )
{
  using namespace geos::dataRepository::internal;
  static_assert( Defaultable< real64 > && Defaultable< Path > && Defaultable< R1Tensor > && Defaultable< Color > );
  static_assert( !Defaultable< array1d< real64 > > && !Defaultable< void * > );
  static_assert( DefaultableContainer< array1d< real64 > > && DefaultableContainer< stdVector< Color > > );
  static_assert( !DefaultableContainer< string > && !DefaultableContainer< R1Tensor > && !DefaultableContainer< NoValueType > );
  static_assert( HasDefaultValue< array2d< integer > > && !HasDefaultValue< void * > );
}

TEST( testDefaultValue, streaming )
{
  DefaultValue< real64 > withValue;
  withValue.value = 2.5;
  std::ostringstream os1;
  os1 << withValue;
  EXPECT_EQ( os1.str(), "2.5" );

  DefaultValue< void * > withoutValue;
  std::ostringstream os2;
  os2 << withoutValue;
  EXPECT_EQ( os2.str(), "" );
}
