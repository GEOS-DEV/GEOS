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
 * @file DefaultValue.hpp
 */

#ifndef GEOS_DATAREPOSITORY_DEFAULTVALUE_HPP_
#define GEOS_DATAREPOSITORY_DEFAULTVALUE_HPP_

// Source includes
#include "common/DataTypes.hpp"
#include "codingUtilities/traits.hpp"

namespace geos
{
namespace dataRepository
{
namespace internal
{

/**
 * @tparam T type to check
 * @brief True if type @p T itself can hold a default value.
 */
template< typename T >
concept Defaultable = std::is_arithmetic_v< T > ||
                      std::same_as< T, string > ||
                      std::same_as< T, Path > ||
                      concepts::Tensor< T > ||
                      std::is_enum_v< T >;

/**
 * @tparam T type to check
 * @brief True if @p T is a container (stl or GEOS) whose @c value_type is Defaultable.
 *
 * Strings and tensors are excluded: they declare a @c value_type but are Defaultable themselves.
 */
template< typename T >
concept DefaultableContainer = concepts::HasValueType< T > &&
                               Defaultable< typename T::value_type > &&
                               !concepts::StringLike< T > &&
                               !concepts::Tensor< T >;

/**
 * @struct is_defaultable
 * @tparam T type to check
 * @brief Trait form of Defaultable.
 */
template< typename T >
struct is_defaultable
{
  /// attribute to set what type is able to contain a default value
  static constexpr bool value = Defaultable< T >;
};

/**
 * @struct Helper
 * @tparam T type to check
 *
 * default implementation of struct to return if a type \p T has a default value.
 */
template< typename T >
struct Helper
{
  /// attribute to indicate whether type \p T has a default value
  static constexpr bool has_default_value = false;

  /// alias for default value type (void be default)
  using value_type = void;
};

/**
 * @struct Helper
 * @tparam T type to check
 *
 * Specialization of Helper struct for a type @p T that is Defaultable itself.
 * Contains a member to hold a default value.
 */
template< Defaultable T >
struct Helper< T >
{
  /// attribute to indicate whether type @p T has a default value
  static constexpr bool has_default_value = true;

  /// alias for the type T
  using value_type = T;

  /// a member to hold a default value for the type @p T
  value_type value = value_type();
};

/**
 * @struct Helper
 * @tparam T type to check
 *
 * Specialization of Helper struct for a container type @p T (stl or GEOS containers)
 * whose @c value_type is Defaultable. Contains a member to hold a default value.
 */
template< DefaultableContainer T >
struct Helper< T >
{
  /// attribute to indicate whether type @p T has a default value
  static constexpr bool has_default_value = true;

  /// alias for the type T
  using value_type = typename T::value_type;

  /// a member to hold a default value for the type @p T
  value_type value = value_type();
};

/**
 * @brief Stream the default value held by @p value, if any.
 * @tparam T the type the default value is for
 * @param stream the output stream
 * @param value the default value holder
 * @return @p stream
 */
template< typename T >
std::ostream & operator<<( std::ostream & stream, Helper< T > const & value )
{
  if constexpr ( Helper< T >::has_default_value )
  {
    stream << value.value;
  }
  else
  {
    GEOS_UNUSED_VAR( value );
  }
  return stream;
}

} // namespace internal

/**
 * @tparam T the type to check
 * @brief A templated alias to hold default values.
 */
template< typename T >
using DefaultValue = internal::Helper< T >;

/**
 * @brief Placeholder type standing for the default value of a type that has none.
 *
 * It keeps signatures such as @c Wrapper<T>::setDefaultValue( DefaultValueType<T> const & ) well-formed
 * for every @p T (a @c void @c const @c & parameter would not be), while their @c requires clause
 * makes them unusable.
 */
struct NoDefaultValue
{};

/**
 * @tparam T the type to check
 * @brief True if @p T has a default value (see DefaultValue).
 */
template< typename T >
concept HasDefaultValue = DefaultValue< T >::has_default_value;

/**
 * @tparam T the type to check
 * @brief Type of the default value of @p T, or NoDefaultValue if @p T has none.
 */
template< typename T >
using DefaultValueType = std::conditional_t< HasDefaultValue< T >,
                                             typename DefaultValue< T >::value_type,
                                             NoDefaultValue >;

} // namespace dataRepository
} // namespace geos


#endif /* GEOS_DATAREPOSITORY_DEFAULTVALUE_HPP_ */
