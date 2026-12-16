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
 * @file FractureState.hpp
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_FRACTURESTATE_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_FRACTURESTATE_HPP_

#include "common/format/EnumStrings.hpp"

namespace geos
{

namespace fields
{

namespace contact
{

/**
 * @struct FractureState
 *
 * A struct for the fracture states
 */
struct FractureState
{
  /// Contact state of a fracture element.
  enum State : integer
  {
    /// element is closed and does not slide: no normal jump, and no tangential jump other than the elastic slip
    /// that some contact laws allow (e.g. the Coulomb law through its shear stiffness).
    Stick = 0,
    /// element has just started sliding: it was in the stick state at the previous configuration check
    /// (set by the Lagrange multiplier solver). No normal jump across the discontinuity, but sliding is allowed.
    NewSlip = 1,
    /// element is sliding: no normal jump across the discontinuity, but sliding is allowed. The Lagrange
    /// multiplier solver uses NewSlip instead for elements that were in the stick state at the previous check.
    Slip = 2,
    Open = 3     ///< element is open: no constraints are imposed.
  };
};

/// Declare strings associated with the fracture state values.
ENUM_STRINGS( FractureState::State, "stick", "new_slip", "slip", "open" );

}

}

}

#endif // GEOS_PHYSICSSOLVERS_CONTACT_FRACTURESTATE_HPP_
