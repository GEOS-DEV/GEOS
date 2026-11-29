/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2018-2020 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2020 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2018-2024 TotalEnergies
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file DeviceSparsityPattern.hpp
 */

#ifndef GEOS_LINEARALGEBRA_DEVICESPARSITYPATTERN_HPP_
#define GEOS_LINEARALGEBRA_DEVICESPARSITYPATTERN_HPP_

#include "common/DataTypes.hpp"

namespace geos
{

/**
 * @brief A compressed sparsity pattern that is built in, and stays in, the memory space of the compute device.
 * @details Every row lists its global columns in increasing order, without repeats. The pattern
 *          is the device counterpart of the host SparsityPattern: building it does not touch the host,
 *          and a linear algebra backend with native assembly storage consumes it without a host copy.
 */
struct DeviceSparsityPattern
{
  /// Offset of the first entry of every row, plus the total number of entries. Length is the number of rows + 1.
  array1d< localIndex > offsets;

  /// Global columns of all rows, row after row.
  array1d< globalIndex > columns;

  /// Global number of columns.
  globalIndex numColumns = 0;

  /// @return the number of local rows
  localIndex numRows() const
  {
    return offsets.size() > 0 ? offsets.size() - 1 : 0;
  }
};

} // namespace geos

#endif // GEOS_LINEARALGEBRA_DEVICESPARSITYPATTERN_HPP_
