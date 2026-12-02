.. _SparseMatrixAssembly:

************************
Sparse matrix assembly
************************

Implicit physics solvers assemble through ``AssemblyMatrixView``, a borrowed,
device-callable view of a fixed sparse pattern. It provides atomic row additions,
zeroing, and row adapters for boundary-condition updates. The same view supports
both an LvArray CRS fallback and backend-owned split CSR storage.

Storage and lifecycle
=====================

``AssemblyMatrix`` binds to the solver's ``ParallelMatrix`` and assimilates the
final sparsity pattern after all physics and coupled-field contributions have
been merged. With compatible HYPRE index types, this builds
ParCSR DIAG/OFFD structure directly. HYPRE allocates and owns the coefficient
arrays; the assembly owner retains no second CRS coefficient array. Setup stages
sparse indices and the off-process column map, but does not stage coefficients.
The consuming handoff releases the input pattern's buffers before returning.
The IJ handle owns the ParCSR object and its destruction releases that storage.

For other backends, incompatible HYPRE configurations, and when native storage is
switched off, the owner assimilates the pattern into an LvArray CRS matrix, and
``finishAssembly()`` copies this fallback into the backend using its existing create
interface.

Native storage is used whenever the build supports it, on the CPU and in CUDA/HIP builds
(``HypreMatrix::nativeAssemblyEnabled()``). In a device build the HYPRE arrays are in device
memory and a host loop cannot write them. A solver whose matrix has host-policy writers
therefore has to stay on the fallback. ``PhysicsSolverBase::supportsNativeDeviceAssembly()``
is ``false`` by default; a solver returns ``true`` once every loop that writes its matrix runs
with a device policy. The single-phase and compositional finite volume flow solvers,
Lagrangian solid mechanics without contact, and the coupled solvers made only of such solvers
(poromechanics, reservoir and wells) do. The CPU build is not affected. A host loop that still
reaches a native view in device memory stops with an error instead of dereferencing a device
pointer. Setting the environment variable ``GEOS_HYPRE_DIRECT_ASSEMBLY=0`` forces the CRS
fallback. At log level 1 each solver reports which storage its matrix uses.
``move()`` of a native view to any memory space other than the backend's is an error in every
build type.

On the fallback path, ``finishAssembly()`` updates the coefficients of the existing backend
matrix in place when the sparsity pattern is unchanged since it was created, instead of
destroying and rebuilding it. The first update after each creation checks every entry against
the ParCSR layout that HYPRE builds from sorted CRS rows. If the layout is not the expected one,
or the pattern changed, the backend matrix is rebuilt.

.. code-block:: cpp

   ParallelMatrix backend;
   AssemblyMatrix assembly;
   assembly.bind( backend, numLocalColumns, comm );
   assembly.assimilate< parallelDevicePolicy<> >( std::move( pattern ) );

   // Repeat on the same structure for each Newton iteration.
   assembly.zero();
   AssemblyMatrixView view = assembly.toViewConstSizes();
   assemblyKernelLaunch( view, rhs );
   applyBoundaryConditions( view, rhs );
   assembly.finishAssembly();
   // The backend is ready for solving and output.

``beginAssembly()`` reopens native storage without clearing values, for updates
to only part of a matrix. ``zero()`` opens and clears the whole assembly matrix.
``closeNativeAssembly()`` completes native writes before convergence checks or
early exits without copying the fallback. Native begin/end operations are
idempotent. They synchronize HYPRE and GEOS device work at the ownership boundary;
ordinary per-element assembly does not call a host virtual matrix method.

Rebuilding after a topology change invalidates all borrowed views. Kernels must
complete before reset, move, destruction, or recreation of the backend. Obtain a
fresh view for each assembly. The pattern and off-process map are reused across
Newton and line-search iterations, and rebuilt when system setup changes.

Row access and global numbering
===============================

Assembly uses local row numbers and global column IDs. DIAG columns are translated
from local column indices; OFFD columns use the retained global column map.
``getColumns(row)`` and ``getEntries(row)`` return zero-allocation row adapters,
with DIAG entries followed by OFFD entries. These adapters support indexing and
``size()`` but are not contiguous ``arraySlice`` objects, and their concatenated
global column order need not be sorted.

HYPRE's native factory emits a present diagonal first, sorted remaining DIAG
columns, sorted OFFD indices, and a sorted OFFD global map. Compatible square
partitions therefore use binary lookup. Views of other native row layouts use a
scan. CRS rows keep sorted columns and use binary lookup too. Writing to a column
that is absent from the fixed pattern is forbidden. On native storage it aborts in
every build type, because the alternative is an out-of-bounds write. On the CRS
fallback ``addToRow`` variants inherit LvArray's check, which is active in debug
builds only, so run debug builds to catch such writes on PETSc and Trilinos.

Within one ``addToRow`` call the lookup keeps a position hint for the DIAG block and
one for the OFFD block. A column that follows the previous match costs one
comparison, and otherwise the previous match narrows the binary search to the side
that can hold the column. OFFD entries are searched through the row's own map
indices, so there is no separate search of the whole off-process map. Any column
order is valid; ascending lists just take the short paths. A column that is not in
the row never matches a hint or a search and is reported as missing.

Dirichlet conditions can inspect and replace the diagonal and clear the other
entries through the row adapters. ``addToRow`` and
``addToRowBinarySearchUnsorted`` retain the caller's atomic policy, including
concurrent device contributions to an existing entry.

Sparsity pattern on the device
==============================

With native storage, ``PhysicsSolverBase::setupSystem()`` first asks the solver to build the
sparsity pattern on the compute device (``setSparsityPatternOnDevice()``). The result is a
``DeviceSparsityPattern``: sorted, unique columns for every row, in device memory.
``AssemblyMatrix::assimilate()`` hands it to ``HypreMatrix::createFromSparsity()``, which builds the
DIAG/OFFD structure with device kernels directly in HYPRE storage. No host copy of the pattern exists.

``DofManager::setSparsityPatternDevice()`` builds the couplings through elements between node and
element fields on the device. It builds the incidence of elements and dofs, its transpose, and then,
for every row, gathers, sorts and merges the columns. All other couplings (flow stencils, wells,
user-provided entries) go into a small host pattern that the device merges row by row. If a row has
more entries than the device buffer holds (384), the function returns ``false`` and logs it. The host
builder is then used.

A solver opts in only when its ``setSparsityPattern()`` builds exactly the pattern of the DofManager
couplings plus entries it can supply through ``extraSparsityEntries()``. The opt-in checks the exact
class of the solver, so that derived solvers (contact, embedded fractures) keep the host path. The
solvers that opt in are Lagrangian solid mechanics without contact, single-phase and multiphase
poromechanics, and reservoir solvers with wells.

Environment variables:

* ``GEOS_DEVICE_SPARSITY=0`` (also ``off`` or ``false``) builds all patterns on the host.
* ``GEOS_CHECK_DEVICE_SPARSITY=1`` builds the host pattern as well, requires it to equal the device
  pattern, and logs the result. Use it to check a new input.
* ``GEOS_ASYNC_GHOST_KERNELS=1`` runs the pack and unpack kernels of the ghost exchange on streams of
  their own. By default they run in order, on the default stream. Do not use it: CHAI copies the index
  lists to the device on the default stream without waiting, so a kernel on another stream can run before
  the copy ends. This gives memory faults or wrong ghost values.

Diagnostics and compatibility
=============================

``PhysicsSolverBase::getLocalMatrix()`` and the well getter return an
``AssemblyMatrix`` owner for mutable assembly access. Use ``exportCRS()`` for
operations that specifically require an owning CRS matrix or host-readable rows.
The const getter returns an owning CRS snapshot. A view also supports explicit
``exportCRS()`` and diagnostic stream output. These operations allocate temporary
copies and synchronize before returning them.

The existing Python assembly callback still receives a CRS matrix by value and
an RHS snapshot. Export occurs only when a callback is registered. Linear-system
debug output continues to use the backend matrix. Finite-difference Jacobian
tests use explicit CRS snapshots for comparison and scratch storage.

The older ``MatrixBase::create(std::move(localMatrix), ...)`` interface remains
available for disposable CRS inputs. It consumes the CRS owner and releases its
buffers after the backend copy. Hypre, PETSc, and Epetra retain those copy semantics;
this interface does not adopt a single global-index CRS buffer as ParCSR storage.

Coupled MsRSB prolongation uses the assembly owner for its combined matrix. Its
sub-block CRS matrices remain algorithm inputs, with a compact ghost-DOF lookup;
updates write only changed blocks into the combined backend values.

Behavior notes
==============

Missing columns
  The native path stops with an error when a kernel writes a column that is not in
  the sparsity pattern. The CRS fallback keeps the LvArray behavior, which checks
  this only in debug builds. Use a debug build to find such writes on the
  fallback path.

Values after a solve
  Physics scaling and the sign change in solid mechanics modify the native
  values in place. After a solve without a new assembly, ``exportCRS()`` and the
  const getter return the scaled values. Zero the matrix and assemble it again to
  get the unscaled Jacobian. A new assembly never keeps the scaling.

HYPRE derived values
  HYPRE can keep copies of values that it derives from the matrix: sorted data,
  triangular-solve data and transposes. ``beginAssembly`` and ``endAssembly``
  remove these copies, so HYPRE builds them again from the new values.

Verification
============

``testAssemblyMatrix`` is a two-rank regression for native and fallback assembly,
concurrent additions, Dirichlet rows, exported values/global numbering, repeated
assembly, topology replacement, and solver results. ``testMatrices`` and
``testDofManager`` preserve the consuming-create checks. Physics Jacobian tests
exercise the virtual solver and kernel view interfaces.

The test executable also provides a memory-report mode. Run legacy and owner
modes in separate processes with identical dimensions and MPI partitions:

.. code-block:: console

   testAssemblyMatrix --assembly-memory-report=legacy --assembly-memory-rows=1000000 --assembly-memory-nnz-per-row=7
   testAssemblyMatrix --assembly-memory-report=owner --assembly-memory-rows=1000000 --assembly-memory-nnz-per-row=7

The report identifies logical coefficient allocations and per-rank process RSS.
Process RSS includes runtime, sparse-index, and temporary setup allocations; it
is not a measurement of coefficient arrays alone. On the native path, assembly
and the solver share one backend coefficient allocation. Diagnostic snapshots
and preconditioner workspaces remain separate allocations when requested.
