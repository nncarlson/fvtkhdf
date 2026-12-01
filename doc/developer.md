# Developer Guide

This guide describes the source organization, resource ownership, runtime
checking policy, and validation practices used by fVTKHDF.

## Source Organization

The public file writers implement the API documented in the
[User Manual](sphinx/reference.rst). Each simple dataset has an abstract writer
class containing its dataset state and writing implementation, with concrete
file and block descendants. The file descendant adds standalone file ownership,
creation, flushing, and file cleanup. The block descendant borrows its composite
owner's file and communicator. File and block types inherit the same writing
methods, overloads, and temporal behavior.

The three structured writer classes share `vtkhdf_structured_base`; each
format-specific writer supplies its geometry methods, VTK dataset type name,
and supported modes. Geometry state belongs to these writer classes so both
their file and block descendants use the same snapshot bookkeeping.

The HyperTreeGrid writer follows the UnstructuredGrid organization, with trees
in place of cell connectivity and no point data. Its block type implements the
shared lifecycle and is exposed by MultiBlock.

`vtkhdf_simple_dataset` defines the common lifecycle contract used by composite
writers: cleanup, time stepping, and dataset-state queries. It does not define
geometry or data-writing interfaces. MultiBlock stores polymorphic simple
writers and dispatches format-specific operations to its supported block types.
Its public interface returns typed pointers for ImageData, RectilinearGrid,
StructuredGrid, UnstructuredGrid, and HyperTreeGrid blocks. Mesh and data calls go directly
to those blocks; the composite manages their lifecycle.

| Module or type | Responsibility |
| --- | --- |
| `vtkhdf_unstructured_writer_type` | Unstructured mesh, data registration and writes, lifecycle policy, and concrete UnstructuredGrid blocks |
| `vtkhdf_hypertree_writer_type` | Root grid, breadth-first tree descriptors and mask, per-part coordinate copies, cell data, lifecycle policy, and concrete HTG blocks |
| `vtkhdf_structured_base_class` | Logical grids, rectangular region writes, shared registration, and structured lifecycle policy |
| `vtkhdf_image_writer_type`, `vtkhdf_rectilinear_writer_type`, `vtkhdf_structured_writer_type` | Geometry definitions, format-specific geometry storage, and concrete structured blocks |
| `vtkhdf_unstructured_file_type`, `vtkhdf_image_file_type`, `vtkhdf_rectilinear_file_type`, `vtkhdf_structured_file_type`, `vtkhdf_hypertree_file_type` | Standalone creation, flushing, and owned-file cleanup |
| `vtkhdf_mb_file_type` | Composite assembly, owned typed blocks, and a shared timeline |
| `vtkhdf_field_data_type` | Shared field data registration, writes, temporal metadata, and cleanup |
| `vtkhdf_data_support` | Name resolution, registry records, data groups, and chunk sizing |
| `vtkhdf_file_context_type`, `vtkhdf_context_type` | File operations and communicator management |
| `vtkhdf_h5`, `vtkhdf_h5_c_binding`, `vtkhdf_h5_c_shim.c` | HDF5 operations and C bindings |

Edit `.F90.fypp` templates rather than generated `.F90` build products. When
adding a template, update both `src/CMakeLists.txt` and
`fpm/generate_fpm_src.py`. Keep generated overload families straightforward,
with the same organization for point and cell data.

### Resource and Handle Ownership

For simple dataset writers, `create` owns a standalone file and duplicated MPI
communicator through a `vtkhdf_file_context` helper. Its public `id` and `ctx`
components provide direct access to the owned file and parallel context.
Internal `init` methods create simple VTK datasets under a parent group and
borrow the composite writer's parallel context. Closing a leaf must not release
its parent's file or communicator. Implicit Fortran finalization cannot perform
collective cleanup; callers must use `close`.

Internal lifecycle bindings remain public where cross-module dispatch requires
it; they are not part of the supported block-writing API. Composite owners
initialize, step, and close their blocks. The writer's internal `close_dataset`
releases dataset resources without resetting the object or closing an owned
file. Block `close` then resets the dynamic object. Standalone file `close`
instead closes its file and communicator before resetting the dynamic object,
including format-specific geometry state. No implicit finalizer performs I/O.

Each writer owns its data registry and constructs the public handles it returns.
A data handle records the root HDF5 group ID of its owning VTK dataset; handle
access validates that owner, including when the dataset is a composite block.
There is no additional block index in a data handle and no composite forwarding
layer. Handle components remain private so callers cannot construct indices
independently of the owning writer.

MultiBlock allocates each concrete block separately and keeps pointers to those
targets in its collection. Growing the collection preserves borrowed block
pointers. Closing the composite closes and deallocates all targets, invalidating
borrowed pointers and their data handles.

`named_record` represents an entry in a namespace, including composite block
names and point, cell, or field dataset names. `dataset_record` adds temporal
bookkeeping. Association-specific records add the information needed for their
storage and reuse rules. Name resolution is shared so normalization and
collision handling remain consistent across writer types.

### Registration and Time Stepping

Data creation validates the local contract, reserves a unique name and registry
entry, creates the payload storage, and records the original name and optional
VTK attribute role. Each write by name creates a new dataset. Structured static
writes may return a handle for subsequent region writes to the same dataset.

Starting a step finalizes an open step, records the time, and resets temporal
write flags. Finalization checks required mesh data and appends the per-step
metadata. Omitted temporal writes reuse the preceding value where permitted;
structured region writes within one step assemble a single replacement.

The UnstructuredGrid and structured implementations use different mesh and
point/cell layouts. UnstructuredGrid appends entity tuples and records tuple
offsets. Structured writers use whole-grid snapshots, with several region writes
able to contribute to one snapshot. Repeated offsets provide reuse without
allocating another snapshot. Geometry snapshots and data snapshots are
independent of one another and of the number of time steps.

HyperTreeGrid appends each topology as one part per rank. Its descriptor and
mask bit streams are packed per part, so every part starts on a byte boundary
and their temporal offsets count bytes. The reader expects a copy of the root
grid coordinates for every part; rank zero writes all of them. Unlike
UnstructuredGrid, ranks without trees still contribute a part, so the number
of parts never changes.

Unstructured moving-mesh constants use the existing temporal records internally:
their payload is written once, their stored offset remains zero, and their
entity count is recorded for reuse validation. Late creation backfills offsets
for completed steps; normal finalization appends the current and later entries.
Explicit per-array offsets prevent coordinate offsets from being used to read
constant point data. Static and fixed-mesh constants retain their original
layouts without per-array offsets.

Field data uses the same implementation in all simple writers. In temporal
files, complete values are stored as tuple rows with a component dimension;
per-step offsets and sizes describe the current value. A static field in a
temporal file stores one value and repeats its offset and sizes for every step,
including earlier finalized steps when the field is created late. Only rank
zero supplies field data values.

## Runtime Checks and Collective-Call Contracts

This is the developer policy for deciding whether a condition needs a check,
and whether that check belongs in production builds. It applies to serial and
MPI builds. Existing code is not entirely consistent with this policy; use the
reason for a check, rather than a nearby assertion, to choose its form.

### Error-handling philosophy

fVTKHDF makes a best effort to complete a request, resolving incidental problems
when it can preserve the intended meaning. For example, conflicting dataset
names are disambiguated automatically. Even if a clash originates in erroneous
application input, returning an error would give the application no useful
recovery decision when the library can already accommodate the names.

User-facing procedures return errors only when the application can meaningfully
act on them during execution. Currently, `create` returns a status when
`H5Fcreate` fails. The application can choose another path or continue without
that output. Programming errors, such as an invalid handle or incorrect call
order, require correcting the program and are not treated as recoverable API
outcomes.

Detected programming errors and unrecoverable library failures follow a
**fail-fast** policy: report the failure and terminate through the assertion
machinery. Continuing could corrupt output or leave MPI ranks waiting in
incompatible operations. A new status return should therefore have a concrete,
supported recovery use; an error code alone does not establish recoverability.
The checks below provide diagnostics and enforce contracts within this model.

Check each HDF5 file-access property call with `INSIST` before proceeding to
the next HDF5 call, so its diagnostic is available if setup fails. When
`H5Fcreate` fails, save the HDF5 error stack on each rank where it failed before
cleanup can clear it. Reinstate the stack after cleanup so the caller can
inspect it. Restore the caller's HDF5 error handler at the public-call
boundary.

### Principles

Collective participation and identical values for non-distributed arguments are
API preconditions. Callers must satisfy them. Checking every aspect of collective
usage is expensive and cannot reliably diagnose arbitrary violations: a rank
that never enters the operation cannot participate in its validation either.

Use inexpensive, unconditional checks for argument validity and lifecycle
constraints. Use debug-only communication to diagnose disagreements between
ranks. Keep communication required to compute results or establish shared state,
and retain collective checks on library-operation success where needed.

Communication cost includes latency and synchronization, not just data volume.
Several reductions or broadcasts around each small region write can be costly
even when they exchange only a few integers.

### Choosing a check

| Situation | Usual choice | Examples |
| --- | --- | --- |
| Already established by construction, an earlier check, or the language interface | No additional check | Rechecking a validated private helper's arguments; comparing an association tag solely to recognize which method other ranks entered |
| Useful diagnostic that shared arguments agree across ranks | `ASSERT(ctx%identical(...))` | Global bounds, names, numeric kinds, component counts, modes, optional-argument presence |
| Local argument or lifecycle validity | Local `INSIST(...)` | Supported mode, valid handle ownership/index, array shape, selection within the array and global grid, open time step |
| Success of an HDF5/MPI operation | Unconditional status handling; local or collective `INSIST` as appropriate | A valid HDF5 ID, successful transfer, successful MPI operation |
| Result required by the algorithm or shared control flow | Unconditional computation and communication | Global entity counts, offsets, whether any rank changed its mesh, whether an existing mesh remains globally valid |
| Actionable failure with a supported recovery path | Return the documented status and message | Failure to create the requested output file |

These are defaults, not a requirement to add a check for every conceivable
misuse. Choose checks that protect a concrete operation or provide a useful
diagnostic. Avoid repeating an established invariant throughout internal helpers.

### `ASSERT`: optional diagnostics

[`vtkhdf_assert.inc`](../src/vtkhdf_assert.inc) removes `ASSERT` when `NDEBUG`
is defined, including evaluation of its argument. The CMake build defines
`NDEBUG` for configurations other than Debug. Other build systems must select
their assertion configuration consistently across all ranks.

The same `NDEBUG` setting controls initialization of structured real datasets,
including point/cell fields and explicit coordinates. With `NDEBUG` absent,
NaN fill values diagnose incomplete writes. With `NDEBUG` defined, creation
sets `H5D_FILL_TIME_NEVER` to avoid physical initialization; unwritten real
values are unspecified. Integer datasets keep their default zero filling in
both configurations, including visibility masks.

For example:

```fortran
ASSERT(ctx%identical([mode]))
INSIST(this%supports_mode(mode))
```

The first check diagnoses rank disagreement in a debug build. The second
unconditionally rejects a locally unsupported mode.

Expressions in `ASSERT` must have no effects needed for correct execution.
Never put an HDF5 operation, communicator initialization, required reduction,
or state update inside it. Perform required work first, then check its result.

Agreement checks are diagnostic aids under an otherwise compatible collective
sequence. They do not make arbitrary mismatched API calls safe. Do not build a
protocol of matching constant tags or padding values across different methods
in an attempt to recognize every such mismatch.

### `INSIST`: local contracts

`INSIST` remains active with `NDEBUG`. Use it for inexpensive conditions that
must hold before proceeding:

```fortran
INSIST(this%step_open)
INSIST(allocated(vars))
INSIST(index >= 1 .and. index <= size(vars))
```

Check prerequisites separately before evaluating expressions that depend on
them. Fortran does not guarantee short-circuit evaluation; combining allocation
and array access in one logical expression does not protect that access.

For a nonempty rectangular selection, check locally that its logical bounds
fit both the global grid and the array's mapped footprint. These are local
argument checks; they do not need a `global_all` merely to make every rank
report the same assertion outcome. Empty contributions skip those checks and
do not need matching `global_all(.true.)` calls.

Similarly, if only rank zero's coordinate vectors are referenced, only rank
zero needs to check their lengths. Other ranks' ignored arguments need not be
validated. A locally computed invalid condition is still a fatal contract error.

### Library failures and required reductions

Keep library operations outside assertions and handle their status
unconditionally. For example, on a collective dataset-creation path:

```fortran
dset_id = H5Dcreate(loc_id, name, type_id, space_id)
INSIST(ctx%global_all(dset_id >= 0))
```

Retain collective success checks that prevent participants from continuing
after an operation failed on any rank. This does not require adding a reduction
after every local HDF5 or MPI call; local status checks can be sufficient for
local operations. Follow the operation's semantics and the surrounding error
handling. Treat an ordinary MPI error as fatal unless an explicit recovery path
has been designed; further collective communication may itself be impossible.

Do not classify every `global_all` as validation overhead. If its result changes
shared writer state or controls subsequent collective operations, it is part of
the algorithm. For example:

```fortran
geometry_valid = ctx%global_all(local_geometry_valid)
```

If later code uses `geometry_valid` to decide whether geometry must be supplied
again, the reduction is required in every build. It is distinct from reducing a
local argument condition solely to assert that all arguments are valid.

### Fatal failure and verification

A failed local contract must terminate the MPI job, so other ranks are not left
waiting in later collectives. The current
[`vtkhdf_assert`](../src/vtkhdf_assert.F90) reports the rank, source location,
and HDF5 error stack, then calls `MPI_Abort(MPI_COMM_WORLD,...)` in MPI builds;
if that call returns, `error stop` terminates locally rather than returning to
the invalid operation. Serial builds use the same `error stop`. The local
fallback does not replace the MPI-wide abort request, which assumes an active
MPI runtime. Preserve job-wide termination when changing the assertion
machinery; cleanup requiring collective participation does not belong in that
failure path.

Test the behavior protected by a check, rather than duplicating its expression
in a test. Tests that expect an `ASSERT` failure belong only in builds where
assertions are enabled. MPI failure tests should have timeouts and exercise
specific diagnostics, without assuming arbitrary collective-call mismatches
will be diagnosed cleanly. Include empty-rank contributions when changing
validation around distributed writes, and check that production builds do not
depend on any computation removed with `ASSERT`.

## Validation

Run serial and MPI builds when changing shared writer or HDF5 code. Check the
installed-package consumers when changing public modules or exported build
requirements, and exercise the fpm source-generation path when changing source
lists or preprocessing.

For new formats or storage changes, use both direct HDF5 layout checks and VTK
readback. The layout checks verify shapes, offsets, and stored snapshot counts;
reader checks verify geometry and the interpreted point, cell, and field values.
Use a VTK version supporting the feature under test, and retain older-reader
coverage for supported formats. Skip only known unsupported cases, rather than
skipping a complete check that also covers supported types.

Include empty contributions, multiple regions, noncontiguous actual arguments,
nonzero logical bounds, temporal reuse, and changed rank ownership where they
apply. Region overlap and incomplete coverage are caller-contract violations;
the library does not attempt global geometric validation.

For example, a serial Debug build including examples can be checked with:

```sh
cmake -B build-debug -DCMAKE_BUILD_TYPE=Debug -DENABLE_MPI=OFF -DBUILD_EXAMPLES=ON
cmake --build build-debug --parallel
ctest --test-dir build-debug --output-on-failure
```

Repeat with `-DENABLE_MPI=ON` and the appropriate MPI compiler environment.
Compiler-sensitive changes should be validated with the supported compiler
families. Runtime checking changes also require a production build to establish
that correctness does not depend on debug-only expressions.

## Building the Documentation

Install the Sphinx and Furo versions used by Read the Docs from the repository
root:

```sh
python -m pip install -r doc/sphinx/requirements.txt
```

For a live local preview, also install `sphinx-autobuild`, then run:

```sh
sphinx-autobuild doc/sphinx build-doc/doc/sphinx/html
```

Open the local URL printed by the command. Changes to the documentation rebuild
and reload the preview automatically. No CMake configuration or compiler is
required. For a single build, use:

```sh
sphinx-build -b html doc/sphinx build-doc/doc/sphinx/html
```

CMake builds configured with `-DBUILD_HTML=ON` can also use
`cmake --build <build-dir> --target docs`.

For documentation changes, use a strict Sphinx build:

```sh
sphinx-build -b html -n -W --keep-going doc/sphinx build-doc/html
```
