Common Interface for Structured VTK Datasets
============================================

Structured VTK datasets use a logical grid indexed by three integer coordinates.
Their point and cell data are written as rectangular regions of that grid.
The interface below is shared by the :doc:`image`, :doc:`rectilinear`, and
:doc:`structured_grid` writers; see those sections for geometry definition,
supported modes, and reader requirements.

Geometry and point/cell data methods also apply to the corresponding typed
blocks returned by a :doc:`composite file writer <composite>`. For blocks, the owning
composite file writer performs creation, time stepping, flushing, and closing.

File Creation and Management
----------------------------

Declare ``file`` using the writer type for the VTK dataset you want to create.
Use ``vtkhdf_image_file``, ``vtkhdf_rectilinear_file``, or
``vtkhdf_structured_file`` from the corresponding ``*_file_type`` module.

.. method-doc::

   call file%create(filename, [comm,] stat, errmsg [, mode] [, data_chunk_bytes])

   Create a VTKHDF file, truncating it if it already exists.

   * ``filename``: path to the file to create. The recommended extension is
     ``.vtkhdf``.
   * ``comm``: MPI communicator, omitted in serial builds. With
     ``USE_MPI_F08=ON`` (default), either ``integer`` or ``type(MPI_Comm)`` is
     accepted. With ``USE_MPI_F08=OFF``, only ``integer`` is accepted.
   * ``stat`` is ``0`` on success and ``1`` if HDF5 cannot create or truncate
     the file.
   * ``errmsg`` is allocated on failure. See :ref:`error-handling` for
     recovery and diagnostics.
   * ``mode``: optional supported writer mode; defaults to ``VTKHDF_STATIC``.
   * ``data_chunk_bytes``: optional positive ``int64`` target chunk
     size in bytes for point and cell data; defaults to ``128*1024`` (128 KiB).

   In MPI builds, all input arguments must match across the communicator.

.. method-doc::

   call file%flush()

   Flush the file's HDF5 buffers.

.. method-doc::

   call file%close()

   Finalize any open time step, close the file, and release resources. Users
   must call this explicitly; automatic Fortran finalization cannot perform
   collective cleanup.

Geometry Ordering
-----------------

Define the logical grid before registering or writing point or cell data.
Where the geometry interface permits separate coordinate writes, registration
and static point and cell writes may precede geometry. Static writes leave
geometry writable within the limits of the writer mode and time step.

In temporal files, supply the initial geometry before the first temporal
point or cell write and before finalizing the first time step. Geometry
supplied before the first step belongs to that step. Static and fixed-mesh
modes store a single geometry snapshot. In moving-mesh mode, each new step
may reuse the previous geometry or replace it. Complete any replacement
before writing temporal point or cell data for that step.

Grid Indices and Data Layout
----------------------------

Global point bounds specify inclusive logical indices in each of three
directions. Point and cell indices, ``array_origin``, and ``write_bounds``
use kind ``int32``. Cells are indexed by their lower-index corner.
For example, point indices ``3:8`` in one direction give cell indices
``3:7`` in that direction. In a singleton direction, points and cells use
the same single index.

Use the following Fortran array shapes for point and cell data. Include all
three spatial dimensions even for one- or two-dimensional grids.

.. list-table::
   :header-rows: 1

   * - Data
     - Fortran shape
   * - Scalar
     - ``(nx,ny,nz)``
   * - Multicomponent
     - ``(ncomp,nx,ny,nz)``

The supported numeric kinds are ``int8``, ``int32``, ``int64``, ``real32``,
and ``real64`` from ``iso_fortran_env``. All writes to one named array must have
the same type, kind, scalar/multicomponent interpretation, and component
count. The component count must be positive.

In Debug builds, unwritten point and cell data values default to quiet NaN
for real kinds, making missing data distinguishable from a valid zero.
In other builds, including Release, the writer leaves real HDF5 datasets
uninitialized, so unwritten real values are unspecified. This avoids the cost
of filling storage that the caller will overwrite. Integer values default
to zero in every build.
NaN does not mark a location hidden
(:ref:`see below <structured-hidden-locations>`).

.. warning::

   ``int8`` data uses VTK/ParaView-compatible unsigned-byte storage. Use only
   nonnegative values; negative ``int8`` values are not a portable interface.

Static Point and Cell Data
--------------------------

.. code-block:: fortran

   type(vtkhdf_cell_data_handle) :: cell_var
   type(vtkhdf_point_data_handle) :: point_var

.. method-doc::

   call file%write_cell_data(name, array, array_origin [, write_bounds] [, attribute] [, handle])
   call file%write_point_data(name, array, array_origin [, write_bounds] [, attribute] [, handle])

   Create a static point-data or cell-data array and write one rectangular
   region per calling rank.

   * ``name``: input name.
     The writer may adjust the name in the file to follow naming conventions
     and avoid collisions (see :ref:`names-and-handles`).
   * ``array``: rank-3 scalar or rank-4 multicomponent data, as above.
   * ``array_origin(3)``: global logical indices of the first spatial
     element of ``array``, independently of its Fortran lower bounds.
   * ``write_bounds(3,2)``: optional inclusive global bounds selecting the
     region to write. Column 1 gives lower bounds and column 2 gives upper
     bounds. The selection must lie within the global bounds for the association
     and within the global region represented by the array, from ``array_origin``
     through ``array_origin + spatial_shape - 1``, where ``spatial_shape`` gives
     the array's three spatial extents. If omitted, the entire array is written.
   * ``attribute``: optional character VTK role; see :doc:`common`.
   * ``handle``: optional output handle of the corresponding cell or point
     data type, for subsequent writes to the same named array.

   For example, with an actual array declared ``a(0:4,1,1)``,
   ``array_origin=[10,0,0]`` places ``a(0,1,1)`` at global index ``(10,0,0)``.
   A ``write_bounds`` selection from ``[11,0,0]`` to ``[13,0,0]`` writes
   ``a(1:3,1,1)``.

   Each call by name creates a new HDF5 dataset. The writer disambiguates
   repeated names.

.. method-doc::

   call file%write_cell_data(cell_var, array, array_origin [, write_bounds])
   call file%write_point_data(point_var, array, array_origin [, write_bounds])

   Write another region of the data identified by the handle. Placement and
   array arguments have the same meaning as in the calls by name.

   Static point and cell data are supported in all structured writer modes.
   You may write static data at any time after defining the logical grid and
   before closing the file, including after finalizing the last step.
   Further writes through a static handle update the same HDF5 dataset. The
   updated values apply to every step, including earlier steps.

Region Ownership and Collective Writes
--------------------------------------

Each rank may contribute different rectangular regions and may contribute
multiple regions to the same array. No Cartesian arrangement of ranks is
required.
All ranks must make the same sequence of calls for the same named arrays, with
matching numeric and component characteristics. Ranks with fewer regions
must therefore supply :ref:`empty contributions <structured-empty-regions>`
to complete that sequence.

For each array, the caller must supply data for every visible global point
or cell index exactly once. Hidden locations may be left unwritten. Overlapping
writes are forbidden; shared boundary points must have one writer. This rule
also applies to boundary-condition regions included in the global grid.
The library does not detect overlaps or incomplete coverage.

For an array containing halos, pass the full contiguous allocation and use
``write_bounds`` to select its owned interior. Passing a noncontiguous array
section may cause a compiler-generated copy.

.. _structured-empty-regions:

Empty Regions
~~~~~~~~~~~~~

To contribute an empty region, pass an array with zero extent in any spatial
dimension and omit ``write_bounds``. Alternatively, supply ``write_bounds``
with an upper bound less than its lower bound in any direction; the array
may then be nonempty.

``array_origin`` is still required, but its values are not checked against
the global grid for an empty region. Use ``[0,0,0]``, even if zero lies outside
the grid. The array must still have the correct numeric type, kind, and
scalar/multicomponent interpretation, including the component count.
An empty first call still creates the HDF5 dataset and returns a valid handle
when requested.

.. _structured-hidden-locations:

Hidden Locations
~~~~~~~~~~~~~~~~

The global grid is rectangular, but parts of it may be hidden to represent
holes or exclude boundary-condition regions from display. Write scalar
``int8`` point and/or cell data arrays named ``vtkGhostType``, as needed,
using the usual write methods. Each array specifies hidden locations for
its own association. No ``attribute`` argument is needed. Use these values:

.. list-table::
   :header-rows: 1

   * - Association
     - Visible
     - Hidden
   * - Point
     - ``0``
     - ``2`` (``HIDDENPOINT``)
   * - Cell
     - ``0``
     - ``32`` (``HIDDENCELL``)

For example, a cell mask for a region starting at global index ``(0,0,0)``
could be written as follows:

.. code-block:: fortran

   integer(int8) :: ghost(8,6,1)

   ghost = 0_int8
   ghost(3:4,2:3,1) = 32_int8
   call file%write_cell_data('vtkGhostType',ghost,array_origin=[0,0,0])

Write the mask for every location whose visibility must be specified.
Unwritten mask entries default to zero (visible). Other arrays may be left
unwritten at hidden locations. Unwritten real values are unspecified outside
Debug builds; the mask determines visibility independently of those values.
NaN values alone do not mark locations hidden.

Temporal Point and Cell Data
----------------------------

.. code-block:: fortran

   type(vtkhdf_cell_data_handle) :: cell_var
   type(vtkhdf_point_data_handle) :: point_var

.. method-doc::

   cell_var = file%register_temporal_cell_data(name, mold [, attribute])
   point_var = file%register_temporal_point_data(name, mold [, attribute])

   Register temporal point or cell data under the given name and return a handle.

   * ``name``: input name.
     The writer may adjust the name in the file to follow naming conventions
     and avoid collisions (see :ref:`names-and-handles`).
   * ``mold``: scalar for scalar data, or rank-1 array whose size is the
     number of components for multicomponent data. Its type, kind, and
     scalar/component interpretation determine those of later writes;
     its values are ignored.
   * ``attribute``: optional character VTK role, set at registration.

Define the logical grid before registration. Complete all registration before
the first time step starts. Placement is supplied on each write.

.. method-doc::

   call file%start_time_step(time)

   Start a new time step with the scalar ``real32`` or ``real64`` time value
   ``time``. In MPI builds, only rank zero's value is used; the call is collective.

.. method-doc::

   call file%write_cell_data(cell_var, array, array_origin [, write_bounds])
   call file%write_point_data(point_var, array, array_origin [, write_bounds])

   Write a region of point or cell data for the current time step. The array
   and placement arguments have the same meaning as in static writes. The
   values must match the registered numeric and component characteristics.
   Multiple calls may assemble one complete array.

.. method-doc::

   call file%finalize_time_step()

   Complete the current time step after all its temporal writes.

Write each registered point-data or cell-data array in the first time step.
In each subsequent step, the caller must either omit all writes to the array,
reusing its previous complete value, or supply a complete replacement. An
unwritten region in a replacement follows the build-dependent fill policy
above rather than reusing the previous snapshot. All-empty collective writes
still begin a replacement; reuse requires
omitting the calls on all ranks.

Region shapes and rank ownership may change between replacements. Every
replacement must cover all visible locations exactly once before the step is
finalized.

.. warning::

   VTK 9.7.1 can return stale point/cell data when time steps are requested
   out of order, including for fixed meshes. This is fixed in VTK 9.7.2
   (ParaView 6.2.1). For affected readers, disable caching:
   clear **Use Cache** in the ParaView reader properties and click **Apply**,
   or call ``reader.SetUseCache(False)`` when using VTK in Python.

Field Data
----------

See :doc:`field_data` for the shared interface. Field data writes supply a
complete value; they have no region-placement arguments and do not use the
incremental point/cell writing rules.

Example: Static Data with Halos
-------------------------------

With the file open and the logical grid defined, this excerpt writes two
regions of one static pressure array. The first call selects the owned interior
of an array with halos. The second call reuses the handle and writes the whole
array. The grid must cover both regions.

.. code-block:: fortran

   real(real64) :: pressure(0:5,0:4,1), next_pressure(2,3,1)
   integer(int32) :: owned(3,2)
   type(vtkhdf_cell_data_handle) :: pressure_var

   pressure = 1.0_real64
   next_pressure = 2.0_real64
   ! Interior subscripts (1:4,1:3,1) map to global indices (10:13,-2:0,0).
   owned(:,1) = [10,-2,0]
   owned(:,2) = [13,0,0]

   call file%write_cell_data('Pressure', pressure, &
       array_origin=[9,-3,0], write_bounds=owned, handle=pressure_var)
   call file%write_cell_data(pressure_var, next_pressure, array_origin=[14,-2,0])
