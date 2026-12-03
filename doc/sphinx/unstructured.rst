UnstructuredGrid
================

The ``vtkhdf_unstructured_file_type`` module defines the ``vtkhdf_unstructured_file``
derived type for writing VTKHDF UnstructuredGrid files.

Its mesh and data methods also apply to ``vtkhdf_unstructured_block`` pointers
returned by a :doc:`composite file writer <composite>`. The owning composite file
writer manages block creation, time stepping, flushing, and closing.

Optional VTK attribute roles, specified with the ``attribute`` argument, are
recognized by VTK 9.7.0 / ParaView 6.2.0 and later; older readers ignore these
designations while still reading the data. See :doc:`common`.

In the MPI build, all type-bound procedures are collective over the
communicator passed to ``create``. Every rank must call the same method
in the same order and supply identical values for all non-distributed
arguments.

File Creation and Management
----------------------------

.. code-block:: fortran

   use vtkhdf_unstructured_file_type
   type(vtkhdf_unstructured_file) :: file

.. _unstructured-create:

.. method-doc::

   call file%create(filename, [comm,] stat, errmsg [, mode] [, data_chunk_bytes])

   Create a VTKHDF UnstructuredGrid file, truncating it if it already exists.

   * ``filename``: path to the file to create. The recommended extension is
     ``.vtkhdf``.
   * ``comm``: MPI communicator. In MPI builds with ``USE_MPI_F08=ON``
     (default), this may be either ``integer`` or ``type(MPI_Comm)``.
     With ``USE_MPI_F08=OFF``, only the ``integer`` communicator
     interface is available. In serial builds, ``comm`` is omitted from
     the interface.
   * ``mode``: one of ``VTKHDF_STATIC``, ``VTKHDF_FIXED_MESH``,
     ``VTKHDF_MOVING_MESH``, or ``VTKHDF_DYNAMIC_MESH``. The default is
     ``VTKHDF_STATIC``.
   * ``data_chunk_bytes`` is an optional positive ``int64`` target chunk size
     in bytes for chunked HDF5 datasets storing mesh-sized data. The default is
     ``128*1024`` (128 KiB).
   * ``stat`` is ``0`` on success and ``1`` if HDF5 cannot create or truncate
     the file.
   * ``errmsg`` is allocated on failure. See :ref:`error-handling` for
     recovery and diagnostics.

.. method-doc::

   call file%close()

   Finalize any open time step, close the file, and release resources. Call
   this explicitly; automatic Fortran finalization cannot perform collective
   cleanup.

.. method-doc::

   call file%flush()

   Flush the file's HDF5 buffers.

Writer Modes
~~~~~~~~~~~~
The writer supports all four modes:

* ``VTKHDF_STATIC`` (default): fixed mesh and static point, cell, and field
  data; no time stepping.
* ``VTKHDF_FIXED_MESH``: fixed mesh and static or temporal point, cell, and
  field data.
* ``VTKHDF_MOVING_MESH``: fixed mesh topology with temporal geometry;
  point and cell data may be static or temporal.
* ``VTKHDF_DYNAMIC_MESH``: temporal mesh topology and geometry;
  point and cell data must be temporal.

Field data may be static or temporal in all temporal modes.

The mode constants are exported by ``vtkhdf_unstructured_file_type`` and
``vtkhdf_file_modes``.

Register temporal data before time stepping. Write values for the current
step through the handles returned by registration. Static data is independent
of time stepping.

Mesh Data
---------

These procedures write the portion of an unstructured mesh provided by the
calling MPI rank.

.. code-block:: fortran

   use vtkhdf_unstructured_file_type
   type(vtkhdf_unstructured_file) :: file

.. method-doc::

   call file%write_mesh(points, cnode, xcnode, types)

   Write the full mesh, geometry and topology.

.. method-doc::

   call file%write_mesh_topology(cnode, xcnode, types)

   Write only topology. This is mainly used with ``VTKHDF_MOVING_MESH`` or
   ``VTKHDF_DYNAMIC_MESH`` when geometry is written separately.

.. method-doc::

   call file%write_mesh_geometry(points)

   Write only geometry.

The array arguments are the same in all cases:

* ``points``: ``real32`` or ``real64`` array of shape ``(3,npoints)``
  containing point coordinates. Supply all three coordinate components,
  including for 1D or 2D meshes; unused components may be set to zero.

* ``cnode``, ``xcnode``: ``int32`` or ``int64`` rank-1 arrays describing
  the mesh topology in compressed sparse row (CSR) format:

  - ``cnode`` contains the concatenated cell-node connectivity lists.
  - ``xcnode`` contains the starting index of each cell's connectivity in
    ``cnode``. For cell ``i``, ``cnode(xcnode(i):xcnode(i+1)-1)`` is its
    node list. ``size(xcnode)`` must equal ``ncells + 1``, and its final
    element equals ``size(cnode)`` + 1.

  CSR indexing is 1-based, following Fortran conventions. Conversion to the
  0-based VTKHDF representation is handled internally.

* ``types``: an ``int8`` array of length ``ncells`` containing VTK cell type
  codes. Named constants such as ``VTK_TETRA`` and ``VTK_HEXAHEDRON`` are
  provided by ``vtkhdf_vtk_cell_types`` (see :doc:`vtk_cell_types`).
  Polyhedron cells (``VTK_POLYHEDRON``) are currently unsupported.

.. _unstructured-empty-contributions:

A rank with no local cells still participates in collective mesh writes. It
passes ``points`` of shape ``(3,0)``, empty ``cnode`` and ``types`` arrays,
and ``xcnode=[1]`` with the same integer kind as ``cnode``. For collective
point and cell data writes, it passes arrays with zero tuples and the same
component count as on other ranks. At least one rank must supply cells.

.. _unstructured-mesh-updates:

Temporal Mesh Data
~~~~~~~~~~~~~~~~~~
Write the mesh before writing any associated point or cell data.

* In ``VTKHDF_STATIC`` and ``VTKHDF_FIXED_MESH`` modes, write geometry and
  topology once. Use ``write_mesh`` or call ``write_mesh_geometry`` and
  ``write_mesh_topology`` separately, in either order.
* In ``VTKHDF_MOVING_MESH`` mode, write topology once. Use ``write_mesh``
  to write the fixed topology and initial geometry together, or supply them
  separately. When updating geometry, keep the point count unchanged on
  every rank.
* In ``VTKHDF_DYNAMIC_MESH`` mode, use ``write_mesh`` to write or replace
  geometry and topology together. Separate calls can be made in either order.
  If any rank's point count changes, rewrite topology in the same step. When
  rewriting topology, you can reuse the existing geometry if every connectivity
  index still refers to a local point and each rank has both points and cells
  or neither. Otherwise, rewrite geometry in the same step.

In temporal modes:

* Any mesh component (topology or geometry) written before the first call
  to ``start_time_step`` is regarded as being written for the first time
  step.

* It is an error to write any mesh component more than once for a single
  time step.

* If a mesh component is not written for a given time step, its most
  recently written value is used.

* Once temporal point or cell data is written for a time step, no mesh component
  may be written until the next step.


Point and Cell Data
-------------------
The ``write_cell_data`` and ``write_point_data`` methods accept a name for
static data or a handle for temporal data. Write the associated mesh before
writing either kind of data.

.. code-block:: fortran

   use vtkhdf_unstructured_file_type
   type(vtkhdf_unstructured_file) :: file
   type(vtkhdf_cell_data_handle) :: cell_var
   type(vtkhdf_point_data_handle) :: point_var

Static Data
~~~~~~~~~~~
These writes by name are supported in ``VTKHDF_STATIC``,
``VTKHDF_FIXED_MESH``, and ``VTKHDF_MOVING_MESH`` modes.

.. method-doc::

   call file%write_cell_data(name, array [, attribute])
   call file%write_point_data(name, array [, attribute])

   Write the supplied ``array`` as new cell or point data under the given name.
   The writer may adjust the name in the file to follow naming conventions
   and avoid collisions (see :ref:`names-and-handles`).
   Scalar data uses a rank-1 ``array``; multicomponent data uses a rank-2
   ``array`` whose first dimension indexes components. The last dimension
   indexes mesh entities and must have extent ``ncells`` (cell data) or
   ``npoints`` (point data).
   Supported types are ``real32``, ``real64``, ``int8``, ``int32`` and
   ``int64``.

   The optional ``attribute`` argument designates a VTK role, such as
   ``Tensors`` or ``GlobalIds``; see :doc:`common` for attribute conventions.

Static data is independent of time stepping and retains its values as the mesh
moves. It may be written at any time after defining the mesh and before closing
the file.
No temporal registration or repeated writes are needed. Static writes do not
prevent a subsequent geometry update during the same step.

.. warning::

   ``int8`` data is written using VTK/ParaView-compatible 8-bit
   unsigned storage. Use only nonnegative values. Negative ``int8``
   values are not a supported portable interface.

.. note::

   A tensor value represented by a rank-2 Fortran array must be packed into
   a rank-1 component tuple. Supply tensor data for the mesh as a rank-2
   array of shape ``(ncomp,nentities)``, including for a single entity;
   separate array dimensions for tensor rows and columns are not supported.
   VTK and ParaView receive one multicomponent tuple per mesh entity.

Temporal Data
~~~~~~~~~~~~~
Register temporal point and cell data before the first call to
``start_time_step``. Write their values during an open time step.

.. method-doc::

   cell_var = file%register_temporal_cell_data(name, mold [, attribute])
   point_var = file%register_temporal_point_data(name, mold [, attribute])

   Register temporal cell or point data under the given name and return a handle.
   The writer may adjust the name in the file to follow naming conventions
   and avoid collisions (see :ref:`names-and-handles`).
   The type and kind of ``mold`` determine the stored numeric type. For scalar
   data, pass a scalar ``mold``. For multicomponent data, pass a rank-1 ``mold``
   whose size equals the number of components. The value of ``mold`` is
   never referenced. Supported types are ``real32``, ``real64``, ``int8``,
   ``int32`` and ``int64``.

   The optional ``attribute`` argument designates a VTK role at registration;
   see :doc:`common` for attribute conventions.

   The returned handle is opaque; user code should store it and pass it
   to later temporal writes.

   .. warning::

      ``int8`` data is written using VTK/ParaView-compatible 8-bit
      unsigned storage. Use only nonnegative values. Negative ``int8``
      values are not a supported portable interface.

.. _unstructured-time-stepping:

.. method-doc::

   call file%start_time_step(time)

   Start a new time step with the scalar ``real32`` or ``real64`` time value
   ``time``. In MPI builds, only rank zero's value is used; the call is collective.

   Write each registered point-data or cell-data array once during the first
   time step.

.. method-doc::

   call file%write_cell_data(cell_var, array)
   call file%write_point_data(point_var, array)

   Write ``array`` for the current time step using the handle returned at
   registration. Match the type, kind, scalar or multicomponent interpretation,
   and component count of the registered ``mold``. The last dimension of
   ``array`` must have extent ``ncells``
   (cell data) or ``npoints`` (point data) for the current mesh.

   After the first time step, you can omit a write to reuse the most recently
   written values if the relevant point or cell count is unchanged on every
   rank since the last write. Ensure the reused tuples still match the current
   local points or cells in order. Write each registered point-data or cell-data
   array at most once per step.

.. method-doc::

   call file%finalize_time_step()

   Complete the current time step after all its temporal writes. Starting
   another step or closing the file also finalizes an open step.

Field Data
----------
See :doc:`field_data` for the shared static and temporal field data interface,
supported values, array interpretation, and MPI requirements.

Workflow by Mode
----------------

In every mode, static field data may be written by name at any point after
file creation and before closing the file, independently of mesh writes.

.. rubric:: ``VTKHDF_STATIC``

* Write the mesh once using the :ref:`mesh-writing options <unstructured-mesh-updates>`.
* Then write static point and cell data by name:

  - ``call file%write_point_data(name, array [, attribute])``
  - ``call file%write_cell_data(name, array [, attribute])``

Time stepping and temporal registration are not allowed.

.. rubric:: ``VTKHDF_FIXED_MESH``

* Write the mesh once using the :ref:`mesh-writing options <unstructured-mesh-updates>`.
* Write static cell and point data (may be done at any time after the mesh)

  - ``call file%write_cell_data(name, array [, attribute])``
  - ``call file%write_point_data(name, array [, attribute])``

* Register temporal data before the first time step:

  - ``cell_var = file%register_temporal_cell_data(name, mold [, attribute])``
  - ``point_var = file%register_temporal_point_data(name, mold [, attribute])``
  - ``field_var = file%register_temporal_field_data(name, mold)``

* Then, for each step:

  * ``call file%start_time_step(time)``
  * Write temporal data as needed:

    - ``call file%write_cell_data(cell_var, array)``
    - ``call file%write_point_data(point_var, array)``
    - ``call file%write_field_data(field_var, data [, as_vector])``

  * ``call file%finalize_time_step``

.. rubric:: ``VTKHDF_MOVING_MESH``

* Write topology once, either with ``write_mesh_topology`` or with the initial
  geometry using ``write_mesh``.

* Register temporal data before the first time step:

  - ``cell_var = file%register_temporal_cell_data(name, mold [, attribute])``
  - ``point_var = file%register_temporal_point_data(name, mold [, attribute])``
  - ``field_var = file%register_temporal_field_data(name, mold)``

* Then, for each step:

  * ``call file%start_time_step(time)``
  * Call ``write_mesh_geometry`` to supply the initial geometry if needed or
    to update it in a later step.
    Follow the :ref:`mesh-update rules <unstructured-mesh-updates>`.
  * Write temporal data as needed:

    - ``call file%write_cell_data(cell_var, array)``
    - ``call file%write_point_data(point_var, array)``
    - ``call file%write_field_data(field_var, data [, as_vector])``

  * ``call file%finalize_time_step``

Static point and cell data may be written by name at any time after
defining the mesh and before closing the file. They are independent of time
stepping and retain their values as the mesh moves.

.. rubric:: ``VTKHDF_DYNAMIC_MESH``

* Write the initial mesh before or during the first step.

* Register temporal data before the first time step:

  - ``cell_var = file%register_temporal_cell_data(name, mold [, attribute])``
  - ``point_var = file%register_temporal_point_data(name, mold [, attribute])``
  - ``field_var = file%register_temporal_field_data(name, mold)``

* Then, for each step:

  * ``call file%start_time_step(time)``

  * Supply the initial mesh if needed, or update the mesh according to the
    :ref:`mesh-update rules <unstructured-mesh-updates>`.

  * Write temporal data as needed:

    - ``call file%write_cell_data(cell_var, array)``
    - ``call file%write_point_data(point_var, array)``
    - ``call file%write_field_data(field_var, data [, as_vector])``

  * ``call file%finalize_time_step``

Point and cell data must be temporal in this mode. Point counts, cell counts,
connectivity, and geometry may all vary from one step to the next.

.. toctree::
   :hidden:
   :maxdepth: 1

   vtk_cell_types
   stitching
