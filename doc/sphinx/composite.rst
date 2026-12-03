MultiBlock and PDC
==================

The MultiBlockDataSet (MB) and PartitionedDataSetCollection (PDC) writers
share an interface for writing collections of named simple VTK datasets in
one file. Each block has its own VTK dataset type, writer mode, mesh, and
associated data. All temporal blocks share one timeline.

Choosing the VTK Representation
-------------------------------

Choose the file type according to the composite
representation you want VTK's ``vtkHDFReader`` to produce:

.. list-table::
   :header-rows: 1

   * - Output of VTK's ``vtkHDFReader``
     - Fortran writer type
     - Module
   * - ``vtkMultiBlockDataSet`` (MB)
     - ``vtkhdf_mb_file``
     - ``vtkhdf_mb_file_type``
   * - ``vtkPartitionedDataSetCollection`` (PDC)
     - ``vtkhdf_pdc_file``
     - ``vtkhdf_pdc_file_type``

The writer type specifies the composite VTK dataset type recorded in the file.

Both writers use the same calls for block creation, mesh and data writes,
time stepping, flushing, and closing. Both use the same MPI data placement
rules.

For MultiBlockDataSet output, declare:

.. code-block:: fortran

   use vtkhdf_mb_file_type
   type(vtkhdf_mb_file) :: file

For PartitionedDataSetCollection output, declare instead:

.. code-block:: fortran

   use vtkhdf_pdc_file_type
   type(vtkhdf_pdc_file) :: file

In the interfaces below, ``file`` denotes either composite writer. Both
modules export the same block types, data handle types, ``VTKHDF_*`` mode
constants, and ``vtkhdf_version``.

The composite writer owns its blocks and handles file creation, time stepping,
flushing, and closing. ``add_block`` returns a typed pointer for writing the
block's mesh and data.

By default, a flat assembly is created; see :ref:`composite-assembly-construction`
for optional hierarchical organization.

Supported Blocks and Modes
--------------------------

The pointer type passed to ``add_block`` selects the simple VTK dataset type,
with the same choices and modes for MB and PDC:

.. list-table::
   :header-rows: 1

   * - VTK dataset type
     - Block pointer type
     - Supported modes
   * - :doc:`ImageData <image>`
     - ``vtkhdf_image_block``
     - Static, fixed mesh
   * - :doc:`RectilinearGrid <rectilinear>`
     - ``vtkhdf_rectilinear_block``
     - Static, fixed mesh, moving mesh
   * - :doc:`StructuredGrid <structured_grid>`
     - ``vtkhdf_structured_block``
     - Static, fixed mesh, moving mesh
   * - :doc:`UnstructuredGrid <unstructured>`
     - ``vtkhdf_unstructured_block``
     - Static, fixed mesh, moving mesh, dynamic mesh
   * - :doc:`HyperTreeGrid <hypertree>`
     - ``vtkhdf_hypertree_block``
     - Static, fixed mesh, moving mesh, dynamic mesh

The modes correspond to ``VTKHDF_STATIC``, ``VTKHDF_FIXED_MESH``,
``VTKHDF_MOVING_MESH``, and ``VTKHDF_DYNAMIC_MESH``; see :doc:`common`.
A block has the same geometry, data-writing interfaces, and reuse rules as
the standalone writer for its VTK dataset type. The corresponding chapters give
its mesh arguments, array shapes, region placement, and mode restrictions.

File Creation and Management
----------------------------

.. method-doc::

   call file%create(filename, [comm,] stat, errmsg [, data_chunk_bytes])

   Create a VTKHDF file with the composite VTK dataset type selected by the
   writer type, truncating the file if it already exists. Select the
   writer mode when adding each block.

   * ``filename``: output file path, normally ending in ``.vtkhdf``.
   * ``comm``: MPI communicator, omitted in serial builds. With
     ``USE_MPI_F08=ON`` (default), either ``integer`` or ``type(MPI_Comm)`` is
     accepted. With ``USE_MPI_F08=OFF``, only ``integer`` is accepted.
   * ``stat`` is ``0`` on success and ``1`` if HDF5 cannot create or truncate
     the file.
   * ``errmsg`` is allocated on failure. See :ref:`error-handling` for
     recovery and diagnostics.
   * ``data_chunk_bytes``: optional positive ``int64`` target chunk size,
     defaulting to ``128*1024`` (128 KiB), used by every block.

.. method-doc::

   call file%flush()

   Flush the shared file's HDF5 buffers.

.. method-doc::

   call file%close()

   Finalize any open time step, close every block and the shared file, and
   release their resources. All borrowed block pointers and their data handles
   become invalid. Call this explicitly; automatic Fortran finalization cannot
   perform collective cleanup. It releases local heap storage only; explicit
   ``close`` is required to release MPI/HDF5 resources.

In MPI builds, file and block I/O operations are collective over the communicator
passed to ``create``. All ranks must create the same blocks, with the same
types, names, and modes, and make calls in the same order. Distributed mesh
and point/cell data follow the corresponding simple writer's rules. See
:doc:`field_data` for field data arguments and :doc:`common` for the shared
collective-call rules.

Block Creation and Ownership
----------------------------

.. method-doc::

   call file%add_block(name, dataset [, mode])

   Create a block and return a pointer to it in ``dataset``.

   * ``name``: input block name.
     The writer may adjust the name in the file to follow naming conventions
     and avoid collisions (see :ref:`names-and-handles`).
   * ``dataset``: pointer of one of the five concrete block types above.
     The file allocates and initializes its target; the caller does not
     allocate it.
   * ``mode``: optional mode supported by that block type; defaults to
     ``VTKHDF_STATIC``.

In flat output, VTK's zero-based block indices follow the order of ``add_block``
calls.

Pointers to existing blocks remain valid when more blocks are added. The file
retains ownership of their targets: use the pointers for mesh and data writes,
and let the file manage their lifecycle. After ``file%close()``, discard or
nullify the pointers rather than accessing or deallocating their old targets.

Temporal blocks must be added before the first ``file%start_time_step`` call.
Static blocks may also be added later. Static and temporal blocks may coexist
in the same file.

For example, create a RectilinearGrid block named ``fluid`` and an
UnstructuredGrid block named ``solid``:

.. code-block:: fortran

   type(vtkhdf_rectilinear_block), pointer :: fluid
   type(vtkhdf_unstructured_block), pointer :: solid

   call file%add_block('fluid', fluid, mode=VTKHDF_MOVING_MESH)
   call file%add_block('solid', solid, mode=VTKHDF_FIXED_MESH)

Mesh and Data Writes
--------------------

Call mesh and data methods on the block pointer, with the same arguments as
for its standalone writer. For example, the RectilinearGrid block uses
``fluid%write_mesh(point_bounds, x, y, z)``; the UnstructuredGrid block
uses ``solid%write_mesh(points, cnode, xcnode, types)``. RectilinearGrid and
StructuredGrid also provide their usual ``write_mesh_geometry`` methods.

The :doc:`structured` interface applies to point/cell data in ImageData,
RectilinearGrid, and StructuredGrid blocks. The :doc:`unstructured` interface
applies to UnstructuredGrid blocks. HyperTreeGrid blocks use the cell methods
described in :doc:`hypertree`; they have no point data. All block types use
:doc:`field_data`, including the ``data=`` payload keyword and ``as_vector``
interpretation.

The ``vtkhdf_cell_data_handle``, ``vtkhdf_point_data_handle``, and
``vtkhdf_field_data_handle`` types are exported by both composite modules.
Each handle belongs to the block that created it. Supply it directly to that
block's write method.

Each block has independent namespaces for point data, cell data, and field
data. Each write by name creates a new HDF5 dataset, even if the name is
repeated. Subsequent writes use a handle where the block writer supports
them. Write field data through the block pointer.

When several blocks use a point-data or cell-data array with the same name,
keep its quantity, numeric type, and component count consistent across those
blocks so readers can treat it as one variable across the collection.

Shared Time Stepping
--------------------

The file is temporal when at least one block uses a temporal mode. A collection
with only static blocks has no time stepping. See
:ref:`composite-reader-compatibility` for version-specific limitations when
reading files that mix static and temporal blocks.

Register temporal point, cell, and field data through each block pointer
before the first step. Call the composite writer's time-stepping methods so
every temporal block receives the same steps and time values.

.. method-doc::

   call file%start_time_step(time)

   Start a step in every temporal block. ``time`` is a scalar ``real32`` or
   ``real64``; only rank zero's value is used in MPI builds. Starting another
   step first finalizes an open step. Static blocks are unaffected.

Within a step, update each block's geometry and data as required by its mode.
Omitted writes follow that block type's reuse rules. For example, a moving
RectilinearGrid block can reuse its coordinate vectors independently of its
point and cell data. Static field data may be written at any point after block
creation and before closing the file, including after time stepping.

.. method-doc::

   call file%finalize_time_step()

   Complete the open step in every temporal block. Closing the file also
   finalizes an open step.

Examples
--------

:repo:`example/mb_example1.F90` demonstrates UnstructuredGrid blocks, distributed
mesh partitions, and temporal point and cell data.
:repo:`example/pdc_example1.F90` demonstrates UnstructuredGrid and ImageData
blocks with a shared timeline. Both programs support serial and MPI builds.

.. _composite-assembly-construction:

Assembly Construction
---------------------

An assembly organizes blocks into a hierarchy of nodes and block references.
Its root node is created automatically and has index 0. In the default flat
assembly, all block references are direct children of the root.

The optional assembly construction methods group blocks under additional nodes.
A block may appear under more than one node. Each reference points to the
same block, with one mesh, one set of data, and one block writer.

For MB output, VTK's reader represents the assembly hierarchy as nested
``vtkMultiBlockDataSet`` objects. For PDC output, the reader represents the
hierarchy as a ``vtkDataAssembly`` associated with the
``vtkPartitionedDataSetCollection`` object.

.. method-doc::

   node = file%add_node(name [, parent])

   Add an assembly node and return its stable positive integer index.
   ``parent`` is the index of a previously added node. Omit it or pass zero
   to select the root. Node indices are local to the composite writer.

   The writer may adjust the name in the file to follow naming conventions
   and avoid collisions (see :ref:`names-and-handles`).
   A blank name defaults to ``Unnamed_Node``. Names are resolved when the
   assembly is committed; disambiguation does not change node indices.

.. method-doc::

   call file%add_block_ref(dataset [, parent])

   Add an explicit reference to an existing block under ``parent``. Omitted or
   zero ``parent`` means the root. ``dataset`` is a typed block pointer returned
   by this writer's ``add_block``.

   Adding the same block under the same parent again is a no-op and retains
   the first reference's position. References under different parents are
   allowed, including an explicit root reference alongside deeper placements.

An explicit reference suppresses that block's automatic root placement. Blocks
without explicit references remain at the root, so no stored block is omitted.
Explicit children appear in insertion order, including interleaved assembly
nodes and block references. Implicit root references follow all explicit root
children in block-creation order.

Every reference uses its block's established, globally disambiguated name.
Assembly node names need uniqueness only among siblings. Block-reference names
have priority within each parent. The writer disambiguates colliding node
names, including collisions with blocks implicitly retained at the root.

Block creation, mesh and data writes, and assembly construction may be
interleaved. The file contains the automatic flat assembly until you commit
the custom assembly. ``flush`` does not commit it.

.. method-doc::

   call file%set_assembly()

   Commit the assembly once while the file is open. This operation is collective
   in MPI builds. Calling it without custom construction is valid and preserves
   the default flat organization, with all blocks at the assembly root.

   Add all blocks, nodes, and block references before you commit the assembly.
   A second ``set_assembly`` call is invalid. After committing the assembly,
   you can continue to use existing block pointers and data handles and call
   ``flush`` or ``close``.

Normal ``close`` implicitly commits pending construction before closing block
resources. With no custom construction, it preserves the automatic flat
organization. Automatic Fortran finalization does not commit an assembly;
explicit collective cleanup still requires ``close``.

You can commit the assembly before time stepping starts, between steps, or
during an open step. The usual restriction on adding temporal blocks after
the first step still applies. The construction API provides no deletion or
move operations.

In MPI builds, ``add_node`` and ``add_block_ref`` perform no communication, but
all ranks must make matching construction calls with the same names, parent
indices, and corresponding blocks. Rank-zero-only construction is not
supported.

Invalid parents, blocks from another writer, and operations forbidden after
you commit the assembly are errors.

With the file open and the ``fluid`` and ``solid`` block pointers available,
this excerpt references the fluid block in two groups and commits the assembly.

.. code-block:: fortran

   integer :: regions, materials

   regions = file%add_node('Regions')
   call file%add_block_ref(fluid,parent=regions)
   call file%add_block_ref(solid,parent=regions)
   materials = file%add_node('Materials')
   call file%add_block_ref(fluid,parent=materials)
   call file%set_assembly()

:repo:`example/composite_assembly.F90` provides a complete serial/MPI example
with two placements of the fluid block.

.. _composite-reader-compatibility:

VTK Reader Compatibility
------------------------

These compatibility notes concern VTK's ``vtkHDFReader``, including its use in
ParaView. Each block retains the VTK reader version requirements of its simple
dataset type;
see :doc:`image`, :doc:`rectilinear`, :doc:`structured_grid`, and :doc:`hypertree`.

.. warning::

   The following limitations were observed for both composite representations
   with VTK 9.7.2, including the VTK build bundled with ParaView 6.2.1.

   .. list-table::
      :header-rows: 1
      :widths: 25 45 30

      * - Feature
        - Known limitation
        - Workaround
      * - Mixed static and temporal blocks
        - The reader can lose time information, omit blocks or data, or terminate.
        - For affected readers, use a temporal mode for every block if any block
          is temporal. Use ``VTKHDF_FIXED_MESH`` for blocks whose mesh and data
          are constant. Write their mesh and arrays once without registering
          temporal arrays.
      * - Block field data
        - The reader omits static and temporal field data arrays stored on
          composite blocks.
        - Use standalone output when field data is required. For hypertree files,
          also observe the :ref:`field-cache limitation <hypertree-reader-limitations>`.
      * - Composite temporal state
        - The reader can lose time-step information and fail to read point/cell
          arrays in ImageData, RectilinearGrid, and StructuredGrid blocks.
        - Write the affected datasets as standalone files. Changing array
          selections after metadata discovery and before the first data request
          can avoid the state reset in the tested reader.
