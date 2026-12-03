===================
fVTKHDF User Manual
===================

fVTKHDF is a Fortran library for writing
`VTKHDF <https://docs.vtk.org/en/latest/vtk_file_formats/vtkhdf_file_format/index.html>`_
files for VTK and ParaView.

.. _dataset-types-and-writers:

Dataset Types and Writers
-------------------------

Each *simple* VTK dataset has its own mesh. A *composite* VTK dataset groups
those datasets into blocks. All simple writers support cell and field data,
and all except HyperTreeGrid support point data.

* **ImageData, RectilinearGrid, and StructuredGrid**: logically rectangular
  grids. ImageData uses uniform spacing; RectilinearGrid is defined by the
  Cartesian product of three coordinate vectors; StructuredGrid gives each point
  explicit physical coordinates. RectilinearGrid and StructuredGrid also
  support moving geometry with fixed logical grids.

* **UnstructuredGrid**: meshes with arbitrary cell connectivity,
  supporting moving geometry and changing topology.

* **HyperTreeGrid**: tree-based adaptive mesh refinement on a
  rectilinear grid of root cells, supporting moving geometry and changing
  refinement.

* **MultiBlockDataSet (MB) and PartitionedDataSetCollection (PDC)**:
  two representations of a composite VTK dataset containing simple blocks.
  Blocks form a flat collection by default and can be organized into a hierarchy
  with the shared assembly API. Each block selects its own mode; temporal
  blocks share a common timeline.

.. list-table::
   :header-rows: 1

   * - VTK dataset type
     - File writer type
     - Module
   * - :doc:`ImageData <image>`
     - ``vtkhdf_image_file``
     - ``vtkhdf_image_file_type``
   * - :doc:`RectilinearGrid <rectilinear>`
     - ``vtkhdf_rectilinear_file``
     - ``vtkhdf_rectilinear_file_type``
   * - :doc:`StructuredGrid <structured_grid>`
     - ``vtkhdf_structured_file``
     - ``vtkhdf_structured_file_type``
   * - :doc:`UnstructuredGrid <unstructured>`
     - ``vtkhdf_unstructured_file``
     - ``vtkhdf_unstructured_file_type``
   * - :doc:`HyperTreeGrid <hypertree>`
     - ``vtkhdf_hypertree_file``
     - ``vtkhdf_hypertree_file_type``
   * - :doc:`MultiBlockDataSet <composite>`
     - ``vtkhdf_mb_file``
     - ``vtkhdf_mb_file_type``
   * - :doc:`PartitionedDataSetCollection <composite>`
     - ``vtkhdf_pdc_file``
     - ``vtkhdf_pdc_file_type``

The ``vtkhdf_vtk_cell_types`` module provides :doc:`VTK cell type codes
<vtk_cell_types>` for UnstructuredGrid.

Data and Writer Modes
---------------------

For simple VTK datasets, point and cell data associate scalar or multicomponent
values with mesh entities; field data associates values with the VTK dataset
as a whole. Their writers share conventions for static writes by name and
temporal registration followed by writes through handles. Field data uses a
common interface and array interpretation across simple VTK dataset types.
Structured writers additionally support rectangular region placement and
incremental point/cell writes.

Writers for simple VTK datasets support subsets of the shared modes
``VTKHDF_STATIC``, ``VTKHDF_FIXED_MESH``, ``VTKHDF_MOVING_MESH``, and
``VTKHDF_DYNAMIC_MESH``. The last three modes produce temporal VTK datasets.
See :doc:`common` for mode definitions and shared conventions, and
:doc:`field_data` for the field data interface.

Reader Compatibility
--------------------

Use the latest stable release of ParaView, or the latest stable VTK release
if you read files directly.

fVTKHDF writes VTKHDF version 2.8. Basic ImageData and UnstructuredGrid
output works with ParaView 5.13 and later. VTK's reader support varies by
VTK dataset type and feature. The dataset chapters document known version
requirements, limitations, and workarounds.

Parallel and Serial I/O
-----------------------

In MPI builds, parallel HDF5 uses MPI-IO to write mesh and data collectively
to a single shared file. The library manages HDF5 operations and MPI
coordination internally. Writer methods are collective over the communicator
supplied at file creation; all participating ranks must make the same sequence
of calls. See :doc:`common` for the collective-call requirements.

A serial build uses a standard HDF5 installation without MPI. The API is the
same, except that file creation omits the communicator argument.

Data Placement
~~~~~~~~~~~~~~

For UnstructuredGrid and HyperTreeGrid, each MPI rank contributes its local
mesh. Ranks with no local mesh still participate in collective writes. See
the empty-contribution arguments for :ref:`UnstructuredGrid
<unstructured-empty-contributions>` and :ref:`HyperTreeGrid
<hypertree-empty-contributions>`.

Each structured writer assembles caller-owned rectangular regions into one
global structured VTK dataset without recording rank partitions. The library
performs no repartitioning or data redistribution.

.. toctree::
   :hidden:
   :maxdepth: 1

   common
   structured_datasets
   unstructured
   hypertree
   composite
   field_data
