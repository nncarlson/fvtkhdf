Structured Datasets
===================

Structured VTK datasets use a logical grid indexed by three integers. The
three dataset types differ in how they describe the grid's physical geometry.

* :doc:`ImageData <image>` describes a grid with uniform spacing along each axis.
* :doc:`RectilinearGrid <rectilinear>` describes a grid whose points are the
  Cartesian product of the coordinate vectors along the axes. Spacing can
  vary along each axis.
* :doc:`StructuredGrid <structured_grid>` describes a grid with explicit
  physical coordinates at each point, allowing curved or warped grids.

All three writers use a :doc:`common interface <structured>` for file
management, point and cell data, and time stepping.

.. toctree::
   :hidden:
   :maxdepth: 1

   Common Interface <structured>
   image
   rectilinear
   structured_grid
