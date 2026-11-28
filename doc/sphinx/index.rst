===================
The fVTKHDF Library
===================

fVTKHDF is a modern Fortran library for writing VTKHDF files readable by VTK
and ParaView.
It targets MPI-parallel HPC workflows and uses parallel HDF5 for collective I/O.
A serial build is also available.

* :doc:`installation`: prerequisites, serial and MPI builds, examples, and
  integration with your project.
* :doc:`Tutorial <tutorial>`: write VTKHDF files and view the results in ParaView.
* :doc:`User Manual <reference>`: writer interfaces, dataset types, and reader
  compatibility.

.. toctree::
   :hidden:
   :maxdepth: 1

   installation
   Tutorial <tutorial>
   User Manual <reference>
