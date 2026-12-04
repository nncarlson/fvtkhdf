Field Data
==========

Field data consists of values associated with a simple VTK dataset as a whole
rather than with its mesh points or cells. All writers for simple VTK datasets
provide the interface described here. Field data writes need not be ordered
with respect to mesh writes. Static field data may be written at any point
after file or block creation and before closing the file; temporal field data is
written within its corresponding time step.

In the signatures below, ``file`` denotes a standalone writer or a typed block
pointer returned by a :doc:`composite writer <composite>`. Write field data for
composite output through an individual block pointer. Field data belongs to
the simple VTK dataset represented by that block.
See :ref:`dataset-types-and-writers` for the available standalone writer
types and modules.

Values and Interpretation
-------------------------

The ``data`` argument may be a scalar, a rank-1 array, or a rank-2 array of
kind ``int32``, ``int64``, ``real32``, or ``real64``.
The kind constants are available from ``iso_fortran_env``.

VTK and ParaView interpret these values as tuples with one or more components:

.. list-table::
   :header-rows: 1
   :widths: 45 25 30

   * - Fortran argument
     - Number of tuples
     - Components per tuple
   * - Scalar ``data``
     - 1
     - 1
   * - Rank-1 ``data(n)``
     - ``n``
     - 1
   * - Rank-1 ``data(n)``, ``as_vector=.true.``
     - 1
     - ``n``
   * - Rank-2 ``data(ncomp,ntuples)``
     - ``ntuples``
     - ``ncomp``

``as_vector`` is optional and defaults to false. It may be true
only for rank-1 arguments. It changes the grouping into components and tuples;
it does not require three components or assign a geometric vector role.
For a rank-2 argument, each Fortran column is one tuple.

In MPI builds, all field data calls are collective. For writes, all ranks
must pass defined ``data`` arguments of the same type, kind, and shape and use
the same ``as_vector`` setting. Only rank zero's values are written.

.. note::

   String-valued field data is not currently supported by fVTKHDF due to
   incompatibilities between parallel HDF5 writing and VTK's string reading.

Static Field Data
-----------------

.. method-doc::

   call file%write_field_data(name, data [, as_vector])

   Write a complete static field-data value under the given name.

   * ``name``: input name.
     The writer may adjust the name in the file to follow naming conventions
     and avoid collisions (see :ref:`names-and-handles`).
   * ``data``: complete scalar or array value, interpreted as described above.
   * ``as_vector``: optional logical controlling rank-1 interpretation.

   Static field data is allowed in every writer mode. Each call creates a new
   HDF5 dataset, including when a name is repeated. No handle is returned, and
   writes are not incremental.

   In a temporal file, the value applies to every step. It may be written
   before time stepping, during or between steps, or after the last step has
   been finalized and before closing the file. Values written later also
   apply to earlier steps. No temporal registration is required.

Temporal Field Data
-------------------

.. code-block:: fortran

   type(vtkhdf_field_data_handle) :: field_var

.. method-doc::

   field_var = file%register_temporal_field_data(name, mold)

   Register temporal field data under the given name and return an opaque handle.

   * ``name``: input name.
     The writer may adjust the name in the file to follow naming conventions
     and avoid collisions (see :ref:`names-and-handles`).
   * ``mold``: scalar determining the numeric type and kind. Its value is
     ignored. It does not constrain the rank, shape, or component count of
     later writes.

   Registration is allowed only in a temporal mode and must precede the first
   call to ``start_time_step``.

.. method-doc::

   call file%write_field_data(field_var, data [, as_vector])

   Write the complete field-data value for the current time step.

   * ``field_var``: handle returned by registration.
   * ``data``: scalar or array with the registered type and kind.
   * ``as_vector``: optional logical controlling rank-1 interpretation.

   A time step must be open. Write at most once per handle per step.
   The rank, extents, and number of components may change between steps.

If a field-data write is omitted from a step, the writer reuses the most recent
value for that handle. Until the first write, the value is empty. These rules
are independent of the first-step requirements for point and cell data.

Example
-------

The following calls write three scalar tuples and one three-component tuple,
respectively, in a static file:

.. code-block:: fortran

   call file%write_field_data('values', data=[1.0,2.0,3.0])
   call file%write_field_data('direction', data=[1.0,0.0,0.0], as_vector=.true.)
