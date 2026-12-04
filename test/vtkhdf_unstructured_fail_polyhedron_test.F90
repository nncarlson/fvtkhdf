program vtkhdf_unstructured_fail_polyhedron_test

  use, intrinsic :: iso_fortran_env, only: int8, int64, real64
  use vtkhdf_test_env
  use vtkhdf_unstructured_file_type
  use vtkhdf_vtk_cell_types, only: VTK_TETRA
#ifdef USE_MPI
  use mpi
#endif
  implicit none

  type(vtkhdf_unstructured_file) :: file
  integer :: rank, nproc, stat
  integer(int8) :: types(1)
  real(real64) :: points(3,4)
  character(8) :: entry
  character(:), allocatable :: filename, errmsg

  call test_env_init(rank, nproc)
  call get_command_argument(1, entry)
  filename = 'unstructured_fail_polyhedron_' // trim(entry) // '.vtkhdf'

#ifdef USE_MPI
  call file%create(filename, MPI_COMM_WORLD, stat, errmsg)
#else
  call file%create(filename, stat, errmsg)
#endif
  if (stat /= 0) error stop errmsg

  types = VTK_TETRA
  if (rank == nproc - 1) types = 42_int8  ! VTK_POLYHEDRON

  select case (entry)
  case ('mesh')
    points = reshape([0,0,0, 1,0,0, 0,1,0, 0,0,1], [3,4])
    call file%write_mesh(points, [1,2,3,4], [1,5], types)
  case ('topology')
    call file%write_mesh_topology([1_int64,2_int64,3_int64,4_int64], [1_int64,5_int64], types)
  case default
    error stop 'Expected mesh or topology'
  end select

  call file%close()
  call test_env_finalize()
end program vtkhdf_unstructured_fail_polyhedron_test
