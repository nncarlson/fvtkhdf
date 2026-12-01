subroutine vtkhdf_assert(file, line, message)

  use vtkhdf_h5_c_binding
  use,intrinsic :: iso_fortran_env, only: error_unit

  character(*), intent(in) :: file
  integer, intent(in) :: line
  character(*), intent(in) :: message

  character(10) :: rank_str
  integer :: ierr

  rank_str = ''

#ifdef USE_MPI
  block
    use mpi
    integer :: rank
    logical :: mpi_is_init
    call MPI_Initialized(mpi_is_init, ierr)
    if (mpi_is_init) then
      call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)
      write(rank_str,'(a,i0,a)') '[R', rank, '] '
    end if
  end block
#endif

  ierr = H5Eprint2(H5E_DEFAULT, c_null_ptr)
  write(error_unit,'(/,4a,i0,2a)') trim(rank_str), 'Panic! Assertion failed at ', file, ':', line, ': ', message
  flush(error_unit)

#ifdef USE_MPI
  block
    use mpi
    call MPI_Abort(MPI_COMM_WORLD, 1, ierr)
  end block
#endif
  ! A fatal assertion must not return even if MPI_Abort does.
  error stop

end subroutine vtkhdf_assert
