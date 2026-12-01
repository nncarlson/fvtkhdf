#include "vtkhdf_assert.inc"
program vtkhdf_assert_test
  implicit none
  character(6) :: scenario

  interface
    subroutine vtkhdf_assert(file, line, message)
      character(*), intent(in) :: file
      integer, intent(in) :: line
      character(*), intent(in) :: message
    end subroutine
  end interface

  call get_command_argument(1, scenario)
  ASSERT(scenario /= 'assert', 'Debug assertion message')
  INSIST(scenario /= 'insist', 'Always-on assertion message')
  ! End normally so the checker detects a failed assertion that returns.
end program
