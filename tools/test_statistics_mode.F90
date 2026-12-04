!***********************************************************************
!*                   GNU Lesser General Public License
!*
!* This file is part of the FV3 dynamical core.
!*
!* The FV3 dynamical core is free software: you can redistribute it
!* and/or modify it under the terms of the
!* GNU Lesser General Public License as published by the
!* Free Software Foundation, either version 3 of the License, or
!* (at your option) any later version.
!*
!* The FV3 dynamical core is distributed in the hope that it will be
!* useful, but WITHOUT ANY WARRANTY; without even the implied warranty
!* of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!* See the GNU General Public License for more details.
!*
!* You should have received a copy of the GNU Lesser General Public
!* License along with the FV3 dynamical core.
!* If not, see <http://www.gnu.org/licenses/>.
!***********************************************************************

!> @file
!! @brief Standalone regression test for statistics_mod::mode
!! @author Alink72
!!
!! Build and run from the repository root with a Fortran compiler:
!!   gfortran -fcheck=all tools/statistics.F90 tools/test_statistics_mode.F90 -o test_statistics_mode
!!   ./test_statistics_mode

!> @brief Verify mode() behavior for 1-D, 2-D, masked, and empty inputs.
program test_statistics_mode
  use statistics_mod, only: mode
  implicit none

  real(kind=4) :: a4(2,2), empty4(0)
  real(kind=8) :: a8(2,2), empty8(0)
  logical :: mask(2,2)
  integer :: failures

  failures = 0

  a4 = reshape([1.0, 2.0, 2.0, 3.0], [2,2])
  a8 = reshape([1.0d0, 2.0d0, 2.0d0, 3.0d0], [2,2])

  ! 1-D and 2-D inputs: most frequent value wins.
  call check_real4('mode_1d_real4', mode([1.0, 2.0, 2.0, 3.0]), 2.0)
  call check_real8('mode_1d_real8', mode([1.0d0, 2.0d0, 2.0d0, 3.0d0]), 2.0d0)
  call check_real4('mode_2d_real4', mode(a4), 2.0)
  call check_real8('mode_2d_real8', mode(a8), 2.0d0)

  ! Masked inputs: only selected elements are considered.
  mask = reshape([.true., .false., .true., .false.], [2,2])
  call check_real4('masked_mode_2d_real4', mode(a4, mask), 1.0)
  call check_real8('masked_mode_2d_real8', mode(a8, mask), 1.0d0)

  ! Empty inputs must return a defined, finite value instead of an
  ! uninitialized result. An all-false mask is a common empty-input case.
  mask = .false.
  call check_real4('empty_mode_1d_real4', mode(empty4), 0.0)
  call check_real8('empty_mode_1d_real8', mode(empty8), 0.0d0)
  call check_real4('empty_masked_mode_2d_real4', mode(a4, mask), 0.0)
  call check_real8('empty_masked_mode_2d_real8', mode(a8, mask), 0.0d0)

  if (failures == 0) then
     write(*,*) 'PASS: statistics_mod::mode regression tests'
  else
     write(*,*) 'FAIL: statistics_mod::mode regression tests: ', failures, ' failure(s)'
     stop 1
  endif

contains

  subroutine check_real4(name, actual, expected)
    character(len=*), intent(in) :: name
    real(kind=4), intent(in) :: actual, expected

    if (actual /= expected) then
       write(*,'(A,A,A,ES16.7,A,ES16.7)') 'FAIL: ', trim(name), &
            ' got ', actual, ' expected ', expected
       failures = failures + 1
    endif
  end subroutine check_real4

  subroutine check_real8(name, actual, expected)
    character(len=*), intent(in) :: name
    real(kind=8), intent(in) :: actual, expected

    if (actual /= expected) then
       write(*,'(A,A,A,ES24.15,A,ES24.15)') 'FAIL: ', trim(name), &
            ' got ', actual, ' expected ', expected
       failures = failures + 1
    endif
  end subroutine check_real8

end program test_statistics_mode
