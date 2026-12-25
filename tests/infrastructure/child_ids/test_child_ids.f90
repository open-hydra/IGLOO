!> The child-ID rule (IGLOO_data_phases childID, childGen, childGenCap) against its closed form (tests/tools/child_ids.py):
!  the band starts of n0 = 25, the generation of the band edges, the deepest generation within int64, no band for
!  a group without pinned parcels.
program test_child_ids
  use, intrinsic :: iso_fortran_env, only: I8 => int64
  use IGLOO_data_phases, only: childID, childGen, childGenCap
  implicit none
  integer :: nbad
  nbad = 0
  call ck(childID(25, 1_I8, 1)          == 26_I8,       'childID(25, 1, 1) = 26')
  call ck(childID(25, 2_I8, 1)          == 1026_I8,     'childID(25, 2, 1) = 1026')
  call ck(childID(25, 25_I8, 1000)      == 25025_I8,    'childID(25, 25, 1000) = 25025')
  call ck(childID(25, 26_I8, 1)         == 25026_I8,    'childID(25, 26, 1) = 25026')
  call ck(childID(25, 25025_I8, 1000)   == 25025025_I8, 'childID(25, 25025, 1000) = 25025025')
  call ck(childID(25, 25026_I8, 1)      == 25025026_I8, 'childID(25, 25026, 1) = 25025026')
  call ck(childID(1, 1_I8, 1)           == 2_I8,        'childID(1, 1, 1) = 2')
  call ck(childID(8998, 8998_I8, 1000)  == 9006998_I8,  'childID(8998, 8998, 1000) = 9006998')
  call ck(childID(0, 1_I8, 1) == -1_I8 .and. childID(0, 7_I8, 3) == -1_I8 .and. childID(-2, 1_I8, 1) == -1_I8, &
          'childID of a group without pinned parcels (n0 = 0, -2) = -1, never an ID')
  call ck(childGen(25, 25_I8) == 0 .and. childGen(25, 26_I8) == 1 .and. childGen(25, 25025_I8) == 1 .and. &
          childGen(25, 25026_I8) == 2 .and. childGen(25, 25025025_I8) == 2 .and. childGen(25, 25025026_I8) == 3 .and. &
          childGen(25, 25025025025_I8) == 3 .and. childGen(25, 25025025026_I8) == 4, 'childGen at the band edges of n0 = 25')
  call ck(childGenCap(1) == 4 .and. childGenCap(25) == 4 .and. childGenCap(9214148) == 4, &
          'childGenCap 4 up to n0 = 9214148')
  call ck(childGenCap(9214149) == 3 .and. childGenCap(huge(1)) == 3, 'childGenCap 3 from n0 = 9214149 to huge(1)')
  call ck(childID(9214148, 9223371371362148_I8, 1000) == 9223371371371362148_I8, &
          'the last generation-4 ID of n0 = 9214148: 9223371371371362148 (int64 holds it)')
  if (nbad > 0) then
    write(*,'(A,I0,A)') '[FAIL] test_child_ids: ', nbad, ' check(s) failed'
    error stop 1
  endif
  write(*,'(A)') '[PASS] test_child_ids'
contains
  subroutine ck(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) then
      write(*,'(A)') '  [PASS] '//what
    else
      write(*,'(A)') '  [FAIL] '//what
      nbad = nbad + 1
    endif
  end subroutine ck
end program test_child_ids
