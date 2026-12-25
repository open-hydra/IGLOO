!> A breakup child's scatter-marker phase (IGLOO_Lib_Statistics childPhase) on three sets of child IDs (childID): the
!  first child of each of 25 generation-1 parcels (n0 = 25, generation 2), the first generation-4 descendants of
!  1000 pinned parcels (n0 = 9000000, IDs above 2**53) and the 1000 children of one parcel; each set's phases all
!  distinct, their mean within four standard deviations of 1/2 (4/sqrt(12 N)) and their empirical law within the
!  Kolmogorov-Smirnov bound of the uniform one at 0.1 %: D_N <= 1.95/sqrt(N).
program test_scatter_phase
  use, intrinsic :: iso_fortran_env, only: I8 => int64, R8 => real64
  use IGLOO_data_phases,    only: childID
  use IGLOO_Lib_Statistics, only: childPhase
  implicit none
  integer, parameter :: NB = 9000000
  integer(I8) :: a(25), b(1000), c(1000), p
  integer :: k, g, nbad
  nbad = 0
  do k = 1, 25
    a(k) = childID(25, childID(25, int(k, I8), 1), 1)
  enddo
  do k = 1, 1000
    p = int(k, I8)
    do g = 1, 4
      p = childID(NB, p, 1)
    enddo
    b(k) = p
    c(k) = childID(25, 26_I8, k)
  enddo
  call ck(minval(b) > 2_I8**53, 'set B: every ID above 2**53')
  call phases(a, 'set A: the first child of 25 generation-1 parcels (n0 = 25)')
  call phases(b, 'set B: 1000 generation-4 first children (n0 = 9000000)')
  call phases(c, 'set C: the 1000 children of parcel 26 (n0 = 25)')
  if (nbad > 0) then
    write(*,'(A,I0,A)') '[FAIL] test_scatter_phase: ', nbad, ' check(s) failed'
    error stop 1
  endif
  write(*,'(A)') '[PASS] test_scatter_phase'
contains
  subroutine phases(ids, what)
    integer(I8),      intent(in) :: ids(:)
    character(len=*), intent(in) :: what
    real(R8) :: u(size(ids)), t, mean, bound, dks, n
    integer :: i, j, nd
    do i = 1, size(ids)
      u(i) = childPhase(ids(i))
    enddo
    do i = 2, size(u)
      t = u(i); j = i - 1
      do while (j >= 1)
        if (u(j) <= t) exit
        u(j + 1) = u(j); j = j - 1
      enddo
      u(j + 1) = t
    enddo
    nd = 1
    do i = 2, size(u)
      if (u(i) /= u(i - 1)) nd = nd + 1
    enddo
    mean = sum(u)/real(size(u), R8)
    n = real(size(u), R8)
    bound = 4._R8/sqrt(12._R8*n)
    dks = 0._R8
    do i = 1, size(u)
      dks = max(dks, real(i, R8)/n - u(i), u(i) - real(i - 1, R8)/n)
    enddo
    write(*,'(A,I0,A,I0,A,F8.5,A,F7.5,A,F7.5,A,F7.5)') '  '//what//': ', nd, ' distinct of ', size(u), ', mean ', mean, &
                                        ', |mean - 1/2| bound ', bound, ', D_N ', dks, ' bound ', 1.95_R8/sqrt(n)
    call ck(nd == size(u), what//': every phase distinct')
    call ck(abs(mean - 0.5_R8) <= bound .and. minval(u) >= 0._R8 .and. maxval(u) < 1._R8, &
            what//': phases in [0, 1), mean within 4/sqrt(12 N) of 1/2')
    call ck(dks <= 1.95_R8/sqrt(n), what//': D_N within 1.95/sqrt(N) of the uniform law')
  end subroutine phases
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
end program test_scatter_phase
