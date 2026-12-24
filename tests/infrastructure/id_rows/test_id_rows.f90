!> A parcel ID through a particle-file row (IGLOO_fmt J(w), an int64 carried as its bits): exact over the int64 range in
!  text (subnormal and Inf/NaN bit patterns included), a value wider than its field in asterisks, the bytes of an ID
!  below 1e8 those of today's I(w) of the same value.
program test_id_rows
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64
  use IGLOO_fmt, only: fmtSpec, fmt_compile, fmt_row
  implicit none
  type(fmtSpec) :: sj, si
  character(len=64) :: bj, bi
  integer :: nj, ni, nbad, k
  integer(I8), parameter :: BIG = 1152921504606846977_I8      !> 2**60 + 1: no real64 holds it
  !> IDs whose bits are a subnormal (below 2**52: every ID of today's decks) or an Inf/NaN pattern (from
  !  0x7FF0000000000000 on: generation 4 of n0 >= 9 209 650), signalling NaN included
  integer(I8), parameter :: ODD(6) = [1_I8, 4503599627370495_I8, 9218868437227405312_I8, 9218868437227405313_I8, &
                                      9221120237041090561_I8, huge(1_I8)]
  real(R8) :: w(1), w2(1)
  character(len=20) :: want
  nbad = 0
  call fmt_compile(sj, '(J20)')
  bj = ' '; nj = 0
  call fmt_row(sj, [transfer(BIG, 0._R8)], bj, nj)
  call ck(nj == 20 .and. bj(1:20) == ' 1152921504606846977', 'J20 of 2**60 + 1: '//bj(1:nj))
  call fmt_row(sj, [transfer(-huge(1_I8), 0._R8)], bj, nj)
  call ck(bj(21:40) == '-9223372036854775807', 'J20 of -(2**63 - 1): '//bj(21:nj))
  call fmt_compile(sj, '(J8)'); call fmt_compile(si, '(I8)')
  bj = ' '; nj = 0; bi = ' '; ni = 0
  call fmt_row(sj, [transfer(25025_I8, 0._R8)], bj, nj)
  call fmt_row(si, [25025._R8], bi, ni)
  call ck(nj == ni .and. bj(1:nj) == bi(1:ni), 'J8 of 25025 = I8 of 25025.0, byte for byte: '//bj(1:nj))
  bj = ' '; nj = 0
  call fmt_row(sj, [transfer(123456789_I8, 0._R8)], bj, nj)
  call ck(bj(1:nj) == '********', 'J8 of 123456789: asterisks, as the runtime''s I8: '//bj(1:nj))
  bi = ' '; ni = 0
  call fmt_compile(si, '(I20)')
  call fmt_row(si, [real(BIG, R8)], bi, ni)
  call ck(bi(1:ni) == repeat('*', 20), 'witness of the defect J closes: I20 of real(2**60 + 1): '//bi(1:ni))
  !> a J slot is only copied (rec_push, the list's growth) and printed: its bits survive whatever they encode
  call fmt_compile(sj, '(J20)')
  do k = 1, size(ODD)
    w = [transfer(ODD(k), 0._R8)]
    w2 = w
    bj = ' '; nj = 0
    call fmt_row(sj, w2, bj, nj)
    write(want, '(I20)') ODD(k)
    call ck(nj == 20 .and. bj(1:20) == want .and. transfer(w2(1), 0_I8) == ODD(k), 'J20 of '//trim(adjustl(want)))
  enddo
  if (nbad > 0) then
    write(*,'(A,I0,A)') '[FAIL] test_id_rows: ', nbad, ' check(s) failed'
    error stop 1
  endif
  write(*,'(A)') '[PASS] test_id_rows'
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
end program test_id_rows
