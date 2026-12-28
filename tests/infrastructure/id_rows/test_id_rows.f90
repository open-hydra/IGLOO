!> A parcel ID through a particle-file row (IGLOO_fmt J(w), an int64 carried as its bits): exact over the int64 range in
!  text (subnormal and Inf/NaN bit patterns included), a value wider than its field in asterisks, the bytes of an ID
!  below 1e8 those of today's I(w) of the same value; the exit and plane rows of a material that sheds children
!  (rec_id_layout wide) written as text by the writer, IDs above 1e8 in full; the width rule (rec_wide_ids) at its
!  limit, and the narrow exit row on both sides of it (an 8-digit ID joins the field before it); a steady sweep's
!  largest ID (sweepIdTop) from the pinned parcels of every group and from the births.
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
  call wide_rows()
  call width_rule()
  call id_top()
  if (nbad > 0) then
    write(*,'(A,I0,A)') '[FAIL] test_id_rows: ', nbad, ' check(s) failed'
    error stop 1
  endif
  write(*,'(A)') '[PASS] test_id_rows'
contains
  !> One exit row (L_EXIT) and one plane row (L_PLANE) of the wide layouts through rec_push, rec_emit and the text
  !  stream: the IDs 100100100101 and 100100101 (generation 3 of n0 = 100, its parent) in full, no asterisk.
  subroutine wide_rows()
    use IGLOO_records,   only: recList, partIndex, rec_setup, rec_id_layout, rec_push, rec_emit, ps_open, ps_head, &
                               ps_begin, ps_end, ps_close, recOn, STR_EXIT, STR_PLANE, L_EXIT, L_PLANE
    use IGLOO_variables, only: partBin
    integer(I8), parameter :: KID = 100100100101_I8, PAR = 100100101_I8
    character, parameter :: LF = achar(10)
    type(recList) :: le, lp
    type(partIndex) :: ie, ipl
    character(len=400) :: line
    integer :: ue, up, ios
    logical :: op
    partBin = .false.
    recOn = .true.
    call rec_setup()
    call rec_id_layout(.true.)
    open(newunit=ue, file='id-rows-exit.dat', access='stream', form='unformatted', status='replace')
    open(newunit=up, file='id-rows-plane.dat', access='stream', form='unformatted', status='replace')
    call ps_open(STR_EXIT, ue)
    call ps_open(STR_PLANE, up)
    call ps_head(STR_EXIT, ' variables="X"'//LF, 'A', 1, L_EXIT, '')
    call ps_head(STR_PLANE, ' variables="plane"'//LF, 'A', 1, L_PLANE, '')
    call ps_begin(1, 1, [.false.], 1)
    call rec_push(le, [0.1_R8, 0.2_R8, 0.3_R8, 300._R8, 1._R8, 0._R8, 1.e-6_R8, 1.e-8_R8, transfer(KID, 0._R8), &
                       400._R8, 1.e-5_R8], L_EXIT)
    call rec_push(lp, [1._R8, 0.1_R8, 0.2_R8, 0.3_R8, 1._R8, 0._R8, 0._R8, 300._R8, 1.e-5_R8, 1.e-12_R8, 1.e-6_R8, &
                       1._R8, 0._R8, transfer(KID, 0._R8), transfer(PAR, 0._R8), 1.e-3_R8, 1._R8], L_PLANE)
    call rec_emit(le, STR_EXIT, 1, KID)
    call rec_emit(lp, STR_PLANE, 1, KID)
    call ps_end()
    call ps_close(STR_EXIT, ie)
    call ps_close(STR_PLANE, ipl)
    inquire(unit=ue, opened=op); if (op) close(ue)
    inquire(unit=up, opened=op); if (op) close(up)
    line = ''
    open(newunit=ue, file='id-rows-exit.dat', status='old', action='read')
    read(ue, '(A)', iostat=ios) line
    read(ue, '(A)', iostat=ios) line
    close(ue)
    call ck(ios == 0 .and. index(line, '*') == 0 .and. index(line, repeat(' ', 8)//'100100100101') > 0, &
            'the wide exit row holds ID 100100100101 in 20 characters: '//trim(line(90:)))
    line = ''
    open(newunit=up, file='id-rows-plane.dat', status='old', action='read')
    read(up, '(A)', iostat=ios) line
    read(up, '(A)', iostat=ios) line
    close(up)
    call ck(ios == 0 .and. index(line, '*') == 0 .and. index(line, repeat(' ', 8)//'100100100101'// &
            repeat(' ', 11)//'100100101') > 0, 'the wide plane row holds ID 100100100101 and parent 100100101 in 20 '// &
            'characters each: '//trim(line(140:)))
  end subroutine wide_rows

  !> rec_wide_ids at ID_NARROW_MAX and one past it, and for a material that sheds children; the narrow exit row
  !  (L_EXIT at J8) of ID_NARROW_MAX splits on blanks into its 11 fields, of ID_NARROW_MAX + 1 into 10.
  subroutine width_rule()
    use IGLOO_records, only: rec_wide_ids, ID_NARROW_MAX
    type(fmtSpec) :: se
    character(len=200) :: b
    integer :: n, k
    integer(I8) :: id
    call ck(ID_NARROW_MAX == 9999999_I8, 'the narrow columns'' limit is 9 999 999')
    call ck(.not. rec_wide_ids(.false., ID_NARROW_MAX), 'rec_wide_ids: narrow at the largest ID 9 999 999')
    call ck(rec_wide_ids(.false., ID_NARROW_MAX + 1_I8), 'rec_wide_ids: wide at the largest ID 10 000 000')
    call ck(rec_wide_ids(.true., 1_I8), 'rec_wide_ids: wide for a material that sheds children')
    call fmt_compile(se, '(6F12.6,2E13.6E2,J8,I5,E13.6E2)')
    do k = 0, 1
      id = ID_NARROW_MAX + int(k, I8)
      b = ' '; n = 0
      call fmt_row(se, [0.1_R8, 0.2_R8, 0.3_R8, 300._R8, 1._R8, 0._R8, 1.e-6_R8, 1.13e-11_R8, transfer(id, 0._R8), &
                        400._R8, 1.e-5_R8], b, n)
      call ck(fields(b(1:n)) == 11 - k, 'the narrow exit row of ID '//trim(itoa(id))//': '//trim(itoa(int(fields(b(1:n)), &
              I8)))//' fields: '//b(80:n))
    enddo
  end subroutine width_rule

  !> sweepIdTop on a material of two groups: the pinned parcels of the second (10 000 000) and of the first
  !  (9 999 999) each set it, no births; then births over every rank above birthBase, at the limit and one above (the
  !  count passed, none in the rank's own list).
  subroutine id_top()
    use IGLOO_module,  only: sweepIdTop
    use IGLOO_data_phases, only: obj_material
    use IGLOO_records, only: rec_wide_ids
    type(obj_material) :: mat
    integer(I8) :: top
    mat%ngroups = 2
    allocate(mat%group(2))
    mat%birthBase = 0; mat%births%n = 0
    mat%group(1)%nInjected = 3; mat%group(2)%nInjected = 10000000
    top = sweepIdTop(mat, 0)
    call ck(top == 10000000_I8 .and. rec_wide_ids(.false., top), 'sweepIdTop: 10 000 000 pinned in group 2, no '// &
            'births: '//trim(itoa(top))//', wide')
    mat%group(1)%nInjected = 9999999; mat%group(2)%nInjected = 5
    top = sweepIdTop(mat, 0)
    call ck(top == 9999999_I8 .and. .not. rec_wide_ids(.false., top), 'sweepIdTop: 9 999 999 pinned in group 1: '// &
            trim(itoa(top))//', narrow')
    mat%group(1)%nInjected = 3; mat%group(2)%nInjected = 5
    mat%birthBase = 9999990; mat%births%n = 0
    top = sweepIdTop(mat, 9)
    call ck(top == 9999999_I8 .and. .not. rec_wide_ids(.false., top), 'sweepIdTop: 9 births above 9 999 990: '// &
            trim(itoa(top))//', narrow')
    top = sweepIdTop(mat, 10)
    call ck(top == 10000000_I8 .and. rec_wide_ids(.false., top), 'sweepIdTop: 10 births above 9 999 990: '// &
            trim(itoa(top))//', wide')
  end subroutine id_top

  integer function fields(t)
    character(len=*), intent(in) :: t
    integer :: i
    fields = 0
    do i = 1, len(t)
      if (t(i:i) /= ' ' .and. (i == 1)) fields = fields + 1
      if (i > 1) then
        if (t(i:i) /= ' ' .and. t(i-1:i-1) == ' ') fields = fields + 1
      endif
    enddo
  end function fields

  function itoa(i) result(t)
    integer(I8), intent(in) :: i
    character(len=24) :: t
    write(t, '(I0)') i
  end function itoa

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
