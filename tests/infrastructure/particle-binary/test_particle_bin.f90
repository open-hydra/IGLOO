!> The binary particle rows (particle-format = binary) word for word against the values pushed: a header and two
!  parcel blocks of the outloc layout with out-time (L_EXIT_T), written through the production writer (ps_head,
!  rec_push, rec_emit, the ordered window, slot 2 handed first) into ka-outloc.bin, then read back as bytes; then a
!  trajectory block (L_ROW, rec_break, rec_emit_traj) into ka-traj.bin: group, parent and image lead each row, the
!  image 3 from the row after the break. Every row word must be its value's 64 bits (a real field) or its integer
!  (an I field). ka-expected.txt lists the outloc words in hex (two 32-bit halves each) for check_ka.py, which reads
!  the file through scripts/igloo_particles.py.
program test_particle_bin
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64, I4 => int32
  use IGLOO_records,   only: recList, partIndex, rec_setup, rec_push, rec_emit, ps_open, ps_head, ps_begin, ps_end, &
                             ps_close, recOn, rec_layout, rec_row_layout, rec_break, rec_emit_traj, STR_EXIT, &
                             STR_TRAJ, L_EXIT_T, L_ROW
  use IGLOO_variables, only: partBin
  implicit none
  integer, parameter :: NF = 12, NC = NF + 1, NR = 3, NT = 3, NCT = 13
  character, parameter :: LF = achar(10)
  real(R8) :: v(NF, NR), t(NCT - 3, NT)
  integer(I8) :: want(NC, NR), wt(NCT, NT), w, hsz, rsz, fsize
  integer(I4) :: ncol, ngrp
  character(len=8) :: magic
  type(recList) :: l1, l2, l3
  type(partIndex) :: idx
  integer :: u, ue, r, c, nbad

  !> X Y Z T |u_p| alpha mdot Af ID time bc d_p: thirds and sevenths, -0.0, the smallest subnormal, huge, tiny, an ID
  !  wider than I8 (the text prints asterisks), codes 401 and 301
  v(:, 1) = [1._R8/3._R8, -0.1_R8, 2.5e-3_R8, 600.15_R8, 9.999968_R8, acos(-1._R8), 6.17e-4_R8, 1.e-4_R8, &
             transfer(9221120237041090561_I8, 0._R8), 1.234567890123e-3_R8, 401._R8, 11.89e-6_R8]
  v(:, 2) = [sign(0._R8, -1._R8), transfer(1_I8, 1._R8), huge(1._R8), 0.5_R8, 0._R8, -1._R8/7._R8, tiny(1._R8), &
             6.02214076e23_R8, transfer(1152921504606846977_I8, 0._R8), 0._R8, 301._R8, 1._R8 + epsilon(1._R8)]
  v(:, 3) = [0.1_R8, 0.2_R8, 0.3_R8, 273.15_R8, 25._R8, 1.e-12_R8, 1.e-30_R8, 2.e-4_R8, transfer(8_I8, 0._R8), &
             2.5e-2_R8, 0._R8, 42.e-6_R8]
  do r = 1, NR
    want(1, r) = 2_I8
    do c = 1, NF
      !> the bc column an int32 cast; the ID column (9) its int64 bits, the others their real64 bits
      if (c == 11) then
        want(c + 1, r) = nint(v(c, r), I8)
      else
        want(c + 1, r) = transfer(v(c, r), 0_I8)
      endif
    enddo
  enddo

  partBin = .true.
  recOn = .true.
  call rec_setup()
  open(newunit=u, file='ka-outloc.bin', access='stream', form='unformatted', status='replace')
  call ps_open(STR_EXIT, u)
  call ps_head(STR_EXIT, ' variables="X","Y","Z","T","|u<sub>p</sub>|","<greek>a</greek>","mdot","Af","ID","time",'// &
               '"bc","d<sub>p</sub>"'//LF, 'K', 2, rec_layout(STR_EXIT, .true., .false., .false.), '')
  call ps_begin(1, 2, [.false., .false.], 2)
  call rec_push(l1, v(:, 1), L_EXIT_T)
  call rec_push(l1, v(:, 2), L_EXIT_T)
  call rec_push(l2, v(:, 3), L_EXIT_T)
  call rec_emit(l2, STR_EXIT, 2, 8_I8)
  call rec_emit(l1, STR_EXIT, 1, 7_I8)
  call ps_end()
  call ps_close(STR_EXIT, idx)

  open(newunit=u, file='ka-outloc.bin', access='stream', form='unformatted', status='old', action='read')
  inquire(unit=u, size=fsize)
  read(u, pos=1) magic
  read(u, pos=17) hsz
  read(u, pos=25) rsz
  read(u, pos=33) ncol
  read(u, pos=37) ngrp
  nbad = 0
  if (magic /= 'IGLOOPRT' .or. rsz /= 8*NC .or. ncol /= NC .or. ngrp /= 2 .or. fsize /= hsz + NR*rsz) then
    write(*,'(A,A,A,4(I0,A))') '[FAIL] header: magic ', magic, ', row ', rsz, ' bytes, ', ncol, ' columns, ', ngrp, &
      ' groups, size ', fsize, ''
    nbad = nbad + 1
  endif
  open(newunit=ue, file='ka-expected.txt', status='replace')
  do r = 1, NR
    do c = 1, NC
      read(u, pos=hsz + int(r - 1, I8)*rsz + 8*(c - 1) + 1) w
      if (w /= want(c, r)) then
        write(*,'(A,2(I0,A),2Z8.8,A,2Z8.8)') '[FAIL] row ', r, ' column ', c, ': ', ibits(w, 32, 32), ibits(w, 0, 32), &
          ' written for ', ibits(want(c, r), 32, 32), ibits(want(c, r), 0, 32)
        nbad = nbad + 1
      endif
      write(ue,'(2Z8.8)') ibits(want(c, r), 32, 32), ibits(want(c, r), 0, 32)
    enddo
  enddo
  close(ue)
  close(u)

  !> A trajectory block (traj-variables' default columns, L_ROW: group, parent, image, then 10 fields, 104 bytes):
  !  parcel 5 of parent 2 in group 1, two rows, a 201 wrap to image 3, one row
  call rec_row_layout(.true., .true., 0, .false.)
  do r = 1, NT
    t(:, r) = [0.01_R8*r, -0.02_R8, 1._R8/(3._R8 + r), 10._R8, -1._R8/7._R8, sign(0._R8, -1._R8), 300._R8 + r, &
               6.e-4_R8, 1.1e-7_R8, transfer(5_I8, 0._R8)]
    wt(1:3, r) = [1_I8, 2_I8, merge(3_I8, 0_I8, r == NT)]
    do c = 1, NCT - 4
      wt(3 + c, r) = transfer(t(c, r), 0_I8)
    enddo
    wt(NCT, r) = 5_I8
  enddo
  open(newunit=u, file='ka-traj.bin', access='stream', form='unformatted', status='replace')
  call ps_open(STR_TRAJ, u)
  call ps_head(STR_TRAJ, ' variables="X","Y","Z","U","V","W","T","d<sub>p","m<sub>p","ID"'//LF, 'K', 1, &
               rec_layout(STR_TRAJ, .false., .false., .false.), '')
  call ps_begin(1, 1, [.false.], 1)
  call rec_push(l3, t(:, 1), L_ROW)
  call rec_push(l3, t(:, 2), L_ROW)
  call rec_break(l3, 3)
  call rec_push(l3, t(:, 3), L_ROW)
  call rec_emit_traj(l3, 1, 5_I8, 2_I8)
  call ps_end()
  call ps_close(STR_TRAJ, idx)

  open(newunit=u, file='ka-traj.bin', access='stream', form='unformatted', status='old', action='read')
  inquire(unit=u, size=fsize)
  read(u, pos=17) hsz
  read(u, pos=25) rsz
  read(u, pos=33) ncol
  if (rsz /= 8*NCT .or. ncol /= NCT .or. fsize /= hsz + NT*rsz) then
    write(*,'(A,3(I0,A))') '[FAIL] trajectory header: row ', rsz, ' bytes, ', ncol, ' columns, size ', fsize, ''
    nbad = nbad + 1
  endif
  do r = 1, NT
    do c = 1, NCT
      read(u, pos=hsz + int(r - 1, I8)*rsz + 8*(c - 1) + 1) w
      if (w /= wt(c, r)) then
        write(*,'(A,2(I0,A),2Z8.8,A,2Z8.8)') '[FAIL] trajectory row ', r, ' column ', c, ': ', ibits(w, 32, 32), &
          ibits(w, 0, 32), ' written for ', ibits(wt(c, r), 32, 32), ibits(wt(c, r), 0, 32)
        nbad = nbad + 1
      endif
    enddo
  enddo
  close(u)
  if (nbad > 0) error stop 'test_particle_bin: the binary rows are not the values pushed'
  write(*,'(A,I0,A)') '[PASS] the binary writer wrote the ', NR*NC + NT*NCT, ' words of the rows pushed, in parcel order'
end program test_particle_bin
