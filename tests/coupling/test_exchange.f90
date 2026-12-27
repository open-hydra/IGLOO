!> The exchange channels a coupler sees (src/lib/coupling/IGLOO_Mod_Exchange.f90), driven the way a coupler drives
!  them: setup_static, then reset_state + solve per sweep, the calls of the module in between. Run in a case
!  directory; the argument picks the channel:
!
!    track   burn-box's deck (Beckstead burning, gas at 10 m/s, 600 K). track_processed on A:
!            X1 the processed mass equals the net mass the parcels give the gas, cell by cell (nothing is carried);
!            X2 it leaves at the parcels' velocity, the gas's (the parcels coast at u_g); X3 at a temperature
!            between the gas's and the burning drops' ceiling; X4 a material index outside the run is refused; X5
!            gas_rate: the drops coast, so the only momentum they give the gas is the one of the mass they give it.
!    absorb  drag-stokes's deck (inert drops, ODE model 1). The same offer (mass, at the gas velocity and
!            temperature) in cells 21-40 of the box for three sweeps, then none:
!            A1 sweep 1 absorbs nothing (nothing was held before it); A2 sweep 2 absorbs the offer within 4 % (the
!            share is last sweep's held mass, which held none of the offer yet) and sweep 3 within 0.5 %, in all
!            and in each (j, k) row of the band against the row's own 20 cells (every row's parcel crosses the
!            band); A3 what was absorbed carries the offer's velocity and energy per kg, cell by cell; A4 the drops
!            leave with the injected flow plus what they absorbed; A5a after clear_import_rates the run is sweep 1's
!            again, bit for bit; A5b sweep 1 (offered, nothing held yet, so nothing absorbed) writes the trajectory
!            rows of sweep 4 (cleared): the same zones, as many rows, at the same positions (the geometry cell a
!            parcel follows for the offer changes no row); A6 the refusals (a cell outside the block, a mass that is
!            not positive).
!    remove  drag-stokes's deck (inert drops, ODE model 1). The same request (a mass taken off A) in cells 21-40
!            for three sweeps, then none:
!            R1 sweep 1 removes nothing (nothing was held before it); R2 sweep 2 removes the request within 4 %,
!            sweep 3 within 0.5 %, in all and in each (j, k) row of the band; R3 the drops left are unchanged:
!            every parcel leaves with sweep 1's velocity and temperature, bit for bit, and what left carries a
!            velocity between the injection's and the gas's; R4 the drops leave with the injected flow less the
!            mass removed; R5a after clear_import_rates the run is sweep 1's again, bit for bit; R5b sweep 1's
!            trajectory rows are sweep 4's, as A5b; R6 the refusals (a cell outside the block, a mass that is not
!            positive).
!    absorb and remove also run at gas-order 2 (exchange-absorb-ord2, exchange-remove-ord2: the parcels start on
!            faces of the dual cells; exchange-absorb-ord2-off: 0.3 of a cell off them), where the geometry cell a
!            parcel books in must follow it as at gas order 1. RED with that cell refreshed only in a boundary
!            dual cell (one thread): absorb-ord2 sweep 2 absorbs 4.12875E-04 of the 1.0E-03 kg/s offered, 10 of
!            25 rows within 4 % and 15 at -100 % (their parcels book the whole traverse in x-cell 1);
!            absorb-ord2-off 3.71587E-04, 9 of 25 rows; remove-ord2 removes 3.87637E-04 of 1.0E-03, 10 of 25.
!            Order 1: +3.13 % absorbed and -3.01 % removed in sweep 2, every row alike; -0.06 % in sweep 3.
!            With the cell followed at gas order 2: +3.22 % absorbed (either deck) and -3.09 % removed in sweep 2,
!            -0.06 % and -0.07 % in sweep 3, every row within its bound. A5b and R5b, RED while the stops at the
!            geometry faces of a followed parcel wrote rows: 3025 rows with the offer set against 2140 cleared
!            (absorb-ord2-off: 3025 against 2081); with those stops silent, the same rows, worst position gap 0 at
!            the printed 1e-6 m.
!    nan-offer  euler-at-rest's heating deck (one drop at rest, ODE model 1, the Eulerian field on). Sweep 1 finds the
!            drop's cell; from sweep 2 on, an offer there with a velocity that is not a number:
!            N1 sweeps 1 and 2 leave a finite field, sweep 2 absorbs nothing; N2 sweep 3 absorbs the offer at the
!            first segment's end, so the next segment starts from a state that is not finite and is reverted with no
!            residence: the field stays finite and holds the first segment alone (n_p V = npdot of its 0.02 s, no
!            velocity, T between the drop's start and the gas's). RED with a deposit that reads the end after the
!            exchange, or that weighs a segment holding no mass: a field that is not a number.
!    births  zero-group-line's deck (A injected, B a 0-group line). Two births of B:
!            B1 an injected material is refused, and a birth without a diameter; B2 the two births are integrated
!            as two parcels of B, IDs 1 and 2; B3 each reaches the outlet with its mass flow (inert drops); B4 a
!            second sweep integrates them again; B5 after clear_import_rates B has no parcel.
!    birth-ids <base>  births' deck (exchange-birth-ids/input.ini): B's birthBase set to base (as many residues of
!            burning parents before the births), then the two births, IDs base + 1 and base + 2; one sweep and its
!            files (writeout). I1 both births accepted; the files are the case's check.py's.
!
!  Exit 0 when every gate holds, 1 otherwise.
program test_exchange
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  use, intrinsic :: ieee_arithmetic,  only: ieee_value, ieee_quiet_nan, ieee_is_finite
  use IGLOO_module,       only: obj_IGLOO
  use IGLOO_Mod_MPI,      only: mpi_init_env, mpi_finalize_env
  use IGLOO_Mod_Exchange, only: exchange_t, material_id, exchange_rate, gas_rate, track_processed, &
                                absorption_packet, add_absorption_rate, add_removal_rate, add_birth_rate, &
                                clear_import_rates
  implicit none
  type(obj_IGLOO) :: igloo
  character(len=16) :: mode
  integer :: nFail = 0

  call mpi_init_env()
  call get_command_argument(1, mode)
  select case (trim(mode))
  case ('track');  call run_track()
  case ('absorb'); call run_absorb()
  case ('remove'); call run_remove()
  case ('births'); call run_births()
  case ('nan-offer'); call run_nan_offer()
  case ('birth-ids'); call run_birth_ids()
  case default
    write(*,'(a)') ' usage: test_exchange track|absorb|remove|births|nan-offer|birth-ids <base>'
    nFail = 1
  end select
  call mpi_finalize_env()
  if (nFail > 0) then
    write(*,'(/a,i0,a)') ' [FAIL] ', nFail, ' gate(s)'
    error stop 1
  endif
  write(*,'(/a)') ' [PASS] every gate holds'

contains

  subroutine gate(name, ok, detail)
    character(len=*), intent(in) :: name, detail
    logical,          intent(in) :: ok
    if (ok) then
      write(*,'(a)') ' [PASS] '//name//': '//detail
    else
      write(*,'(a)') ' [FAIL] '//name//': '//detail
      nFail = nFail + 1
    endif
  end subroutine gate


  subroutine run_track()
    character(len=:), allocatable :: why
    character(len=160) :: line
    type(exchange_t) :: x
    real(R8) :: errW, errU, sumW, sumNet, Tlo, Thi, q(4), fMax, eSum
    integer :: m, i, j, k, nCell

    call igloo%setup_static()
    m = material_id(igloo, 'A')
    call track_processed(igloo, m, why)
    call gate('X0', len(why) == 0, 'track_processed accepts A ('//why//')')
    call igloo%reset_state()
    call igloo%solve()
    errW = 0._R8; errU = 0._R8; sumW = 0._R8; sumNet = 0._R8; Tlo = huge(1._R8); Thi = -huge(1._R8); nCell = 0
    do k = 1, igloo%geoblock(1)%Nz; do j = 1, igloo%geoblock(1)%Ny; do i = 1, igloo%geoblock(1)%Nx
      x = exchange_rate(igloo, m, 1, i, j, k)
      sumW = sumW + x%processed; sumNet = sumNet + x%mass
      errW = max(errW, abs(x%processed - x%mass))
      if (x%tracked) then
        nCell = nCell + 1
        errU = max(errU, norm2(x%u - [10._R8, 0._R8, 0._R8]))
        Tlo = min(Tlo, x%T); Thi = max(Thi, x%T)
      endif
    enddo; enddo; enddo
    write(line,'(a,es10.3,a,es10.3,a)') 'worst |W - net| ', errW, ' kg/s of a total ', sumNet, ' kg/s'
    call gate('X1', sumNet > 0._R8 .and. errW <= 1.e-12_R8*sumNet, trim(line))
    write(line,'(a,i0,a,es10.3,a)') 'in ', nCell, ' cells, worst |u - u_g| ', errU, ' m/s'
    call gate('X2', nCell > 1000 .and. errU <= 1.e-9_R8, trim(line))
    write(line,'(a,f8.2,a,f8.2,a)') 'T in [', Tlo, ', ', Thi, '] K'
    call gate('X3', Tlo >= 600._R8 - 1.e-6_R8 .and. Thi < 3000._R8, trim(line))
    call track_processed(igloo, 99, why)
    call gate('X4', len(why) > 0, 'material 99 refused: '//why)
    fMax = 0._R8; eSum = 0._R8
    do k = 1, igloo%geoblock(1)%Nz; do j = 1, igloo%geoblock(1)%Ny; do i = 1, igloo%geoblock(1)%Nx
      q = gas_rate(igloo, 1, i, j, k)
      x = exchange_rate(igloo, m, 1, i, j, k)
      fMax = max(fMax, norm2(q(1:3) - x%mass*[10._R8, 0._R8, 0._R8])); eSum = max(eSum, norm2(q(1:3)))
    enddo; enddo; enddo
    write(line,'(a,es10.3,a,es10.3,a)') 'worst |F - W u_g| ', fMax, ' N of a largest |F| ', eSum, ' N'
    call gate('X5', eSum > 0._R8 .and. fMax <= 1.e-12_R8*eSum, trim(line))
  end subroutine run_track


  subroutine run_absorb()
    real(R8), parameter :: MC = 2.e-6_R8, UG(3) = [10._R8, 0._R8, 0._R8], TG = 600._R8
    character(len=:), allocatable :: why
    character(len=200) :: line
    type(exchange_t) :: x
    real(R8) :: p(5), offered, absorbed(3), flow(4), errU, errE, worst
    integer :: sweep, i, j, k, nOk, nRow
    logical :: ok
    character(len=16) :: tags(4)

    call igloo%setup_static()
    p = absorption_packet(igloo, 1, MC, UG, TG)
    call offer_band(ok)
    call gate('A0', ok, 'the offer accepted in cells 21-40')
    do sweep = 1, 4
      if (sweep == 4) call clear_import_rates(igloo)
      call igloo%reset_state()
      call igloo%solve()
      tags(sweep) = igloo%sweepTag()
      flow(sweep) = sum(igloo%material(1)%group(1)%particle(1:igloo%material(1)%group(1)%nparticles)%mdot)
      if (sweep > 3) cycle
      errU = 0._R8; errE = 0._R8
      do k = 1, igloo%geoblock(1)%Nz; do j = 1, igloo%geoblock(1)%Ny; do i = 21, 40
        x = exchange_rate(igloo, 1, 1, i, j, k)
        if (x%absorbed(1) > 0._R8) then
          errU = max(errU, norm2(x%absorbed(2:4)/x%absorbed(1) - p(2:4)/p(1))/norm2(UG))
          errE = max(errE, abs(x%absorbed(5)/x%absorbed(1) - p(5)/p(1))/(p(5)/p(1)))
        endif
      enddo; enddo; enddo
      call band_rows('absorbed', MC, merge(0.04_R8, 0.005_R8, sweep < 3), absorbed(sweep), offered, nOk, nRow, worst)
      if (sweep == 1) then
        write(line,'(a,es10.3,a)') 'sweep 1 absorbed ', absorbed(1), ' kg/s'
        call gate('A1', absorbed(1) == 0._R8, trim(line))
      elseif (sweep == 2) then
        write(line,'(a,es12.5,a,es12.5,a,i0,a,i0,a,sp,f7.2,a)') 'sweep 2 absorbed ', absorbed(2), ' kg/s of ', &
          offered, ' kg/s offered in cells 21-40; ', nOk, ' of ', nRow, ' rows within 4 % of theirs (worst ', &
          100._R8*worst, ' %)'
        call gate('A2a', abs(absorbed(2)/offered - 1._R8) <= 0.04_R8 .and. nOk == nRow, trim(line))
        write(line,'(a,es10.3,a,es10.3)') 'per kg: worst velocity ', errU, ', worst energy ', errE
        call gate('A3', errU <= 1.e-10_R8 .and. errE <= 1.e-9_R8, trim(line))
        write(line,'(a,es12.5,a,es12.5,a)') 'exit flow gain ', flow(2) - flow(1), ' kg/s, absorbed ', absorbed(2), ' kg/s'
        call gate('A4', abs(flow(2) - flow(1) - absorbed(2)) <= 1.e-9_R8*absorbed(2), trim(line))
      else
        write(line,'(a,es12.5,a,es12.5,a,i0,a,i0,a,sp,f7.2,a)') 'sweep 3 absorbed ', absorbed(3), ' kg/s of ', &
          offered, ' kg/s offered in cells 21-40; ', nOk, ' of ', nRow, ' rows within 0.5 % of theirs (worst ', &
          100._R8*worst, ' %)'
        call gate('A2b', abs(absorbed(3)/offered - 1._R8) <= 0.005_R8 .and. nOk == nRow, trim(line))
      endif
    enddo
    write(line,'(a,es23.15,a,es23.15)') 'exit flow ', flow(4), ' vs sweep 1 ', flow(1)
    call gate('A5a', flow(4) == flow(1), trim(line))
    call rows_gate('A5b', tags(1), tags(4))
    call add_absorption_rate(igloo, 1, 1, 61, 1, 1, p, why)
    call gate('A6a', len(why) > 0, 'cell 61 of a 60-cell block refused: '//why)
    call add_absorption_rate(igloo, 1, 1, 30, 1, 1, [0._R8, 0._R8, 0._R8, 0._R8, 0._R8], why)
    call gate('A6b', len(why) > 0, 'a zero mass refused: '//why)

  end subroutine run_absorb


  !> Material 1's trajectory rows of two sweeps (file tags t1, t2): the same zones, each with as many rows, every
  !  row's position within TOLROW of its twin's (the positions are printed to 1e-6 m).
  subroutine rows_gate(name, t1, t2)
    character(len=*), intent(in) :: name, t1, t2
    real(R8), parameter :: TOLROW = 1.e-6_R8
    character(len=200) :: line
    real(R8), allocatable :: a(:,:), b(:,:)
    integer,  allocatable :: za(:), zb(:)
    real(R8) :: worst
    logical  :: same
    call read_rows(t1, a, za)
    call read_rows(t2, b, zb)
    same = size(za) == size(zb) .and. size(a, 2) == size(b, 2)
    if (same) same = all(za == zb)
    worst = -1._R8
    if (same .and. size(a, 2) > 0) worst = maxval(abs(a - b))
    write(line,'(a,i0,a,i0,a,i0,a,i0,a,es9.2,a)') 'trajectory rows offered, nothing held: ', size(a, 2), ' in ', &
      size(za), ' zones; cleared: ', size(b, 2), ' in ', size(zb), ' zones; worst position gap ', worst, ' m'
    call gate(name, same .and. size(a, 2) > 0 .and. worst >= 0._R8 .and. worst <= TOLROW, trim(line))
  end subroutine rows_gate


  !> X, Y, Z of every row of material 1's trajectory file of the sweep tagged tag, and the rows of each zone.
  subroutine read_rows(tag, xyz, nz)
    character(len=*),      intent(in)  :: tag
    real(R8), allocatable, intent(out) :: xyz(:,:)
    integer,  allocatable, intent(out) :: nz(:)
    character(len=512) :: ln
    real(R8) :: v(3)
    real(R8), allocatable :: tmp(:,:)
    integer,  allocatable :: tz(:)
    integer :: u, ios, n, z
    allocate(xyz(3, 1024), nz(64)); n = 0; z = 0; nz = 0
    open(newunit=u, file='OUTPUT/trajectories-'//trim(igloo%material(1)%matName)//trim(tag)//'.dat', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) then
      deallocate(xyz, nz); allocate(xyz(3, 0), nz(0)); return
    endif
    do
      read(u, '(a)', iostat=ios) ln
      if (ios /= 0) exit
      ln = adjustl(ln)
      if (ln(1:4) == 'ZONE' .or. ln(1:4) == 'Zone') then
        z = z + 1
        if (z > size(nz)) then
          allocate(tz(2*size(nz))); tz = 0; tz(1:size(nz)) = nz; call move_alloc(tz, nz)
        endif
      elseif (z > 0 .and. len_trim(ln) > 0) then
        read(ln, *, iostat=ios) v
        if (ios /= 0) cycle
        n = n + 1
        if (n > size(xyz, 2)) then
          allocate(tmp(3, 2*size(xyz, 2))); tmp(:, 1:size(xyz, 2)) = xyz; call move_alloc(tmp, xyz)
        endif
        xyz(:, n) = v; nz(z) = nz(z) + 1
      endif
    enddo
    close(u)
    xyz = xyz(:, 1:n); nz = nz(1:z)
  end subroutine read_rows


  !> The band, cells 21-40 of block 1, where a mass MC per cell is offered or asked for: what was absorbed or
  !  removed there in all (total) of the whole offer or request (asked: every (j, k) row of the box, as every row's
  !  parcel crosses the band), and row by row against the row's own 20 MC: the rows within bound, and the
  !  deviation of the worst (signed, a fraction of 20 MC).
  subroutine band_rows(what, MC, bound, total, asked, nOk, nRow, worst)
    character(len=*), intent(in)  :: what
    real(R8),         intent(in)  :: MC, bound
    real(R8),         intent(out) :: total, asked, worst
    integer,          intent(out) :: nOk, nRow
    type(exchange_t) :: x
    real(R8) :: row, dev
    integer :: i, j, k
    total = 0._R8; asked = 0._R8; worst = 0._R8; nOk = 0; nRow = 0
    do k = 1, igloo%geoblock(1)%Nz; do j = 1, igloo%geoblock(1)%Ny
      row = 0._R8
      do i = 21, 40
        x = exchange_rate(igloo, 1, 1, i, j, k)
        if (what == 'absorbed') then; row = row + x%absorbed(1); else; row = row + x%removed(1); endif
      enddo
      total = total + row; asked = asked + 20*MC; nRow = nRow + 1
      dev = row/(20*MC) - 1._R8
      if (abs(dev) <= bound) nOk = nOk + 1
      if (abs(dev) > abs(worst)) worst = dev
    enddo; enddo
  end subroutine band_rows


  !> The offer p in cells 21-40 of block 1 (every j, k).
  subroutine offer_band(ok)
    logical, intent(out) :: ok
    character(len=:), allocatable :: why
    real(R8) :: p(5)
    integer :: i, j, k
    p = absorption_packet(igloo, 1, 2.e-6_R8, [10._R8, 0._R8, 0._R8], 600._R8)
    ok = .true.
    do k = 1, igloo%geoblock(1)%Nz; do j = 1, igloo%geoblock(1)%Ny; do i = 21, 40
      call add_absorption_rate(igloo, 1, 1, i, j, k, p, why)
      ok = ok .and. len(why) == 0
    enddo; enddo; enddo
  end subroutine offer_band


  subroutine run_remove()
    real(R8), parameter :: MC = 2.e-6_R8
    character(len=:), allocatable :: why
    character(len=200) :: line
    type(exchange_t) :: x
    real(R8) :: asked, removed(3), flow(4), uKg, uLo, uHi, worst
    real(R8), allocatable :: exit1(:,:)
    integer :: sweep, i, j, k, n, nOk, nRow
    logical :: ok, same
    character(len=16) :: tags(4)

    call igloo%setup_static()
    ok = .true.
    do k = 1, igloo%geoblock(1)%Nz; do j = 1, igloo%geoblock(1)%Ny; do i = 21, 40
      call add_removal_rate(igloo, 1, 1, i, j, k, MC, why)
      ok = ok .and. len(why) == 0
    enddo; enddo; enddo
    call gate('R0', ok, 'the request accepted in cells 21-40')
    do sweep = 1, 4
      if (sweep == 4) call clear_import_rates(igloo)
      call igloo%reset_state()
      call igloo%solve()
      tags(sweep) = igloo%sweepTag()
      associate (pg => igloo%material(1)%group(1))
      n = pg%nparticles
      flow(sweep) = sum(pg%particle(1:n)%mdot)
      if (sweep == 1) then
        allocate(exit1(4, n))
        do i = 1, n
          exit1(:, i) = [pg%particle(i)%stateVar(4:6), pg%particle(i)%tp]
        enddo
      elseif (sweep == 2) then
        same = .true.
        do i = 1, n
          same = same .and. all([pg%particle(i)%stateVar(4:6), pg%particle(i)%tp] == exit1(:, i))
        enddo
      endif
      end associate
      if (sweep > 3) cycle
      uLo = huge(1._R8); uHi = -huge(1._R8)
      do k = 1, igloo%geoblock(1)%Nz; do j = 1, igloo%geoblock(1)%Ny; do i = 21, 40
        x = exchange_rate(igloo, 1, 1, i, j, k)
        if (x%removed(1) > 0._R8) then
          uKg = x%removed(2)/x%removed(1)
          uLo = min(uLo, uKg); uHi = max(uHi, uKg)
        endif
      enddo; enddo; enddo
      call band_rows('removed', MC, merge(0.04_R8, 0.005_R8, sweep < 3), removed(sweep), asked, nOk, nRow, worst)
      if (sweep == 1) then
        write(line,'(a,es10.3,a)') 'sweep 1 removed ', removed(1), ' kg/s'
        call gate('R1', removed(1) == 0._R8, trim(line))
      elseif (sweep == 2) then
        write(line,'(a,es12.5,a,es12.5,a,i0,a,i0,a,sp,f7.2,a)') 'sweep 2 removed ', removed(2), ' kg/s of ', &
          asked, ' kg/s asked in cells 21-40; ', nOk, ' of ', nRow, ' rows within 4 % of theirs (worst ', &
          100._R8*worst, ' %)'
        call gate('R2a', abs(removed(2)/asked - 1._R8) <= 0.04_R8 .and. nOk == nRow, trim(line))
        write(line,'(a,l1,a,f8.4,a,f8.4,a)') 'exit states as sweep 1: ', same, ', what left at u in [', uLo, ', ', &
          uHi, '] m/s'
        call gate('R3', same .and. uLo >= 1._R8 - 1.e-9_R8 .and. uHi <= 10._R8 + 1.e-9_R8, trim(line))
        write(line,'(a,es12.5,a,es12.5,a)') 'exit flow loss ', flow(1) - flow(2), ' kg/s, removed ', removed(2), ' kg/s'
        call gate('R4', abs(flow(1) - flow(2) - removed(2)) <= 1.e-9_R8*removed(2), trim(line))
      else
        write(line,'(a,es12.5,a,es12.5,a,i0,a,i0,a,sp,f7.2,a)') 'sweep 3 removed ', removed(3), ' kg/s of ', &
          asked, ' kg/s asked in cells 21-40; ', nOk, ' of ', nRow, ' rows within 0.5 % of theirs (worst ', &
          100._R8*worst, ' %)'
        call gate('R2b', abs(removed(3)/asked - 1._R8) <= 0.005_R8 .and. nOk == nRow, trim(line))
      endif
    enddo
    write(line,'(a,es23.15,a,es23.15)') 'exit flow ', flow(4), ' vs sweep 1 ', flow(1)
    call gate('R5a', flow(4) == flow(1), trim(line))
    call rows_gate('R5b', tags(1), tags(4))
    call add_removal_rate(igloo, 1, 1, 61, 1, 1, MC, why)
    call gate('R6a', len(why) > 0, 'cell 61 of a 60-cell block refused: '//why)
    call add_removal_rate(igloo, 1, 1, 30, 1, 1, 0._R8, why)
    call gate('R6b', len(why) > 0, 'a zero mass refused: '//why)

  end subroutine run_remove


  subroutine run_births()
    real(R8), parameter :: MBIRTH(2) = [1.e-5_R8, 3.e-5_R8], DB = 20.e-6_R8
    integer,  parameter :: CELL(3,2) = reshape([10, 3, 3, 30, 2, 4], [3, 2])
    character(len=:), allocatable :: why
    character(len=160) :: line
    real(R8) :: errM, errX
    integer :: iA, iB, e, sweep, n
    logical :: ok

    call igloo%setup_static()
    iA = material_id(igloo, 'A'); iB = material_id(igloo, 'B')
    call add_birth_rate(igloo, iA, 1, 10, 3, 3, MBIRTH(1), [10._R8, 0._R8, 0._R8], 600._R8, DB, why)
    ok = len(why) > 0
    write(line,'(a)') 'A refused: '//why
    call add_birth_rate(igloo, iB, 1, 10, 3, 3, MBIRTH(1), [10._R8, 0._R8, 0._R8], 600._R8, 0._R8, why)
    ok = ok .and. len(why) > 0
    call gate('B1', ok, trim(line)//'; d = 0 refused: '//why)
    ok = .true.
    do e = 1, 2
      call add_birth_rate(igloo, iB, 1, CELL(1,e), CELL(2,e), CELL(3,e), MBIRTH(e), [5._R8, 0._R8, 0._R8], 600._R8, DB, why)
      ok = ok .and. len(why) == 0
    enddo
    call gate('B2a', ok, 'two births of B accepted')
    do sweep = 1, 3
      if (sweep == 3) call clear_import_rates(igloo)
      call igloo%reset_state()
      call igloo%solve()
      associate (gr => igloo%material(iB)%group(1))
      n = gr%nparticles
      if (sweep == 3) then
        write(line,'(a,i0)') 'parcels of B after the clear: ', n
        call gate('B5', n == 0, trim(line))
        cycle
      endif
      errM = 0._R8; errX = 0._R8
      do e = 1, min(n, 2)
        errM = max(errM, abs(gr%particle(e)%mdot - MBIRTH(e))/MBIRTH(e))
        errX = max(errX, abs(gr%particle(e)%stateVar(1) - 0.15_R8))
      enddo
      if (sweep == 1) then
        write(line,'(a,i0,a,i0,a,i0)') 'parcels of B ', n, ', IDs ', gr%particle(1)%ID, ' and ', gr%particle(min(n,2))%ID
        call gate('B2b', n == 2 .and. gr%particle(1)%ID == 1 .and. gr%particle(min(n,2))%ID == 2, trim(line))
        write(line,'(a,es10.3,a,es10.3,a)') 'worst mass-flow error ', errM, ', worst distance to the outlet ', errX, ' m'
        call gate('B3', errM <= 1.e-12_R8 .and. errX <= 1.e-9_R8, trim(line))
      else
        write(line,'(a,i0,a,es10.3)') 'second sweep: parcels of B ', n, ', worst mass-flow error ', errM
        call gate('B4', n == 2 .and. errM <= 1.e-12_R8 .and. errX <= 1.e-9_R8, trim(line))
      endif
      end associate
    enddo
  end subroutine run_births


  subroutine run_birth_ids()
    real(R8), parameter :: MBIRTH(2) = [1.e-5_R8, 3.e-5_R8], DB = 20.e-6_R8
    integer,  parameter :: CELL(3,2) = reshape([10, 3, 3, 30, 2, 4], [3, 2])
    character(len=:), allocatable :: why
    character(len=32) :: arg
    integer :: iB, e, base, ios
    logical :: ok

    call get_command_argument(2, arg)
    read(arg, *, iostat=ios) base
    if (ios /= 0) then
      call gate('I0', .false., 'birth-ids takes the ID base, not "'//trim(arg)//'"')
      return
    endif
    call igloo%setup_static()
    iB = material_id(igloo, 'B')
    igloo%material(iB)%birthBase = base
    ok = .true.
    do e = 1, 2
      call add_birth_rate(igloo, iB, 1, CELL(1,e), CELL(2,e), CELL(3,e), MBIRTH(e), [5._R8, 0._R8, 0._R8], 600._R8, DB, why)
      ok = ok .and. len(why) == 0
    enddo
    write(arg, '(i0)') base
    call gate('I1', ok, 'two births of B above the ID base '//trim(arg))
    call igloo%reset_state()
    call igloo%solve()
    call igloo%writeout()
  end subroutine run_birth_ids


  subroutine run_nan_offer()
    real(R8), parameter :: T0 = 300._R8, TG = 600._R8, TSEG = 0.02_R8
    character(len=:), allocatable :: why
    character(len=200) :: line
    type(exchange_t) :: x
    real(R8) :: p(5), npv, vol, tp
    integer :: sweep, c(3), fam
    logical :: fin(3), ok

    call igloo%setup_static()
    fam = igloo%material(1)%group(1)%famID
    do sweep = 1, 3
      call igloo%reset_state()
      call igloo%solve()
      associate (e => igloo%euler(1, fam), q => igloo%material(1)%group(1)%particle(1))
      fin(sweep) = all(ieee_is_finite(e%density)) .and. all(ieee_is_finite(e%np)) .and. &
                   all(ieee_is_finite(e%velocity)) .and. all(ieee_is_finite(e%temperature))
      if (sweep == 1) then
        c = q%i(2:4)
        p = absorption_packet(igloo, 1, 1.e-6_R8, [ieee_value(1._R8, ieee_quiet_nan), 0._R8, 0._R8], TG)
        call add_absorption_rate(igloo, 1, 1, c(1), c(2), c(3), p, why)
        call gate('N0', len(why) == 0, 'the offer accepted in the drop''s cell ('//why//')')
      endif
      x = exchange_rate(igloo, 1, 1, c(1), c(2), c(3))
      if (sweep == 2) then
        write(line,'(a,l1,a,l1,a,es10.3,a)') 'sweeps 1 and 2 finite: ', fin(1), ', ', fin(2), '; sweep 2 absorbed ', &
          x%absorbed(1), ' kg/s'
        call gate('N1', fin(1) .and. fin(2) .and. x%absorbed(1) == 0._R8, trim(line))
      elseif (sweep == 3) then
        vol = igloo%geoblock(1)%cellVol(c(1), c(2), c(3))
        npv = e%np(c(1), c(2), c(3))*vol
        tp  = e%temperature(c(1), c(2), c(3))
        ok  = fin(3) .and. x%absorbed(1) > 0._R8 .and. .not. ieee_is_finite(x%absorbed(2))
        if (ok) ok = abs(npv/(q%npdot*TSEG) - 1._R8) <= 1.e-12_R8 .and. tp > T0 .and. tp < TG .and. &
                     all(e%velocity(:, c(1), c(2), c(3)) == 0._R8)
        write(line,'(a,l1,a,es10.3,a,es12.5,a,es12.5,a,f12.6,a)') 'sweep 3 finite: ', fin(3), '; absorbed ', &
          x%absorbed(1), ' kg/s; n_p V ', npv, ' (npdot 0.02 s ', q%npdot*TSEG, '), T_p ', tp, ' K'
        call gate('N2', ok, trim(line))
      endif
      end associate
    enddo
  end subroutine run_nan_offer

end program test_exchange
