program test_cut_owner
    !
    ! Where a cut-overlap mesh's deposits, posts and births go, cell by cell: IGLOO_cut's deposit_cell and
    ! deposit_volume (the cell and the divisor integrate's deposits take) and the posts of IGLOO_Mod_Exchange, with
    ! the cells given directly; then the production locate (findParticle with the owner rule) of points spread over
    ! the cut, and the births a coupler posts, drained into parcels (drainBirths).
    !
    ! Fixture: test_cut_reader's (INPUT/cutd1-bc.txt and INPUT/cutd1-cut.txt, tools/make_cut_case.py d1): G = [0, 1]^3
    ! of 12^3 cells (block 1) cut by H = [0.28, 0.72]^3 of 6^3 cells (block 2); 64 retired cells, 152 cut cells of
    ! which 96 are merged with a face neighbour (96 groups) and 56 are not (the edge and corner cut cells); 1880
    ! cells hold data or belong to a group (1664 of G, 216 of H).
    !
    !   W1  deposit_cell is owner_of's cell for every non-retired cell of both blocks and the cell itself for a retired
    !       one; deposit_volume is group_volume for every non-retired cell (the cell's volume, a cut cell's open
    !       volume, both members' the group's) and the cell's volume for a retired one; on a mesh without the cut
    !       (cutMesh off) both are the cell's own
    !   W2  one deposit of m = 1e-3 made in each of the 1880 cells: the amounts summed over the holders and the
    !       per-volume deposits (m / deposit_volume of the holder) times the holder's group_volume, summed, both equal
    !       N m (summed in cell order) to 1.1e-13 (a deposit's round-off 1.1e-15 times 100); per group holder the
    !       per-volume round trip over what its cells deposited is 1 to 1.1e-13. RED with each member dividing by its
    !       own volume: the group holders off by V_grp/V_member, 1.36 and 1.36/0.36
    !   W3  add_absorption_rate, add_removal_rate and add_birth_rate refuse each of the 64 retired cells ('the cell is
    !       retired (cut-overlap): nothing is held there') and each group's other member ('the cell is merged into a
    !       group: post to its holder (owner_of)'), and accept each of the 1784 holders; what they accept lands in
    !       the holder's offered and asked
    !   W4  one add_birth_rate on each of the 152 holders of the cut cells and groups (56 unmerged cut cells, 96
    !       group holders): born at the position CELLS prints for the holder (bit for bit), 56 of them inside H's box
    !       (the edge and corner cut cells' open centroids; no merged cut cell's lies inside H)
    !   W6  50000 points of a Halton sequence (bases 2, 3, 5) in [0.15, 0.85]^3, each located by findParticle seeded
    !       with G's cell holding it (a parcel coming from G): none in a retired cell, every point inside H's box
    !       (the test's own count) in H's cell holding it, every other point in G's cell holding it, none counted
    !       in nCutRetired; one deposit of m = 1e-3 per point at deposit_cell of its cell: every deposit lands on a
    !       cell holding data (counted, exact), and per such cell the per-volume deposits times group_volume give
    !       back its deposits' mass to 1.1e-13 (summing the 50000 equal deposits in two orders differs by 5e-13 of
    !       the total, the test's own round-off, so the identity is held per cell and in counts). RED with
    !       the owner rule off: the points in G's retired cells ([4/12, 8/12]^3, the test's own count) stay there
    !       and none is in H
    !   W7  the 152 births of W4 drained into parcels of a born-only group (drainBirths): the 56 whose position
    !       lies inside H's box in H's cell holding it, the 96 others at the holder they were posted to, each
    !       reading its cell's gas (gas order 1), the mass flow of the parcels the posted mass to 1.1e-13. RED with
    !       the birth taken at the cell it was posted to (no locate): 0 in H, 152 in G
    !   W5  the own volume each cell is smoothed on (cutBlk%vsm), against the volumes the test reads from CELLS
    !       itself, bit for bit: a listed cut or untouched cell's is its printed volume, a retired cell's and an
    !       unlisted cell's (both blocks) is the cell's volume; per group the two members' own volumes sum to
    !       group_volume. RED with the own volume left at the cell's volume: 237 listed cells off (the 152 cut cells
    !       and the 85 partners whose printed volume is not the cell's bit for bit) and the 96 groups; with
    !       the two members' own volumes swapped after grouping: the 192 members off, the group sums unchanged. Under
    !       both every leg of test_mollify_blocks passes: its sums hold for any positive volumes
    !
    use, intrinsic :: iso_fortran_env, only: real64
    use IGLOO_IO,           only: read_cdp_bc_file
    use IGLOO_cut,          only: read_cut_file, deposit_cell, deposit_volume, cutMesh, cutBlk, nGroups, grpHold, &
                                  grpOther
    use IGLOO_data_block,   only: obj_flowblock
    use IGLOO_variables,    only: nb, nm, mesh2D, dsSwitch, absorbs, removes, ord2, nCutRetired
    use IGLOO_module,       only: obj_IGLOO, drainBirths
    use IGLOO_particles,    only: obj_particle
    use IGLOO_data_phases,  only: obj_group
    use IGLOO_Mod_Exchange, only: owner_of, cut_class, group_volume, add_absorption_rate, add_removal_rate, &
                                  add_birth_rate, clear_import_rates
    implicit none

    integer, parameter :: NG = 12, NH = 6
    real(real64), parameter :: TOL = 1.1e-13_real64, M = 1.0e-3_real64
    character(*), parameter :: RETIRED = 'the cell is retired (cut-overlap): nothing is held there'
    character(*), parameter :: MERGED  = 'the cell is merged into a group: post to its holder (owner_of)'
    type(obj_IGLOO) :: ig
    integer :: nfail

    nfail = 0
    call load()
    call targets()
    call roundTrip()
    call posts()
    call births()
    call ownVolumes()
    call locate()

    if (nfail == 0) then
        print '(a)', ''
        print '(a)', '[PASS] test_cut_owner: deposits, posts and births on the cells holding the data'
    else
        print '(a)', ''
        print '(a,i0,a)', '[FAIL] test_cut_owner: ', nfail, ' assertion(s) failed'
        error stop 1
    endif

contains

    !> The fixture through the production readers, one material that is born only (a line with no injection groups).
    subroutine load()
        type(obj_flowblock) :: gas(2)
        integer :: b
        nb = 2; nm = 1
        mesh2D = .false.
        dsSwitch = .false.
        allocate(ig%material(1))
        ig%material(1)%ngroups = 1
        ig%material(1)%matName = 'A'
        allocate(ig%geoblock(2))
        call cube(ig%geoblock(1), NG, [0.0_real64, 1.0_real64])
        call cube(ig%geoblock(2), NH, [0.28_real64, 0.72_real64])
        call read_cdp_bc_file('cutd1-', ig%material, ig%geoblock, gas)
        call read_cut_file('cutd1-', ig%geoblock)
        call check('the fixture is read as a cut-overlap mesh', cutMesh)
        ig%material(1)%bornOnly = .true.
        allocate(ig%source(2))
        do b = 1, 2
            ig%source(b)%Nx = ig%geoblock(b)%Nx; ig%source(b)%Ny = ig%geoblock(b)%Ny; ig%source(b)%Nz = ig%geoblock(b)%Nz
        enddo
        allocate(absorbs(1), removes(1))
        absorbs = .false.; removes = .false.
    end subroutine load

    !> W1.
    subroutine targets()
        integer :: b, i, j, k, o(4), c(3), nbad, nv, nret
        real(real64) :: v
        nbad = 0; nv = 0; nret = 0
        do b = 1, 2
            do k = 1, ig%geoblock(b)%Nz; do j = 1, ig%geoblock(b)%Ny; do i = 1, ig%geoblock(b)%Nx
                c = deposit_cell(b, i, j, k)
                v = deposit_volume(b, i, j, k, ig%geoblock(b)%cellVol(i, j, k))
                if (cut_class(ig, b, i, j, k) == 2) then
                    nret = nret + 1
                    if (any(c /= [i, j, k])) nbad = nbad + 1
                    if (v /= ig%geoblock(b)%cellVol(i, j, k)) nv = nv + 1
                else
                    o = owner_of(ig, b, i, j, k)
                    if (o(1) /= b .or. any(c /= o(2:4))) nbad = nbad + 1
                    if (v /= group_volume(ig, b, i, j, k)) nv = nv + 1
                endif
            enddo; enddo; enddo
        enddo
        call check_int('W1 cells whose deposit_cell is not owner_of''s (the cell itself when retired; of 1944)', nbad, 0)
        call check_int('W1 cells whose deposit_volume is not group_volume (the cell''s when retired; of 1944)', nv, 0)
        call check_int('W1 retired cells', nret, 64)
        cutMesh = .false.
        nbad = 0
        do k = 1, NG; do j = 1, NG; do i = 1, NG
            c = deposit_cell(1, i, j, k)
            if (any(c /= [i, j, k])) nbad = nbad + 1
            if (deposit_volume(1, i, j, k, ig%geoblock(1)%cellVol(i, j, k)) /= ig%geoblock(1)%cellVol(i, j, k)) &
                nbad = nbad + 1
        enddo; enddo; enddo
        cutMesh = .true.
        call check_int('W1 without the cut: cells whose deposit cell or volume is not their own (of 1728 x 2)', nbad, 0)
    end subroutine targets

    !> W2.
    subroutine roundTrip()
        real(real64), allocatable :: amt(:,:,:,:), rho(:,:,:,:), cnt(:,:,:,:)
        real(real64) :: handed, gotA, gotR, r, rmin, rmax
        integer :: b, i, j, k, c(3), g, h(4), n
        allocate(amt(NG, NG, NG, 2), rho(NG, NG, NG, 2), cnt(NG, NG, NG, 2), source=0.0_real64)
        handed = 0.0_real64
        n = 0
        do b = 1, 2
            do k = 1, ig%geoblock(b)%Nz; do j = 1, ig%geoblock(b)%Ny; do i = 1, ig%geoblock(b)%Nx
                if (cut_class(ig, b, i, j, k) == 2) cycle
                n = n + 1
                handed = handed + M
                c = deposit_cell(b, i, j, k)
                amt(c(1), c(2), c(3), b) = amt(c(1), c(2), c(3), b) + M
                cnt(c(1), c(2), c(3), b) = cnt(c(1), c(2), c(3), b) + 1.0_real64
                rho(c(1), c(2), c(3), b) = rho(c(1), c(2), c(3), b) + &
                    M/deposit_volume(b, c(1), c(2), c(3), ig%geoblock(b)%cellVol(c(1), c(2), c(3)))
            enddo; enddo; enddo
        enddo
        gotA = 0.0_real64; gotR = 0.0_real64
        do b = 1, 2
            do k = 1, ig%geoblock(b)%Nz; do j = 1, ig%geoblock(b)%Ny; do i = 1, ig%geoblock(b)%Nx
                if (cut_class(ig, b, i, j, k) == 2) cycle
                if (any(owner_of(ig, b, i, j, k) /= [b, i, j, k])) cycle
                gotA = gotA + amt(i, j, k, b)
                gotR = gotR + rho(i, j, k, b)*group_volume(ig, b, i, j, k)
            enddo; enddo; enddo
        enddo
        call check_int('W2 cells deposited in', n, 1880)
        call check_real('W2 the amounts summed over the holders, |gained - handed|/handed', abs(gotA - handed)/handed, TOL)
        call check_real('W2 the per-volume deposits times group_volume, |gained - handed|/handed', &
                        abs(gotR - handed)/handed, TOL)
        rmin = huge(1.0_real64); rmax = -huge(1.0_real64)
        do g = 1, nGroups
            h = grpHold(:, g)
            r = rho(h(2), h(3), h(4), h(1))*group_volume(ig, h(1), h(2), h(3), h(4))/(M*cnt(h(2), h(3), h(4), h(1)))
            rmin = min(rmin, r); rmax = max(rmax, r)
        enddo
        print '(a,es23.15,a,es23.15)', '  [info] W2 per group holder, per-volume round trip over its cells'' deposits:'// &
            ' min ', rmin, ', max ', rmax
        call check('W2 per group holder the round trip is 1 to 1.1e-13', abs(rmin - 1.0_real64) <= TOL .and. &
                   abs(rmax - 1.0_real64) <= TOL)
    end subroutine roundTrip

    !> W3.
    subroutine posts()
        character(len=:), allocatable :: why
        integer :: b, i, j, k, o(4), cnt(4, 3)
        real(real64) :: offered, asked
        cnt = 0
        offered = 0.0_real64; asked = 0.0_real64
        do b = 1, 2
            do k = 1, ig%geoblock(b)%Nz; do j = 1, ig%geoblock(b)%Ny; do i = 1, ig%geoblock(b)%Nx
                o = owner_of(ig, b, i, j, k)
                call add_absorption_rate(ig, 1, b, i, j, k, [M, 0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64], why)
                call tally(cnt(:, 1), why, o, [b, i, j, k])
                call add_removal_rate(ig, 1, b, i, j, k, M, why)
                call tally(cnt(:, 2), why, o, [b, i, j, k])
                call add_birth_rate(ig, 1, b, i, j, k, M, [0.0_real64, 0.0_real64, 0.0_real64], 300.0_real64, &
                                    1.0e-5_real64, why)
                call tally(cnt(:, 3), why, o, [b, i, j, k])
            enddo; enddo; enddo
        enddo
        do b = 1, 2
            offered = offered + sum(ig%source(b)%offered(1, 1, :, :, :))
            asked = asked + sum(ig%source(b)%asked(1, :, :, :))
        enddo
        call check_int('W3 absorption refused at a retired cell with its text', cnt(1, 1), 64)
        call check_int('W3 removal refused at a retired cell with its text', cnt(1, 2), 64)
        call check_int('W3 birth refused at a retired cell with its text', cnt(1, 3), 64)
        call check_int('W3 absorption refused at a group''s other member with its text', cnt(2, 1), 96)
        call check_int('W3 removal refused at a group''s other member with its text', cnt(2, 2), 96)
        call check_int('W3 birth refused at a group''s other member with its text', cnt(2, 3), 96)
        call check_int('W3 absorption accepted at a holder', cnt(3, 1), 1784)
        call check_int('W3 removal accepted at a holder', cnt(3, 2), 1784)
        call check_int('W3 birth accepted at a holder', cnt(3, 3), 1784)
        call check_int('W3 posts answered otherwise', sum(cnt(4, :)), 0)
        call check_int('W3 births posted', ig%material(1)%births%n, 1784)
        call check('W3 the offers and removals accepted are where they were posted (1784 m each)', &
                   abs(offered - 1784*M) <= TOL*1784*M .and. abs(asked - 1784*M) <= TOL*1784*M .and. &
                   count(ig%source(1)%offered(1, 1, :, :, :) /= 0.0_real64) + &
                   count(ig%source(2)%offered(1, 1, :, :, :) /= 0.0_real64) == 1784)
        call clear_import_rates(ig)
    end subroutine posts

    !> One post's answer w at cell c whose owner_of is o, counted in n: (1) refused as retired, (2) refused as a
    !  group's other member, (3) accepted at a holder, (4) anything else.
    subroutine tally(n, w, o, c)
        integer,          intent(inout) :: n(4)
        character(len=*), intent(in)    :: w
        integer,          intent(in)    :: o(4), c(4)
        if (o(1) == 0) then
            if (w == RETIRED) then
                n(1) = n(1) + 1
            else
                n(4) = n(4) + 1
            endif
        elseif (any(o /= c)) then
            if (w == MERGED) then
                n(2) = n(2) + 1
            else
                n(4) = n(4) + 1
            endif
        elseif (len(w) == 0) then
            n(3) = n(3) + 1
        else
            n(4) = n(4) + 1
            if (n(4) <= 3) print '(a)', '         refused at a holder: '//w
        endif
    end subroutine tally

    !> W4.
    subroutine births()
        character(len=:), allocatable :: why
        character(len=512) :: line
        real(real64), allocatable :: px(:,:,:,:)
        integer :: u, c, nc, a(6), i, j, k, n, nIn, nOff, nAt
        real(real64) :: r(4), x(3)
        allocate(px(3, NG, NG, NG), source=0.0_real64)
        open(newunit=u, file='INPUT/cutd1-cut.txt', status='old', action='read')
        do
            read(u, '(a)') line
            if (index(line, 'CELLS') == 1) exit
        enddo
        read(line(6:), *) nc
        do c = 1, nc
            read(u, *) a, r
            if (a(1) == 1) px(:, a(2), a(3), a(4)) = r(2:4)
        enddo
        close(u)
        n = 0; nIn = 0; nOff = 0; nAt = 0
        do k = 1, NG; do j = 1, NG; do i = 1, NG
            if (cut_class(ig, 1, i, j, k) == 2) cycle
            if (any(owner_of(ig, 1, i, j, k) /= [1, i, j, k])) cycle
            if (cut_class(ig, 1, i, j, k) /= 1 .and. cutBlk(1)%grp(i, j, k) == 0) cycle
            call add_birth_rate(ig, 1, 1, i, j, k, M, [0.0_real64, 0.0_real64, 0.0_real64], 300.0_real64, &
                                1.0e-5_real64, why)
            if (len(why) > 0) cycle
            n = n + 1
            associate (rec => ig%material(1)%births%item(ig%material(1)%births%n))
                x = rec%pos
                if (any(x /= px(:, i, j, k))) nOff = nOff + 1
                if (any(rec%ipos /= [1, i, j, k])) nAt = nAt + 1
            end associate
            if (all(x >= 0.28_real64 .and. x <= 0.72_real64)) nIn = nIn + 1
        enddo; enddo; enddo
        call check_int('W4 births posted on the holders of the cut cells and groups', n, 152)
        call check_int('W4 births not at the position CELLS prints for their holder', nOff, 0)
        call check_int('W4 births not recorded at their holder', nAt, 0)
        call check_int('W4 births inside H''s box', nIn, 56)
        call drained()
        call clear_import_rates(ig)
    end subroutine births

    !> W7: the births posted, drained into a born-only group at gas order 1.
    subroutine drained()
        type(obj_group) :: pg
        type(obj_flowblock) :: gas(2)
        real(real64) :: tab(1), posted, got
        integer :: e, nH, nG, nOff, nGas
        ord2 = .false.
        pg%rho = 2950.0_real64; pg%cp = 1250.0_real64
        pg%cpVariable = .false.; pg%rhoVariable = .false.; pg%sigVariable = .false.; pg%mupVariable = .false.
        pg%mID = 1; pg%gID = 1; pg%famID = 1
        allocate(pg%particle(0))
        pg%nparticles = 0
        tab = 0.0_real64
        call drainBirths(pg, ig%material(1)%births, 0, tab, tab, gas, ig%geoblock)
        nH = 0; nG = 0; nOff = 0; nGas = 0
        posted = 0.0_real64; got = 0.0_real64
        do e = 1, ig%material(1)%births%n
            associate (kid => pg%particle(e), rec => ig%material(1)%births%item(e))
                posted = posted + rec%mass
                got = got + kid%m*kid%npdot
                if (kid%i(1) == 2) then
                    nH = nH + 1
                    if (.not. holds(2, kid%i(2:4), kid%stateVar(1:3))) nOff = nOff + 1
                elseif (all(kid%i == rec%ipos)) then
                    nG = nG + 1
                else
                    nOff = nOff + 1
                endif
                if (any(kid%igas /= kid%i(2:4))) nGas = nGas + 1
            end associate
        enddo
        call check_int('W7 births drained', pg%nparticles, 152)
        call check_int('W7 of them, born in H''s cell holding their position', nH, 56)
        call check_int('W7 of them, born at the holder they were posted to', nG, 96)
        call check_int('W7 born elsewhere', nOff, 0)
        call check_int('W7 born reading another cell''s gas than their own', nGas, 0)
        call check_real('W7 the parcels'' mass flow against the mass posted, relative', abs(got - posted)/posted, TOL)
    end subroutine drained

    !> W6: the production locate of N points spread over the cut, and their deposits.
    subroutine locate()
        integer, parameter :: NP = 50000
        type(obj_particle) :: p
        real(real64), allocatable :: rho(:,:,:,:)
        integer,      allocatable :: cnt(:,:,:,:)
        real(real64) :: x(3), r, worst
        integer :: n, b, i, j, k, c(3), nRet, nH, nHbox, nRbox, nOffH, nOffG, nMiss, nHeld
        allocate(rho(NG, NG, NG, 2), source=0.0_real64)
        allocate(cnt(NG, NG, NG, 2), source=0)
        allocate(p%stateVar(7), p%oldstate(7))
        nRet = 0; nH = 0; nHbox = 0; nRbox = 0; nOffH = 0; nOffG = 0; nMiss = 0
        nCutRetired = 0
        do n = 1, NP
            x = 0.15_real64 + 0.7_real64*[halton(n, 2), halton(n, 3), halton(n, 5)]
            if (all(x > 0.28_real64 .and. x < 0.72_real64)) nHbox = nHbox + 1
            if (all(x > 4.0_real64/12 .and. x < 8.0_real64/12)) nRbox = nRbox + 1
            p%stateVar = 0.0_real64; p%oldstate = 0.0_real64
            p%stateVar(1:3) = x; p%oldstate(1:3) = x
            p%exitFace = 0
            p%i = [1, min(NG, 1 + int(x*NG))]
            if (.not. p%findParticle(ig%geoblock)) then
                nMiss = nMiss + 1
                cycle
            endif
            b = p%i(1)
            if (cut_class(ig, b, p%i(2), p%i(3), p%i(4)) == 2) nRet = nRet + 1
            if (b == 2) then
                nH = nH + 1
                if (.not. holds(2, p%i(2:4), x)) nOffH = nOffH + 1
            elseif (.not. holds(1, p%i(2:4), x) .or. all(x > 0.28_real64 .and. x < 0.72_real64)) then
                nOffG = nOffG + 1
            endif
            c = deposit_cell(b, p%i(2), p%i(3), p%i(4))
            cnt(c(1), c(2), c(3), b) = cnt(c(1), c(2), c(3), b) + 1
            rho(c(1), c(2), c(3), b) = rho(c(1), c(2), c(3), b) + &
                M/deposit_volume(b, c(1), c(2), c(3), ig%geoblock(b)%cellVol(c(1), c(2), c(3)))
        enddo
        nHeld = 0; worst = 0.0_real64
        do b = 1, 2
            do k = 1, ig%geoblock(b)%Nz; do j = 1, ig%geoblock(b)%Ny; do i = 1, ig%geoblock(b)%Nx
                if (cut_class(ig, b, i, j, k) == 2) cycle
                if (any(owner_of(ig, b, i, j, k) /= [b, i, j, k])) cycle
                nHeld = nHeld + cnt(i, j, k, b)
                if (cnt(i, j, k, b) == 0) cycle
                r = rho(i, j, k, b)*group_volume(ig, b, i, j, k)/(M*cnt(i, j, k, b))
                worst = max(worst, abs(r - 1.0_real64))
            enddo; enddo; enddo
        enddo
        print '(a,i0,a,i0,a,i0,a)', '  [info] W6 of ', NP, ' points: ', nHbox, ' inside H''s box, ', nRbox, &
            ' inside G''s retired cells'
        call check_int('W6 points no block holds', nMiss, 0)
        call check_int('W6 points located in a retired cell', nRet, 0)
        call check_int('W6 points located in H (the points inside H''s box)', nH, nHbox)
        call check_int('W6 points in H outside the H cell they were given', nOffH, 0)
        call check_int('W6 points in G outside the G cell they were given, or inside H''s box', nOffG, 0)
        call check_int('W6 points counted in nCutRetired', nCutRetired, 0)
        call check_int('W6 deposits on the cells holding data (of the points located)', nHeld, NP - nMiss)
        call check_real('W6 per cell holding data, the per-volume deposits times group_volume over its deposits'' '// &
                        'mass, worst |ratio - 1|', worst, TOL)
    end subroutine locate

    !> Cell c of block b's box holds x (the cubes of this fixture: G [0, 1]^3 of 12^3, H [0.28, 0.72]^3 of 6^3).
    logical function holds(b, c, x)
        integer,      intent(in) :: b, c(3)
        real(real64), intent(in) :: x(3)
        real(real64) :: lo, h
        if (b == 1) then
            lo = 0.0_real64; h = 1.0_real64/NG
        else
            lo = 0.28_real64; h = 0.44_real64/NH
        endif
        holds = all(x >= lo + (c - 1)*h - 1.0e-12_real64 .and. x <= lo + c*h + 1.0e-12_real64)
    end function holds

    !> Element n of the van der Corput sequence in base q.
    real(real64) function halton(n, q)
        integer, intent(in) :: n, q
        integer :: m
        real(real64) :: f
        halton = 0.0_real64
        f = 1.0_real64
        m = n
        do while (m > 0)
            f = f/q
            halton = halton + f*mod(m, q)
            m = m/q
        enddo
    end function halton

    !> W5: the own volumes against CELLS as this test reads it.
    subroutine ownVolumes()
        character(len=512) :: line
        logical,      allocatable :: listed(:,:,:,:)
        integer,      allocatable :: cl(:,:,:,:)
        real(real64), allocatable :: pv(:,:,:,:)
        integer :: u, c, nc, a(6), b, i, j, k, g, h(4), o(4), nList, nRet, nRest, bList, bRet, bRest, bGrp
        real(real64) :: r(4)
        allocate(listed(2, NG, NG, NG), source=.false.)
        allocate(cl(2, NG, NG, NG), source=0)
        allocate(pv(2, NG, NG, NG), source=0.0_real64)
        open(newunit=u, file='INPUT/cutd1-cut.txt', status='old', action='read')
        do
            read(u, '(a)') line
            if (index(line, 'CELLS') == 1) exit
        enddo
        read(line(6:), *) nc
        do c = 1, nc
            read(u, *) a, r
            listed(a(1), a(2), a(3), a(4)) = .true.
            cl(a(1), a(2), a(3), a(4)) = a(5)
            pv(a(1), a(2), a(3), a(4)) = r(1)
        enddo
        close(u)
        nList = 0; nRet = 0; nRest = 0; bList = 0; bRet = 0; bRest = 0
        do b = 1, 2
            do k = 1, ig%geoblock(b)%Nz; do j = 1, ig%geoblock(b)%Ny; do i = 1, ig%geoblock(b)%Nx
                if (listed(b, i, j, k) .and. cl(b, i, j, k) /= 2) then
                    nList = nList + 1
                    if (cutBlk(b)%vsm(i, j, k) /= pv(b, i, j, k)) bList = bList + 1
                elseif (listed(b, i, j, k)) then
                    nRet = nRet + 1
                    if (cutBlk(b)%vsm(i, j, k) /= ig%geoblock(b)%cellVol(i, j, k)) bRet = bRet + 1
                else
                    nRest = nRest + 1
                    if (cutBlk(b)%vsm(i, j, k) /= ig%geoblock(b)%cellVol(i, j, k)) bRest = bRest + 1
                endif
            enddo; enddo; enddo
        enddo
        bGrp = 0
        do g = 1, nGroups
            h = grpHold(:, g); o = grpOther(:, g)
            if (cutBlk(h(1))%vsm(h(2), h(3), h(4)) + cutBlk(o(1))%vsm(o(2), o(3), o(4)) /= &
                group_volume(ig, h(1), h(2), h(3), h(4))) bGrp = bGrp + 1
        enddo
        call check_int('W5 listed cut and untouched cells', nList, 248)
        call check_int('W5 of them, own volume not the printed one (bit for bit)', bList, 0)
        call check_int('W5 retired cells', nRet, 64)
        call check_int('W5 of them, own volume not the cell''s', bRet, 0)
        call check_int('W5 unlisted cells of both blocks', nRest, 1632)
        call check_int('W5 of them, own volume not the cell''s', bRest, 0)
        call check_int('W5 groups whose two own volumes do not sum to group_volume (bit for bit; of 96)', bGrp, 0)
    end subroutine ownVolumes

    !> A cube [x(1), x(2)]^3 of n^3 cells through the production geometry path (cell centres, face cells, volumes).
    subroutine cube(blk, n, x)
        use IGLOO_data_block, only: obj_block
        type(obj_block), intent(inout) :: blk
        integer,         intent(in)    :: n
        real(real64),    intent(in)    :: x(2)
        integer :: i, j, k
        blk%Nx = n; blk%Ny = n; blk%Nz = n
        allocate(blk%node(3, 0:n, 0:n, 0:n))
        do k = 0, n; do j = 0, n; do i = 0, n
            blk%node(:, i, j, k) = x(1) + (x(2) - x(1))*[real(i, real64), real(j, real64), real(k, real64)]/n
        enddo; enddo; enddo
        allocate(blk%center(3, 1:n, 1:n, 1:n))
        call blk%compute_geometry
        call blk%precomputeMetric
    end subroutine cube

    subroutine check(label, ok)
        character(*), intent(in) :: label
        logical,      intent(in) :: ok
        if (ok) then
            print '(a,a)', '  [ok]   ', label
        else
            print '(a,a)', '  [FAIL] ', label
            nfail = nfail + 1
        endif
    end subroutine check

    subroutine check_int(label, got, want)
        character(*), intent(in) :: label
        integer,      intent(in) :: got, want
        if (got == want) then
            print '(a,a,a,i0)', '  [ok]   ', label, ': ', got
        else
            print '(a,a,a,i0,a,i0)', '  [FAIL] ', label, ': ', got, ' want ', want
            nfail = nfail + 1
        endif
    end subroutine check_int

    subroutine check_real(label, got, bound)
        character(*), intent(in) :: label
        real(real64), intent(in) :: got, bound
        if (got <= bound) then
            print '(a,a,a,es10.3,a,es9.2)', '  [ok]   ', label, ': ', got, ' <= ', bound
        else
            print '(a,a,a,es10.3,a,es9.2)', '  [FAIL] ', label, ': ', got, ' > ', bound
            nfail = nfail + 1
        endif
    end subroutine check_real

end program test_cut_owner
