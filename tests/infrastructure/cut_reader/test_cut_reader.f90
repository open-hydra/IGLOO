program test_cut_reader
    !
    ! The reader of a cut-overlap mesh (bc.txt codes 105 and 106 and the cut file) and the coupler's queries on it.
    !
    ! Fixture INPUT/cutd1-bc.txt and INPUT/cutd1-cut.txt (tools/make_cut_case.py d1), read through read_cdp_bc_file and
    ! read_cut_file: G = [0, 1]^3 of 12^3 cells (block 1, every face 400) cut by H = [0.28, 0.72]^3 of 6^3 cells (block
    ! 2, every face on the cut, 105). Along each direction G's cells 4..9 meet H: 5..8 lie inside it, 4 and 9 are open
    ! by 0.36 of their length. Retired: the 4^3 = 64 cells inside along all three; cut: the 6^3 - 4^3 = 152 other cells
    ! of 4..9 -- 96 open by 0.36 across one face, each merged with its face neighbour away from H (the group held by its
    ! lower (k, j, i) member: the neighbour for a cell 4, the cut cell for a cell 9), 48 open by 1 - 0.64^2 = 0.5904
    ! along an edge and 8 by 1 - 0.64^3 = 0.737856 at a corner, not merged; untouched: the 1728 - 216 = 1512 others.
    !
    !   R1  classes: block 1 1512 / 152 / 64 cells of class 0 / 1 / 2, block 2 its 216 cells of class 0; cut_class
    !       summed over both blocks 280
    !   R2  owner_of: for both members of each of the 96 groups the holder above, [0, 0, 0, 0] for the 64 retired
    !       cells, the cell itself for every other cell of both blocks (1944 cells); the cells whose owner_of is another
    !       cell counted (96). RED with the groups' holder replaced by the partner after the reader's checks: 96
    !       cells off (both members of the 48 groups their cut cell holds); with the holder rule itself taken as the
    !       partner the reader refuses the fixture at its 105 donors, which BCB writes as the holders
    !   R3  group_volume: of a member the sum of the two volumes CELLS prints for its group (the file read here, apart
    !       from the reader), of an unmerged cut cell its printed open volume, of a retired cell 0, of every other cell
    !       its volume; and the printed open fractions are the closed forms 0.36, 0.5904, 0.737856 to 1e-12
    !   R4  outside the run (block 3; cell 13 of block 1): owner_of [0, 0, 0, 0], cut_class -1, group_volume 0
    !   R5  a mesh without the cut (one block of 2^3 cells, every face 400, no cut file): cutMesh false, owner_of the
    !       cell itself, cut_class 0, group_volume the cell's volume
    !
    use, intrinsic :: iso_fortran_env, only: real64
    use IGLOO_IO,           only: read_cdp_bc_file
    use IGLOO_cut,          only: read_cut_file, cutMesh
    use IGLOO_data_block,   only: obj_flowblock
    use IGLOO_data_phases,  only: obj_material
    use IGLOO_variables,    only: nb, nm, mesh2D, dsSwitch
    use IGLOO_module,       only: obj_IGLOO
    use IGLOO_Mod_Exchange, only: owner_of, cut_class, group_volume
    implicit none

    integer, parameter :: NG = 12, NH = 6
    integer :: nfail

    nfail = 0
    call d1_mesh
    call plain_mesh

    if (nfail == 0) then
        print '(a)', ''
        print '(a)', '[PASS] test_cut_reader: classes, holders and volumes of the cut, and a mesh without it'
    else
        print '(a)', ''
        print '(a,i0,a)', '[FAIL] test_cut_reader: ', nfail, ' assertion(s) failed'
        error stop 1
    endif

contains

    !> R1-R4 on the fixture.
    subroutine d1_mesh
        type(obj_IGLOO)                 :: ig
        type(obj_flowblock)             :: gas(2)
        type(obj_material), allocatable :: mat(:)
        integer  :: i, j, k, c, n(0:2), nbad, nown, sumc, want(4), got(4)
        integer, allocatable :: hold(:,:,:,:), cls(:,:,:)
        real(real64), allocatable :: vexp(:,:,:)
        real(real64) :: v
        nb = 2; nm = 1
        mesh2D = .false.
        dsSwitch = .false.
        allocate(mat(1))
        mat(1)%ngroups = 1
        allocate(ig%geoblock(2))
        call build(ig%geoblock(1), NG, [0.0_real64, 1.0_real64])
        call build(ig%geoblock(2), NH, [0.28_real64, 0.72_real64])
        call read_cdp_bc_file('cutd1-', mat, ig%geoblock, gas)
        call read_cut_file('cutd1-', ig%geoblock)
        call check('the fixture is read as a cut-overlap mesh', cutMesh)

        ! the closed form: classes and holders of G's cells
        allocate(cls(NG, NG, NG), hold(4, NG, NG, NG))
        do k = 1, NG; do j = 1, NG; do i = 1, NG
            cls(i, j, k) = 0
            hold(:, i, j, k) = [1, i, j, k]
            if (all([i, j, k] >= 5 .and. [i, j, k] <= 8)) then
                cls(i, j, k) = 2
                hold(:, i, j, k) = 0
            elseif (all([i, j, k] >= 4 .and. [i, j, k] <= 9)) then
                cls(i, j, k) = 1
            endif
        enddo; enddo; enddo
        do k = 4, 9; do j = 4, 9; do i = 4, 9
            if (count([i, j, k] == 4 .or. [i, j, k] == 9) /= 1) cycle
            call merge_face_cell([i, j, k], hold)
        enddo; enddo; enddo

        ! R1
        n = 0
        sumc = 0
        do k = 1, NG; do j = 1, NG; do i = 1, NG
            c = cut_class(ig, 1, i, j, k)
            if (c >= 0 .and. c <= 2) n(c) = n(c) + 1
            sumc = sumc + c
        enddo; enddo; enddo
        call check_int('R1 block 1 cells of class 0', n(0), 1512)
        call check_int('R1 block 1 cells of class 1', n(1), 152)
        call check_int('R1 block 1 cells of class 2', n(2), 64)
        nbad = 0
        do k = 1, NH; do j = 1, NH; do i = 1, NH
            c = cut_class(ig, 2, i, j, k)
            if (c /= 0) nbad = nbad + 1
            sumc = sumc + c
        enddo; enddo; enddo
        call check_int('R1 block 2 cells not of class 0', nbad, 0)
        call check_int('R1 cut_class summed over both blocks', sumc, 280)

        ! R2
        nbad = 0
        nown = 0
        do k = 1, NG; do j = 1, NG; do i = 1, NG
            got = owner_of(ig, 1, i, j, k)
            want = hold(:, i, j, k)
            if (any(got /= want) .or. cut_class(ig, 1, i, j, k) /= cls(i, j, k)) then
                nbad = nbad + 1
                if (nbad <= 5) print '(a,3(i0,1x),a,4(i0,1x),a,4(i0,1x))', '         cell ', i, j, k, ': owner ', &
                    got, ' want ', want
            endif
            if (got(1) /= 0 .and. any(got(2:4) /= [i, j, k])) nown = nown + 1
        enddo; enddo; enddo
        do k = 1, NH; do j = 1, NH; do i = 1, NH
            if (any(owner_of(ig, 2, i, j, k) /= [2, i, j, k])) nbad = nbad + 1
        enddo; enddo; enddo
        call check_int('R2 cells whose owner_of is not the closed form''s (of 1944)', nbad, 0)
        call check_int('R2 cells whose owner_of is another cell (a count)', nown, 96)

        ! R3
        call printed_volumes(ig%geoblock(1)%cellVol, vexp)
        nbad = 0
        do k = 1, NG; do j = 1, NG; do i = 1, NG
            v = group_volume(ig, 1, i, j, k)
            if (v /= vexp(i, j, k)) then
                nbad = nbad + 1
                if (nbad <= 5) print '(a,3(i0,1x),a,es24.16,a,es24.16)', '         cell ', i, j, k, ': ', v, ' want ', &
                    vexp(i, j, k)
            endif
        enddo; enddo; enddo
        do k = 1, NH; do j = 1, NH; do i = 1, NH
            if (group_volume(ig, 2, i, j, k) /= ig%geoblock(2)%cellVol(i, j, k)) nbad = nbad + 1
        enddo; enddo; enddo
        call check_int('R3 cells whose group_volume is not the printed one (of 1944)', nbad, 0)

        ! R4
        call check_int('R4 owner_of block 3 (sum of the indices)', sum(owner_of(ig, 3, 1, 1, 1)), 0)
        call check_int('R4 owner_of cell 13 of block 1 (sum of the indices)', sum(owner_of(ig, 1, 13, 1, 1)), 0)
        call check_int('R4 cut_class block 3', cut_class(ig, 3, 1, 1, 1), -1)
        call check_int('R4 cut_class cell 0 of block 2', cut_class(ig, 2, 1, 0, 1), -1)
        call check('R4 group_volume cell 13 of block 1 is 0', group_volume(ig, 1, 13, 1, 1) == 0.0_real64)
    end subroutine d1_mesh

    !> R5: one block of 2^3 cells, every face 400, no cut file.
    subroutine plain_mesh
        type(obj_IGLOO)                 :: ig
        type(obj_flowblock)             :: gas(1)
        type(obj_material), allocatable :: mat(:)
        integer :: u, f, m, n, i, j, k, nbad, mm(6), nn(6)
        nb = 1; nm = 1
        allocate(mat(1))
        mat(1)%ngroups = 1
        allocate(ig%geoblock(1))
        call build(ig%geoblock(1), 2, [0.0_real64, 1.0_real64])
        mm = [2, 2, 2, 2, 2, 2]
        nn = [2, 2, 2, 2, 2, 2]
        open(newunit=u, file='INPUT/plain-bc.txt', status='replace', action='write')
        do f = 1, 6
            do n = 1, nn(f); do m = 1, mm(f)
                call ig%geoblock(1)%fmn2ijk(f, m, n, i, j, k)
                write(u, '(6i8)') 1, i, j, k, f, 400
            enddo; enddo
        enddo
        close(u)
        call read_cdp_bc_file('plain-', mat, ig%geoblock, gas)
        call read_cut_file('plain-', ig%geoblock)
        call check('R5 a mesh without the cut is not a cut-overlap mesh', .not. cutMesh)
        nbad = 0
        do k = 1, 2; do j = 1, 2; do i = 1, 2
            if (any(owner_of(ig, 1, i, j, k) /= [1, i, j, k])) nbad = nbad + 1
            if (cut_class(ig, 1, i, j, k) /= 0) nbad = nbad + 1
            if (group_volume(ig, 1, i, j, k) /= ig%geoblock(1)%cellVol(i, j, k)) nbad = nbad + 1
        enddo; enddo; enddo
        call check_int('R5 cells whose answers are not the cell''s own (of 8 x 3)', nbad, 0)
    end subroutine plain_mesh

    !> A cube [x(1), x(2)]^3 of n^3 cells through the production geometry path (cell centres, face cells, volumes).
    subroutine build(blk, n, x)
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
    end subroutine build

    !> The group of the cut cell c open across one face: it and its face neighbour away from H, held by the lower
    !  (k, j, i) of the two.
    subroutine merge_face_cell(c, hold)
        integer, intent(in)    :: c(3)
        integer, intent(inout) :: hold(:,:,:,:)
        integer :: p(3), d, h(3)
        p = c
        do d = 1, 3
            if (c(d) == 4) p(d) = 3
            if (c(d) == 9) p(d) = 10
        enddo
        h = c
        if (later(c, p)) h = p
        hold(:, c(1), c(2), c(3)) = [1, h]
        hold(:, p(1), p(2), p(3)) = [1, h]
    end subroutine merge_face_cell

    logical function later(a, b)
        integer, intent(in) :: a(3), b(3)
        if (a(3) /= b(3)) then
            later = a(3) > b(3)
        elseif (a(2) /= b(2)) then
            later = a(2) > b(2)
        else
            later = a(1) > b(1)
        endif
    end function later

    !> The volumes the data of G's cells refer to, from the lines of CELLS read here: a member's the sum of its group's
    !  two printed volumes, an unmerged cut cell's its printed open volume, a retired cell's 0, the others' the cell's
    !  (vol). Also checks the printed open fractions against the closed forms.
    subroutine printed_volumes(vol, vexp)
        real(real64),              intent(in)  :: vol(:,:,:)
        real(real64), allocatable, intent(out) :: vexp(:,:,:)
        character(len=512) :: line
        integer :: u, ios, nc, c, q, a(6), nbad, e
        integer, allocatable :: cl(:,:)
        real(real64), allocatable :: vf(:)
        real(real64) :: r(4), h3, fr, want
        h3 = (1.0_real64/NG)**3
        vexp = vol
        open(newunit=u, file='INPUT/cutd1-cut.txt', status='old', action='read')
        do
            read(u, '(a)') line
            if (index(line, 'CELLS') == 1) exit
        enddo
        read(line(6:), *) nc
        allocate(cl(6, nc), vf(nc))
        nbad = 0
        do c = 1, nc
            read(u, *, iostat=ios) a, r
            if (ios /= 0) error stop 'test_cut_reader: a line of CELLS cannot be read'
            cl(:, c) = a
            vf(c) = r(1)
            if (a(5) == 1) then
                e = count(a(2:4) == 4 .or. a(2:4) == 9)
                want = 1.0_real64 - 0.64_real64**e
                fr = r(1)/h3
                if (abs(fr - want) > 1.0e-12_real64) nbad = nbad + 1
            endif
        enddo
        close(u)
        call check_int('R3 printed open fractions off the closed forms by more than 1e-12', nbad, 0)
        do c = 1, nc
            if (cl(5, c) == 2) then
                vexp(cl(2, c), cl(3, c), cl(4, c)) = 0.0_real64
            elseif (cl(6, c) == 0) then
                vexp(cl(2, c), cl(3, c), cl(4, c)) = vf(c)
            else
                do q = 1, nc
                    if (q /= c .and. cl(6, q) == cl(6, c)) &
                        vexp(cl(2, c), cl(3, c), cl(4, c)) = vf(min(c, q)) + vf(max(c, q))
                enddo
            endif
        enddo
    end subroutine printed_volumes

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

end program test_cut_reader
