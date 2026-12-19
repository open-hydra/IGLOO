program test_dual_face_rule
    !
    ! The face rule of a gas dual cell (geometry.f90 dualTieState, pickTie): among the cells that hold a point on a
    ! face, (1) those its velocity leaves through none of the faces it lies on, then, across a face the velocity has
    ! no component across, those the gas velocity leaves through none of them, (2) the one whose centre (the mean of
    ! its nodes) is closer, to within the containment band, (3) the lowest index, k then j then i. Cells 50-150 m from
    ! the origin, rotated at random, their nodes computed once as a mesh holds them.
    !
    !   R1  3D, two boxes sharing a face (edge h = 1e-2, 1e-4, 1e-6 m), NROT orientations x NPTS points on the face,
    !       1 % of h clear of its edges (a point there lies on a side face too); the upper box as wide as the lower
    !       one, then 0.7 as wide: the box the velocity points into (random directions at least 1e-5 off the face),
    !       else (one point in ten moves along the face or rests) the narrower box, the lower one when they are equal
    !   R2  2D, two quads sharing an edge, the same
    !   R3  3D, the eight boxes around a node, the 27 velocity patterns of components -1, 0, +1, the upper boxes as
    !       wide as the lower ones, then 0.7 as wide along each axis: along each axis the side of the component, at 0
    !       the narrower side, the lower one when equal
    !   G   2D, the four quads around a node of a sheared lattice (node (a, b) at ((a + s b) h, b h), s = 0.1, 0.3,
    !       0.6), the point on the node at rest, the four cells handed over in four orders: the lower right one for every
    !       order (it and the upper left are nearest, then the lower row); non-vacuous: the two x-faces at the node
    !       decide apart by their nearer centres (lower: right, upper: left), so a face-by-face choice is not this one
    !   W   witness (R2's points): the strict 2D edge test puts some point of the shared edge in neither or both quads
    !   T   witness (R1's equal boxes): the two centre distances differ in floating point for some point -- exact
    !       equality would let the bits decide; the band does not
    !   V   R1's boxes and R2's quads, the point on the face moving along it or at rest, the gas velocity at least 1e-5
    !       off the face in nine points of ten: the cell the gas points into; else (the gas along the face too) R1's
    !       answer
    !   I   the gas interpolation is the same in both cells on their shared face: random node values (the face's
    !       nodes shared), interp2ndOrder in two boxes, interp2ndOrder2D in two quads, at the R1/R2 points: equal to
    !       4 x (the band / h) x the node values' range -- the Newton inverse stops within the band -- plus round-off;
    !       non-vacuous: the two cells' first nodes (an injection at the first node) differ by more than that on every point
    !   N   a point that is not finite (every centre distance NaN), with and without the gas level: the lowest index of
    !       the cells, never an index outside them
    !
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use IGLOO_RayFaceIntersection3D, only: dualTieState, pickTie, isPointInsideQuadrilateral, hexTol
    use Lib_Equations, only: interp2ndOrder, interp2ndOrder2D
    implicit none

    integer, parameter :: NROT = 200, NPTS = 1000
    real(real64), parameter :: X0 = 100._real64
    integer, parameter :: CORN(3, 8) = reshape([0,0,0, 0,0,1, 0,1,1, 0,1,0, 1,0,0, 1,0,1, 1,1,1, 1,1,0], [3, 8])
    integer, parameter :: HI(3) = [10, 10, 10]
    integer(8) :: seed
    integer :: nfail, ih, iw, nwit, nneq, nsplit
    real(real64) :: hs(3) = [1.e-2_real64, 1.e-4_real64, 1.e-6_real64], ws(2) = [1._real64, 0.7_real64]

    nfail = 0; nwit = 0; nneq = 0; nsplit = 0
    seed = 20261216_8
    do iw = 1, 2
        do ih = 1, 3
            call faces3D(hs(ih), ws(iw))
            call edges2D(hs(ih), ws(iw))
            call interpFaces(hs(ih), ws(iw))
            call gasFaces(hs(ih), ws(iw), .false.)
            call gasFaces(hs(ih), ws(iw), .true.)
            if (iw == 1) call shearedNode(hs(ih))
        enddo
        call nodes3D(ws(iw))
    enddo
    call witness('W: the strict 2D edge test, points of a shared edge in neither or both quads', nwit)
    call witness('T: equal boxes, centre distances not equal in floating point', nneq)
    call witness('G: sheared nodes whose two x-faces decide apart', nsplit)
    call nanPoint()

    print '(a)', ''
    if (nfail == 0) then
        print '(a)', '[PASS] test_dual_face_rule: every point on a dual face, edge or node gets the cell of the face rule'
    else
        print '(a,i0,a)', '[FAIL] test_dual_face_rule: ', nfail, ' assertion(s) failed'
        error stop 1
    endif

contains

    !> The face rule over the nc cells of verts (cell indices idx): the position in the list of the cell chosen, 0 when
    !  no cell holds p; dists returns each cell's centre distance.
    integer function choose(p, v, nc, idx, verts, is2D, dists, vg)
        integer,      intent(in)  :: nc, idx(3, nc)
        real(real64), intent(in)  :: p(3), v(3), verts(:,:,:)
        logical,      intent(in)  :: is2D
        real(real64), intent(out) :: dists(nc)
        real(real64), optional, intent(in) :: vg(3)   !> the gas velocity at p
        integer      :: m, n, cand(3, nc), c(3), pos(nc)
        logical      :: held, near, notOut(nc), nout, tg, tang(nc), notG(nc)
        real(real64) :: d, tol, dist(nc), tolS, g(3)

        n = 0; tolS = 0._real64; choose = 0
        g = 0._real64
        if (present(vg)) g = vg
        do m = 1, nc
            call dualTieState(p, v, idx(:, m), HI, verts(:, :, m), is2D, held, near, nout, d, tol, vg=g, tang=tg, &
                              notOutG=notG(n + 1))
            dists(m) = d
            if (.not. held) cycle
            n = n + 1; cand(:, n) = idx(:, m); notOut(n) = nout; dist(n) = d; pos(n) = m; tang(n) = tg
            tolS = max(tolS, tol)
        enddo
        if (n == 0) return
        if (present(vg) .and. n > 1 .and. any(tang(1:n))) then
            c = pickTie(n, cand(:, 1:n), notOut(1:n), dist(1:n), tolS, notG(1:n))
        else
            c = pickTie(n, cand(:, 1:n), notOut(1:n), dist(1:n), tolS)
        endif
        do m = 1, n
            if (all(cand(:, m) == c)) choose = pos(m)
        enddo
    end function choose

    !> R1 at edge h, the upper box w times as wide.
    subroutine faces3D(h, w)
        real(real64), intent(in) :: h, w
        real(real64) :: M(3,3), Xc(3), V(3, 8, 2), p(3), v3(3), dd(2)
        integer :: ir, s, c, bad, kind, want, got
        integer, parameter :: IDX(3, 2) = reshape([2,2,2, 3,2,2], [3, 2])

        bad = 0
        do ir = 1, NROT
            call rotation(M)
            Xc = X0*[0.5_real64 + uniform(), 0.5_real64 + uniform(), 0.5_real64 + uniform()]
            do c = 1, 8
                V(:, c, 1) = place(M, Xc, [CORN(1, c)*h, CORN(2, c)*h, CORN(3, c)*h])
                V(:, c, 2) = place(M, Xc, [h + CORN(1, c)*w*h, CORN(2, c)*h, CORN(3, c)*h])
            enddo
            do s = 1, NPTS
                p = place(M, Xc, [h, (0.01_real64 + 0.98_real64*uniform())*h, (0.01_real64 + 0.98_real64*uniform())*h])
                call velocity3(M, v3, kind)
                if (kind == 0) then
                    want = merge(2, 1, dot_product(v3, M(:,1)) > 0._real64)
                else
                    want = merge(1, 2, w == 1._real64)
                endif
                got = choose(p, v3, 2, IDX, V, .false., dd)
                if (got /= want) bad = bad + 1
                if (w == 1._real64 .and. dd(1) /= dd(2)) nneq = nneq + 1
            enddo
        enddo
        call verdict('R1', h, w, bad, NROT*NPTS)
    end subroutine faces3D

    !> R2 at edge h, the upper quad w times as wide; and the witness W.
    subroutine edges2D(h, w)
        real(real64), intent(in) :: h, w
        real(real64) :: th, R(3,3), Xc(3), Q(3, 4, 2), p(3), v3(3), t, dd(2)
        integer :: ir, s, bad, kind, want, got
        integer, parameter :: IDX(3, 2) = reshape([2,2,1, 3,2,1], [3, 2])
        integer, parameter :: QC(2, 4) = reshape([0,0, 1,0, 1,1, 0,1], [2, 4])
        integer :: iq

        bad = 0
        do ir = 1, NROT
            th = 6.283185307179586_real64*uniform()
            R = 0._real64
            R(1,:) = [cos(th), -sin(th), 0._real64]; R(2,:) = [sin(th), cos(th), 0._real64]; R(3,3) = 1._real64
            Xc = [X0*(0.5_real64 + uniform()), X0*(0.5_real64 + uniform()), 0._real64]
            do iq = 1, 4
                Q(:, iq, 1) = place(R, Xc, [QC(1, iq)*h, QC(2, iq)*h, 0._real64])
                Q(:, iq, 2) = place(R, Xc, [h + QC(1, iq)*w*h, QC(2, iq)*h, 0._real64])
            enddo
            do s = 1, NPTS
                t = 0.01_real64 + 0.98_real64*uniform()
                p = Q(:, 2, 1) + t*(Q(:, 3, 1) - Q(:, 2, 1))
                call velocity2(R, v3, kind)
                if (kind == 0) then
                    want = merge(2, 1, dot_product(v3, R(:,1)) > 0._real64)
                else
                    want = merge(1, 2, w == 1._real64)
                endif
                got = choose(p, v3, 2, IDX, Q, .true., dd)
                if (got /= want) bad = bad + 1
                if (isPointInsideQuadrilateral(p, Q(:, :, 1)) .eqv. isPointInsideQuadrilateral(p, Q(:, :, 2))) &
                    nwit = nwit + 1
            enddo
        enddo
        call verdict('R2', h, w, bad, NROT*NPTS)
    end subroutine edges2D

    !> G at edge h: the four quads LL, LR, UL, UR around the node of a sheared lattice, the point on it at rest.
    subroutine shearedNode(h)
        real(real64), intent(in) :: h
        real(real64), parameter :: SH(3) = [0.1_real64, 0.3_real64, 0.6_real64]
        integer, parameter :: QC(2, 4) = reshape([0,0, 1,0, 1,1, 0,1], [2, 4])
        integer, parameter :: LO(2, 4) = reshape([0,0, 1,0, 0,1, 1,1], [2, 4])
        integer, parameter :: PERM(4, 4) = reshape([1,2,3,4, 4,3,2,1, 3,1,4,2, 2,4,1,3], [4, 4])
        real(real64) :: th, R(3,3), Xc(3), Q(3, 4, 4), QP(3, 4, 4), p(3), v3(3), dd(4)
        integer :: ir, is, iq, ic, ip, idx(3, 4), idxP(3, 4), got, bad, ntry

        bad = 0; ntry = 0; v3 = 0._real64
        do ic = 1, 4
            idx(:, ic) = [2 + LO(1, ic), 2 + LO(2, ic), 1]
        enddo
        do ir = 1, NROT
            th = 6.283185307179586_real64*uniform()
            R = 0._real64
            R(1,:) = [cos(th), -sin(th), 0._real64]; R(2,:) = [sin(th), cos(th), 0._real64]; R(3,3) = 1._real64
            Xc = [X0*(0.5_real64 + uniform()), X0*(0.5_real64 + uniform()), 0._real64]
            do is = 1, 3
                do ic = 1, 4
                    do iq = 1, 4
                        Q(:, iq, ic) = place(R, Xc, [(LO(1, ic) + QC(1, iq) + SH(is)*(LO(2, ic) + QC(2, iq)))*h, &
                                                     (LO(2, ic) + QC(2, iq))*h, 0._real64])
                    enddo
                enddo
                p = place(R, Xc, [(1._real64 + SH(is))*h, h, 0._real64])
                do ip = 1, 4
                    do ic = 1, 4
                        QP(:, :, ic) = Q(:, :, PERM(ic, ip)); idxP(:, ic) = idx(:, PERM(ic, ip))
                    enddo
                    got = choose(p, v3, 4, idxP, QP, .true., dd)
                    ntry = ntry + 1
                    if (got == 0) then
                        bad = bad + 1
                    elseif (any(idxP(:, got) /= idx(:, 2))) then
                        bad = bad + 1
                    endif
                enddo
                got = choose(p, v3, 4, idx, Q, .true., dd)
                if (dd(2) < dd(1) .and. dd(3) < dd(4)) nsplit = nsplit + 1
            enddo
        enddo
        print '(2x,a,es8.1,a,i0,a,i0,a)', 'G h ', h, ' m: ', bad, ' of ', ntry, &
            ' sheared-node points (3 shears x 4 candidate orders) not given the lower right cell'
        if (bad > 0) nfail = nfail + 1
    end subroutine shearedNode

    !> R3: the eight boxes (lower corners at offsets a, b, c in {0, 1}) around the node at (h, h, h), the upper boxes
    !  w times as wide along each axis.
    subroutine nodes3D(w)
        real(real64), intent(in) :: w
        real(real64), parameter :: h = 1.e-3_real64
        real(real64) :: M(3,3), Xc(3), V(3, 8, 8), p(3), v3(3), lo(3), wid(3), dd(8)
        integer :: ir, a, b, c, q, sx, sy, sz, sgn(3), want(3), bad, ntry, idx(3, 8), im, got, ax

        bad = 0; ntry = 0
        do ir = 1, NROT
            call rotation(M)
            Xc = X0*[0.5_real64 + uniform(), 0.5_real64 + uniform(), 0.5_real64 + uniform()]
            im = 0
            do c = 0, 1; do b = 0, 1; do a = 0, 1
                im = im + 1
                idx(:, im) = [2 + a, 2 + b, 2 + c]
                lo  = merge(h, 0._real64, [a, b, c] == 1)
                wid = merge(w*h, h, [a, b, c] == 1)
                do q = 1, 8
                    V(:, q, im) = place(M, Xc, lo + CORN(:, q)*wid)
                enddo
            enddo; enddo; enddo
            p = place(M, Xc, [h, h, h])
            do sz = -1, 1; do sy = -1, 1; do sx = -1, 1
                sgn = [sx, sy, sz]
                v3 = M(:,1)*sx + M(:,2)*sy + M(:,3)*sz
                do ax = 1, 3
                    if (sgn(ax) /= 0) then; want(ax) = merge(1, 0, sgn(ax) > 0)
                    else;                   want(ax) = merge(0, 1, w == 1._real64); endif
                enddo
                got = choose(p, v3, 8, idx, V, .false., dd)
                ntry = ntry + 1
                if (got == 0) then
                    bad = bad + 1
                elseif (any(idx(:, got) /= 2 + want)) then
                    bad = bad + 1
                endif
            enddo; enddo; enddo
        enddo
        call verdict('R3', h, w, bad, ntry)
    end subroutine nodes3D

    !> V at edge h, the upper cell w times as wide: two boxes (is2D false) or two quads sharing a face, the point on
    !  it moving along it or at rest, the gas velocity deciding.
    subroutine gasFaces(h, w, is2D)
        real(real64), intent(in) :: h, w
        logical,      intent(in) :: is2D
        real(real64) :: M(3,3), Xc(3), V(3, 8, 2), p(3), vp(3), vgas(3), nrm(3), dd(2), th
        integer :: ir, s, c, bad, want, got, nv
        integer, parameter :: IDX3(3, 2) = reshape([2,2,2, 3,2,2], [3, 2]), IDX2(3, 2) = reshape([2,2,1, 3,2,1], [3, 2])
        integer, parameter :: QC(2, 4) = reshape([0,0, 1,0, 1,1, 0,1], [2, 4])

        bad = 0; nv = merge(4, 8, is2D)
        do ir = 1, NROT
            if (is2D) then
                th = 6.283185307179586_real64*uniform()
                M = 0._real64
                M(1,:) = [cos(th), -sin(th), 0._real64]; M(2,:) = [sin(th), cos(th), 0._real64]; M(3,3) = 1._real64
                Xc = [X0*(0.5_real64 + uniform()), X0*(0.5_real64 + uniform()), 0._real64]
                do c = 1, 4
                    V(:, c, 1) = place(M, Xc, [QC(1, c)*h, QC(2, c)*h, 0._real64])
                    V(:, c, 2) = place(M, Xc, [h + QC(1, c)*w*h, QC(2, c)*h, 0._real64])
                enddo
            else
                call rotation(M)
                Xc = X0*[0.5_real64 + uniform(), 0.5_real64 + uniform(), 0.5_real64 + uniform()]
                do c = 1, 8
                    V(:, c, 1) = place(M, Xc, [CORN(1, c)*h, CORN(2, c)*h, CORN(3, c)*h])
                    V(:, c, 2) = place(M, Xc, [h + CORN(1, c)*w*h, CORN(2, c)*h, CORN(3, c)*h])
                enddo
            endif
            nrm = M(:,1)
            do s = 1, NPTS/10
                if (is2D) then
                    p = V(:, 2, 1) + (0.01_real64 + 0.98_real64*uniform())*(V(:, 3, 1) - V(:, 2, 1))
                    vp = M(:,2)*(uniform() - 0.5_real64)
                else
                    p = place(M, Xc, [h, (0.01_real64 + 0.98_real64*uniform())*h, (0.01_real64 + 0.98_real64*uniform())*h])
                    vp = M(:,2)*(uniform() - 0.5_real64) + M(:,3)*(uniform() - 0.5_real64)
                endif
                if (uniform() < 0.5_real64) vp = 0._real64
                if (uniform() < 0.1_real64) then
                    vgas = M(:,2)*(uniform() - 0.5_real64)
                    want = merge(1, 2, w == 1._real64)
                else
                    do
                        vgas = [gauss(), gauss(), merge(0._real64, gauss(), is2D)]
                        if (abs(dot_product(vgas, nrm)) > 1.e-5_real64*norm2(vgas)) exit
                    enddo
                    want = merge(2, 1, dot_product(vgas, nrm) > 0._real64)
                endif
                if (is2D) then
                    got = choose(p, vp, 2, IDX2, V(:, 1:nv, :), .true., dd, vgas)
                else
                    got = choose(p, vp, 2, IDX3, V(:, 1:nv, :), .false., dd, vgas)
                endif
                if (got /= want) bad = bad + 1
            enddo
        enddo
        call verdict(merge('V2', 'V3', is2D), h, w, bad, NROT*(NPTS/10))
    end subroutine gasFaces

    !> I at edge h, the upper cell w times as wide: the interpolation of both cells at points of their shared face.
    subroutine interpFaces(h, w)
        real(real64), intent(in) :: h, w
        real(real64) :: M(3,3), Xc(3), V(3, 8, 2), Q(3, 4, 2), p(3), gA(1, 8), gB(1, 8), qA(1, 4), qB(1, 4)
        real(real64) :: xi(3), vA(1), vB(1), tol, th, R(3,3)
        integer :: ir, s, c, iq, bad, bad2, nred
        integer, parameter :: QC(2, 4) = reshape([0,0, 1,0, 1,1, 0,1], [2, 4])

        bad = 0; bad2 = 0; nred = 0
        do ir = 1, NROT
            call rotation(M)
            Xc = X0*[0.5_real64 + uniform(), 0.5_real64 + uniform(), 0.5_real64 + uniform()]
            do c = 1, 8
                V(:, c, 1) = place(M, Xc, [CORN(1, c)*h, CORN(2, c)*h, CORN(3, c)*h])
                V(:, c, 2) = place(M, Xc, [h + CORN(1, c)*w*h, CORN(2, c)*h, CORN(3, c)*h])
                gA(1, c) = 1000._real64*uniform()
                gB(1, c) = 1000._real64*uniform()
            enddo
            gB(1, 1:4) = gA(1, 5:8)                       ! the shared face: A's x = h nodes are B's x = h nodes
            tol = 4._real64*max(hexTol(V(:,:,1)), hexTol(V(:,:,2)))/h*(maxval([gA, gB]) - minval([gA, gB])) + &
                  64._real64*epsilon(1._real64)*maxval(abs([gA, gB]))
            do s = 1, NPTS/10
                p = place(M, Xc, [h, (0.01_real64 + 0.98_real64*uniform())*h, (0.01_real64 + 0.98_real64*uniform())*h])
                xi = 0.5_real64; call interp2ndOrder(V(:,:,1), gA, p, 1, xi, vA)
                xi = 0.5_real64; call interp2ndOrder(V(:,:,2), gB, p, 1, xi, vB)
                if (abs(vA(1) - vB(1)) > tol) bad = bad + 1
                if (abs(gA(1, 1) - gB(1, 1)) > tol) nred = nred + 1
            enddo
            th = 6.283185307179586_real64*uniform()
            R = 0._real64
            R(1,:) = [cos(th), -sin(th), 0._real64]; R(2,:) = [sin(th), cos(th), 0._real64]; R(3,3) = 1._real64
            Xc(3) = 0._real64
            do iq = 1, 4
                Q(:, iq, 1) = place(R, Xc, [QC(1, iq)*h, QC(2, iq)*h, 0._real64])
                Q(:, iq, 2) = place(R, Xc, [h + QC(1, iq)*w*h, QC(2, iq)*h, 0._real64])
                qA(1, iq) = 1000._real64*uniform(); qB(1, iq) = 1000._real64*uniform()
            enddo
            qB(1, 1) = qA(1, 2); qB(1, 4) = qA(1, 3)       ! the shared edge
            tol = 4._real64*64._real64*epsilon(1._real64)*maxval(abs(Q))/h*(maxval([qA, qB]) - minval([qA, qB])) + &
                  64._real64*epsilon(1._real64)*maxval(abs([qA, qB]))
            do s = 1, NPTS/10
                p = Q(:, 2, 1) + (0.01_real64 + 0.98_real64*uniform())*(Q(:, 3, 1) - Q(:, 2, 1))
                call interp2ndOrder2D(Q(:,:,1), qA, p, 1, vA)
                call interp2ndOrder2D(Q(:,:,2), qB, p, 1, vB)
                if (abs(vA(1) - vB(1)) > tol) bad2 = bad2 + 1
            enddo
        enddo
        print '(2x,a,es8.1,a,f4.2,a,i0,a,i0,a,i0,a,i0,a)', 'I h ', h, ' m, upper width ', w, ': ', bad, ' (3D) and ', &
            bad2, ' (2D) of ', NROT*(NPTS/10), ' face points with the two cells apart; first nodes apart on ', nred, &
            ' (3D)'
        if (bad > 0 .or. bad2 > 0) nfail = nfail + 1
        if (nred < NROT*(NPTS/10)/2) then
            print '(2x,a)', '[FAIL] I: the first nodes agree on half the points or more (the leg cannot tell them apart)'
            nfail = nfail + 1
        endif
    end subroutine interpFaces

    !> N: every centre distance NaN (a point that is not finite): one of the cells, the lowest index
    subroutine nanPoint()
        integer :: cand(3, 3), c(3), cg(3), bad
        logical :: notOut(3), notG(3)
        real(real64) :: dist(3)
        cand = reshape([5,5,6, 6,5,5, 5,5,5], [3, 3])
        notOut = .true.; notG = .true.
        dist = ieee_value(1._real64, ieee_quiet_nan)
        c = pickTie(3, cand, notOut, dist, 1.e-9_real64)
        cg = pickTie(3, cand, notOut, dist, 1.e-9_real64, notG)
        bad = count([any(c /= [5,5,5]), any(cg /= [5,5,5])])
        print '(a,3(1x,i0),a,3(1x,i0))', '  N  every centre distance NaN: cell', c, '; with the gas level', cg
        if (bad > 0) then
            nfail = nfail + 1
            print '(a,i0,a)', '  [FAIL] N: ', bad, ' choice(s) not the lowest-index cell (5, 5, 5)'
        endif
    end subroutine nanPoint


    subroutine verdict(tag, h, w, bad, ntot)
        character(*), intent(in) :: tag
        real(real64), intent(in) :: h, w
        integer,      intent(in) :: bad, ntot
        print '(2x,a,a,es8.1,a,f4.2,a,i0,a,i0,a)', tag, ' h ', h, ' m, upper width ', w, ': ', bad, ' of ', ntot, &
            ' points not given the cell of the face rule'
        if (bad > 0) nfail = nfail + 1
    end subroutine verdict

    subroutine witness(what, n)
        character(*), intent(in) :: what
        integer,      intent(in) :: n
        if (n == 0) then
            print '(2x,a,a)', '[FAIL] ', what//': none (vacuous)'
            nfail = nfail + 1
        else
            print '(2x,a,a,i0)', what, ': ', n
        endif
    end subroutine witness

    !> A velocity for R1: kind 0 a random direction at least 1e-5 off the face (closer, the rule's threshold decides,
    !  not the sign: kind 1's case); 1 along the face (no component across it); 2 at rest.
    subroutine velocity3(M, v, kind)
        real(real64), intent(in)  :: M(3,3)
        real(real64), intent(out) :: v(3)
        integer,      intent(out) :: kind
        real(real64) :: u
        u = uniform()
        if (u < 0.05_real64) then
            kind = 1; v = M(:,2)*(uniform() - 0.5_real64) + M(:,3)*(uniform() - 0.5_real64)
        elseif (u < 0.1_real64) then
            kind = 2; v = 0._real64
        else
            kind = 0
            do
                v = [gauss(), gauss(), gauss()]
                if (abs(dot_product(v, M(:,1))) > 1.e-5_real64*norm2(v)) exit
            enddo
        endif
    end subroutine velocity3

    !> A velocity for R2, as velocity3 in the plane.
    subroutine velocity2(R, v, kind)
        real(real64), intent(in)  :: R(3,3)
        real(real64), intent(out) :: v(3)
        integer,      intent(out) :: kind
        real(real64) :: u
        u = uniform()
        if (u < 0.05_real64) then
            kind = 1; v = R(:,2)*(uniform() - 0.5_real64)
        elseif (u < 0.1_real64) then
            kind = 2; v = 0._real64
        else
            kind = 0
            do
                v = [gauss(), gauss(), 0._real64]
                if (abs(dot_product(v, R(:,1))) > 1.e-5_real64*norm2(v)) exit
            enddo
        endif
    end subroutine velocity2

    function place(M, Xc, x) result(p)
        real(real64), intent(in) :: M(3,3), Xc(3), x(3)
        real(real64) :: p(3)
        integer :: q
        do q = 1, 3
            p(q) = Xc(q) + M(q,1)*x(1) + M(q,2)*x(2) + M(q,3)*x(3)
        enddo
    end function place

    subroutine rotation(M)
        real(real64), intent(out) :: M(3,3)
        real(real64) :: q(4), a, b, c, d
        q = [gauss(), gauss(), gauss(), gauss()]
        q = q/norm2(q)
        a = q(1); b = q(2); c = q(3); d = q(4)
        M(1,:) = [a*a + b*b - c*c - d*d, 2*(b*c - a*d),         2*(b*d + a*c)]
        M(2,:) = [2*(b*c + a*d),         a*a - b*b + c*c - d*d, 2*(c*d - a*b)]
        M(3,:) = [2*(b*d - a*c),         2*(c*d + a*b),         a*a - b*b - c*c + d*d]
    end subroutine rotation

    real(real64) function gauss()
        gauss = sqrt(-2._real64*log(max(uniform(), 1.e-300_real64)))*cos(6.283185307179586_real64*uniform())
    end function gauss

    real(real64) function uniform()
        seed = modulo(16807_8*seed, 2147483647_8)
        uniform = real(seed, real64)/2147483647._real64
    end function uniform

end program test_dual_face_rule
