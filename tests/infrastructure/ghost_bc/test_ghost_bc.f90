program test_ghost_bc
    !
    ! The ord2 gas ghost ring must know the boundary conditions.
    !
    ! Under gas-order 2 the gas is sampled on a DUAL mesh whose first and last cell in every
    ! direction straddle the domain boundary: half of each lies outside, on a ring of ghost
    ! nodes. fillGhostGradient fills that ring by each face's condition; the failure mode is a
    ! blind linear extrapolation, 2q1 - q2, on every face regardless of what the face IS.
    !
    ! At a gas-solid plane that is wrong in the one way that matters to a parcel: the sampled
    ! normal velocity at the plane is (v_ghost + v_1)/2 = (3 v_1 - v_2)/2, not 0, so a parcel
    ! in the boundary dual row is dragged through a plane the gas cannot cross. A bc-aware
    ! fill must live in fillGhostGradient itself: a setup-time fill (a post-pass of
    ! read_cdp_bc_file) is overwritten by fillGhostGradient before any parcel reads it, and
    ! does not run on sweeps >= 1 -- import_gas rewrites only the interior.
    !
    ! The 300/301 fill mirrors the INTERIOR partner's normal component into the ghost,
    !
    !     v_g <- v_g - ((v_g + v_i).n) n        =>   v_g.n = -v_i.n
    !
    ! keeping the tangential part from the linear fill. Mirroring the linear ghost instead
    ! (v_lin - 2(v_lin.n)n) zeroes the plane value only for a uniform normal profile: G2 is
    ! the case that separates them. Keeping the tangential part from the linear fill is what
    ! leaves the swirl-wedge fixtures bit-exact (v.n = 0 there, so the update is a no-op),
    ! where a copy-then-mirror would move their W = omega*y profile.
    !
    ! Cases. Box 4 x 3 (x 2), H = 0.25, so the geo cell centres are y_c = 0.125, 0.375, 0.625
    ! and the dual straddles y = 0 between the ghost row j = 0 and the first interior row.
    ! Every sample is taken AT the plane, through the production path
    ! (gasProperties -> getVertices -> sampleGas2D / interp2ndOrder), never by reading the
    ! ghost array directly -- except G5, where the ghost IS the observable.
    !
    !   G1  2D uniform inflow   f3=300      v=(1,-0.1,0)     RED v_y = -0.1        GREEN 0
    !   G2  2D quadratic        f3=300      v_y=-a y_c^2     RED +3aH^2/4=0.046875 GREEN 0
    !   G3  3D k-plane          f5=300      v=(1,0,-0.1)     RED v_z = -0.1        GREEN 0
    !   G4  2D corner           f1=f3=300   v=(1,-0.1,0)     RED (1,-0.1)          GREEN (0,0)
    !   G5  partner copy        f3/f4=201   T linear         RED T_g = 287.5       GREEN 362.5
    !   G6  even fit, guard     f3=300      rho 0.4 / 1.0    RED 0.4               GREEN 0.325
    !                                       rho 0.1 / 1.0    0.1 in both states (the guard)
    !   G7  3D corner           f1=f3=f5=300 v=(-.2,-.1,-.1) RED (-.2,-.1,-.1)     GREEN (0,0,0)
    !   G8  300 beside 201      f1=300, f3/f4=201  u(y)      the edge node mirrors the 201 ghost (a control:
    !                                                        green with the linear fill too)
    !
    ! Connected faces (two blocks; the ghost IS the observable, compared with the field at the node):
    !
    !   U8  3D, dx 0.3 | 0.6, 101       T, u linear     RED copy: off by b*dx1/2       GREEN exact (1e-12)
    !   U9  3D, dx 0.3 | 0.3, 101       T quadratic     RED snap off: roundoff         GREEN the copy, bit for bit
    !   U10 2D, dx 0.3 | 0.6, 101       T quadratic     RED in-place: order-dependent  GREEN both block orders equal
    !   U11 2D+3D warped, dx 0.3 | 0.6  T, u linear     RED absolute Newton exit       GREEN exact (1e-12)
    !   G6u 2D, overlap, 102            T quadratic     RED own fill: -2 q h^2         GREEN within q h^2/4
    !   U4  3D, dx 0.3 | 0.6, 101 pass  T, u linear     RED node not moved: 0.15 off   GREEN partner centre, bit for bit
    !       (assembleInterfaceDual: each face ghost node at the partner cell's centre, its link snapped
    !       to that node, weights 1 and 0, and fillGhostPartners hands it the partner's value)
    !
    ! A face of the ring provided by a parent solver (setGhostFace):
    !
    !   U5  3D, face 1 provided         T varying       RED flag ignored: linear fill  GREEN the written ring kept
    !       (edges beside it extrapolated from it, the other faces as without it; on a provided 101 face
    !       the face nodes keep the ring, the edge nodes are interpolated; a non-positive value falls back)
    !
    ! A scalar at a 300 plane is even across it: the ghost is the mirror image of the first row
    ! and the plane takes the value of the fit a + b d^2 through the first two rows, T1 + (T1 - T2)/8
    ! on this uniform grid. G1's T is linear in y, which no field symmetric about the plane is: the
    ! linear fill gives 300 there, the even fit 309.375. G6: rho 0.4 / 1.0 takes the fit, 0.325;
    ! rho 0.1 / 1.0 would take -0.0125, and the guard falls back to the first row's value.
    !
    ! ord2 = .true. must be set before any gasProperties call: without it gasProperties reads
    ! the CELL value and every case samples cell (2,1,1), so G1 reads -0.1 with either fill
    ! and the gate cannot separate them.
    !
    use, intrinsic :: iso_fortran_env, only: real64
    use IGLOO_data_block, only: obj_block, obj_flowblock, obj_bc_cell, fillGhostPartners, buildGhostLinks, &
                                buildInterfaceLinks, vertexClass
    use IGLOO_allocation, only: fill_dual_nodes, assembleInterfaceDual, computeSkewFlag
    use IGLOO_Lib_Mollify, only: cellLink, linkDonors
    use IGLOO_variables,  only: ord2, mesh2D
    use Lib_Equations,    only: sampleGas2D, interp2ndOrder
    implicit none

    real(real64), parameter :: H = 0.25_real64
    integer,      parameter :: NSP = 10             ! rho u v w T mu gamma R k, the gas fraction of material 1
    integer :: nfail
    !> field of the two-block cases: T = fa + fb*x + fc*y + fd*z + fq*x^2, u = 1 + (T - fa)/100
    real(real64) :: fa = 300.0_real64, fb = 0.0_real64, fc = 0.0_real64, fd = 0.0_real64, fq = 0.0_real64

    nfail = 0

    call g1_uniform_inflow
    call g2_quadratic
    call g3_kplane
    call g4_corner2D
    call g5_partner
    call g6_guard
    call g7_corner3D
    call g8_sym_periodic
    call u8_stretched
    call u9_snap
    call u10_two_stage
    call u11_warped(.true.)
    call u11_warped(.false.)
    call g6u_chimera
    call u5_parent_face
    call u4_partner_node

    if (nfail == 0) then
        print '(a)', ''
        print '(a)', '[PASS] test_ghost_bc: the ord2 ghost ring honours 300/301, 201 and the connected faces'
    else
        print '(a)', ''
        print '(a,i0,a)', '[FAIL] test_ghost_bc: ', nfail, ' assertion(s) failed'
        error stop 1
    endif

contains

    !> G1 -- a uniform inflow at a solid plane. The linear fill reproduces the uniform v_y
    !  exactly, so the plane sample is the full -0.1: the crudest form of the defect.
    subroutine g1_uniform_inflow
        type(obj_block)     :: geo
        type(obj_flowblock) :: sol
        real(real64) :: gs(NSP)
        call build2D(geo, sol, 4, 3)
        call tagAll(geo, 400); call tag(geo, 3, 300)
        call setUniform(sol, [1.0_real64, -0.1_real64, 0.0_real64])
        call sol%fillGhostGradient(geo)
        call plane2D(sol, 2, [0.25_real64, 0.0_real64, 0.0_real64], gs)
        call expectLE('G1 v_y at the 300 plane', gs(3), 1.0e-14_real64)
        call expectEq('G1 u   at the 300 plane', gs(2), 1.0_real64,   1.0e-14_real64)
        call expectEq('G1 T   at the 300 plane (even fit of the first two rows)', gs(5), &
                      tprof(1) + (tprof(1) - tprof(2))/8.0_real64, 1.0e-12_real64)
        call freeAll(geo, sol)
    end subroutine g1_uniform_inflow

    !> G2 -- the case that fixes the FORM of the mirror. v_y = -a y^2 is reproduced by neither
    !  fill, and mirroring the linear ghost would leave +a H^2/4 at the plane; mirroring the
    !  interior partner's normal component leaves 0 for any profile.
    subroutine g2_quadratic
        type(obj_block)     :: geo
        type(obj_flowblock) :: sol
        real(real64) :: gs(NSP)
        integer :: j
        call build2D(geo, sol, 4, 3)
        call tagAll(geo, 400); call tag(geo, 3, 300)
        call setUniform(sol, [1.0_real64, 0.0_real64, 0.0_real64])
        do j = 1, sol%Ny
            sol%velocity(2, :, j, 1) = -yc(j)**2                 ! a = 1
        enddo
        call sol%fillGhostGradient(geo)
        call plane2D(sol, 2, [0.25_real64, 0.0_real64, 0.0_real64], gs)
        call expectLE('G2 v_y at the 300 plane (quadratic profile)', gs(3), 1.0e-14_real64)
        call freeAll(geo, sol)
    end subroutine g2_quadratic

    !> G3 -- the same defect on a k-face, which only exists in 3D (both fills skip faces 5/6
    !  when Nz = 1).
    subroutine g3_kplane
        type(obj_block)     :: geo
        type(obj_flowblock) :: sol
        real(real64) :: gs(NSP)
        call build3D(geo, sol, 4, 3, 2)
        call tagAll(geo, 400); call tag(geo, 5, 300)
        call setUniform(sol, [1.0_real64, 0.0_real64, -0.1_real64])
        call sol%fillGhostGradient(geo)
        call plane3D(sol, [2, 2, 1], [0.25_real64, 0.25_real64, 0.0_real64], gs)
        call expectLE('G3 v_z at the 300 k-plane', gs(4), 1.0e-12_real64)
        call expectEq('G3 u   at the 300 k-plane', gs(2), 1.0_real64, 1.0e-12_real64)
        call freeAll(geo, sol)
    end subroutine g3_kplane

    !> G4 -- two solid planes meeting at a corner. The corner ghost is reached by the cascade,
    !  not by the face pass, so it needs the second (edge) mirror pass; without it the corner
    !  dual cell still samples the full interior velocity.
    subroutine g4_corner2D
        type(obj_block)     :: geo
        type(obj_flowblock) :: sol
        real(real64) :: gs(NSP)
        call build2D(geo, sol, 4, 3)
        call tagAll(geo, 400); call tag(geo, 1, 300); call tag(geo, 3, 300)
        call setUniform(sol, [1.0_real64, -0.1_real64, 0.0_real64])
        call sol%fillGhostGradient(geo)
        call plane2D(sol, 1, [0.0_real64, 0.0_real64, 0.0_real64], gs)
        call expectLE('G4 u   at the 2D corner', gs(2), 1.0e-14_real64)
        call expectLE('G4 v_y at the 2D corner', gs(3), 1.0e-14_real64)
        call freeAll(geo, sol)
    end subroutine g4_corner2D

    !> G5 -- 201 partner copy. The ord2 fixtures with 101/201 faces (periodic-2d-ord2*,
    !  two-fam-bc-2blk-*ord2*, swirl-wedge-2blk-ord2-dual) see the partner branch only through
    !  their fields. The ghost itself is the observable here: a partner copy is not a plane
    !  condition and shows up nowhere in a sample at the boundary.
    subroutine g5_partner
        type(obj_block)     :: geo(1)
        type(obj_flowblock) :: sol(1)
        integer :: i
        call build2D(geo(1), sol(1), 4, 3)
        call tagAll(geo(1), 400); call tag(geo(1), 3, 201); call tag(geo(1), 4, 201)
        do i = 1, geo(1)%Nx
            geo(1)%face(3)%cell(i,1)%connection = [1, i, sol(1)%Ny, 1]
            geo(1)%face(4)%cell(i,1)%connection = [1, i, 1,         1]
            geo(1)%face(3)%cell(i,1)%connectionFace = 4
            geo(1)%face(4)%cell(i,1)%connectionFace = 3
        enddo
        call setUniform(sol(1), [1.0_real64, 0.0_real64, 0.0_real64])
        call sol(1)%fillGhostGradient(geo(1))
        call fillGhostPartners(sol, geo)
        call expectEq('G5 T at the 201 ghost row j=0', sol(1)%temperature(2,0,1), &
                      tprof(sol(1)%Ny), 1.0e-12_real64)
        call expectEq('G5 T at the 201 ghost row j=Ny+1', sol(1)%temperature(2,sol(1)%Ny+1,1), &
                      tprof(1), 1.0e-12_real64)
        call freeAll(geo(1), sol(1))
    end subroutine g5_partner

    !> G6 -- the even fit of a scalar and its positivity guard. rho 0.4 / 1.0 on the first two rows:
    !  the plane takes 0.4 + (0.4 - 1.0)/8. rho 0.1 / 1.0: the fit would be negative there, and a
    !  negative density in the sample is worse than a first-order one, so the node falls back to the
    !  plain mirror image and the plane takes the first row's value.
    subroutine g6_guard
        type(obj_block)     :: geo
        type(obj_flowblock) :: sol
        real(real64) :: gs(NSP)
        call build2D(geo, sol, 4, 3)
        call tagAll(geo, 400); call tag(geo, 3, 300)
        call setUniform(sol, [1.0_real64, 0.0_real64, 0.0_real64])
        sol%density(1,:,1,1) = 0.4_real64
        sol%density(1,:,2,1) = 1.0_real64
        call sol%fillGhostGradient(geo)
        call plane2D(sol, 2, [0.25_real64, 0.0_real64, 0.0_real64], gs)
        call expectEq('G6 rho at the 300 plane (even fit of 0.4 and 1.0)', gs(1), &
                      0.325_real64, 1.0e-12_real64)
        sol%density(1,:,1,1) = 0.1_real64
        call sol%fillGhostGradient(geo)
        call plane2D(sol, 2, [0.25_real64, 0.0_real64, 0.0_real64], gs)
        call expectEq('G6 rho at the 300 plane (fit not positive: guard -> the first row)', gs(1), &
                      0.1_real64, 1.0e-12_real64)
        call freeAll(geo, sol)
    end subroutine g6_guard

    !> G7 -- three solid planes at a 3D corner. The corner ghost is cascaded from the edge
    !  ghosts, so it is correct only if the edge pass ran before the corner pass; the three
    !  orthogonal mirrors then commute and every component of the 8-node average cancels.
    subroutine g7_corner3D
        type(obj_block)     :: geo
        type(obj_flowblock) :: sol
        real(real64) :: gs(NSP)
        call build3D(geo, sol, 4, 3, 2)
        call tagAll(geo, 400)
        call tag(geo, 1, 300); call tag(geo, 3, 300); call tag(geo, 5, 300)
        call setUniform(sol, [-0.2_real64, -0.1_real64, -0.1_real64])
        call sol%fillGhostGradient(geo)
        call plane3D(sol, [1, 1, 1], [0.0_real64, 0.0_real64, 0.0_real64], gs)
        call expectLE('G7 u   at the 3D corner', gs(2), 1.0e-12_real64)
        call expectLE('G7 v_y at the 3D corner', gs(3), 1.0e-12_real64)
        call expectLE('G7 v_z at the 3D corner', gs(4), 1.0e-12_real64)
        call freeAll(geo, sol)
    end subroutine g7_corner3D

    !> G8 -- a symmetry plane (face 1, x = 0) beside a translational periodic pair (faces 3 and 4). The ring node
    !  behind both is the mirror image, in the plane, of the periodic ghost beside it -- not of an interior cell, and
    !  not an extrapolation along the ring: it must follow the partner value written by fillGhostPartners. u varies
    !  with y, so the periodic ghost row (the partner row's u) differs from the first interior row's.
    subroutine g8_sym_periodic
        type(obj_block)     :: geo(1)
        type(obj_flowblock) :: sol(1)
        real(real64) :: gs(NSP), up(3)
        integer :: i, j, ny
        call build2D(geo(1), sol(1), 4, 3)
        ny = sol(1)%Ny
        call tagAll(geo(1), 400); call tag(geo(1), 1, 300); call tag(geo(1), 3, 201); call tag(geo(1), 4, 201)
        do i = 1, geo(1)%Nx
            geo(1)%face(3)%cell(i,1)%connection = [1, i, ny, 1]
            geo(1)%face(4)%cell(i,1)%connection = [1, i, 1,  1]
            geo(1)%face(3)%cell(i,1)%connectionFace = 4
            geo(1)%face(4)%cell(i,1)%connectionFace = 3
        enddo
        call setUniform(sol(1), [0.0_real64, -0.1_real64, 0.0_real64])
        do j = 1, ny
            up(j) = 0.5_real64 + 0.1_real64*j
            sol(1)%velocity(1, 1:sol(1)%Nx, j, 1) = up(j)
        enddo
        call sol(1)%fillGhostGradient(geo(1))
        call fillGhostPartners(sol, geo)
        call expectEq('G8 periodic ghost row j=0 holds the partner row: u', sol(1)%velocity(1,1,0,1), up(ny), 1.0e-12_real64)
        call expectEq('G8 edge node (0,0): u = minus the periodic ghost u', sol(1)%velocity(1,0,0,1), -up(ny), 1.0e-12_real64)
        call expectEq('G8 edge node (0,0): v_y = the periodic ghost v_y', sol(1)%velocity(2,0,0,1), -0.1_real64, 1.0e-12_real64)
        call expectEq('G8 edge node (0,0): T = the periodic ghost T', sol(1)%temperature(0,0,1), tprof(ny), 1.0e-12_real64)
        call expectEq('G8 edge node (0,Ny+1): u = minus the periodic ghost u', sol(1)%velocity(1,0,ny+1,1), -up(1), &
                      1.0e-12_real64)
        call expectEq('G8 edge node (0,Ny+1): T = the periodic ghost T', sol(1)%temperature(0,ny+1,1), tprof(1), &
                      1.0e-12_real64)
        call plane2D(sol(1), 1, [0.0_real64, 0.0_real64, 0.0_real64], gs)
        call expectLE('G8 u at the corner of the 300 plane and the 201 face', gs(2), 1.0e-14_real64)
        call expectEq('G8 v_y there', gs(3), -0.1_real64, 1.0e-14_real64)
        call expectEq('G8 T there = mean of the two periodic rows', gs(5), 0.5_real64*(tprof(ny) + tprof(1)), 1.0e-12_real64)
        call plane2D(sol(1), 1, [0.0_real64, 0.4_real64*H, 0.0_real64], gs)
        call expectLE('G8 u on the 300 plane inside the corner dual cell', gs(2), 1.0e-14_real64)
        call freeAll(geo(1), sol(1))
    end subroutine g8_sym_periodic


    !> U8 -- a 101 face between cells of 0.3 and 0.6 along x, linear field: every ghost node of
    !  the interface plane (edges and corners too) holds the field at the node -- block 2's from
    !  block 1's interior, block 1's through block 2's own linear fill.
    subroutine u8_stretched
        type(obj_block)     :: geo(2)
        type(obj_flowblock) :: sol(2)
        real(real64) :: eT(2), eU(2)
        fa = 300.0_real64; fb = 100.0_real64; fc = 40.0_real64; fd = 20.0_real64; fq = 0.0_real64
        call buildPair(geo, sol, 4, 0.3_real64, 3, 0.6_real64, 3, 2, 0.0_real64, .false.)
        call fillPair(geo, sol)
        call planeErr(sol(1), sol(1)%Nx+1, eT(1), eU(1))
        call planeErr(sol(2), 0,           eT(2), eU(2))
        call expectLE('U8 T at the fine block''s interface ghosts, |err|/T', eT(1)/fa, 1.0e-12_real64)
        call expectLE('U8 T at the coarse block''s interface ghosts, |err|/T', eT(2)/fa, 1.0e-12_real64)
        call expectLE('U8 u at the interface ghosts of both blocks, |err|', maxval(eU), 1.0e-12_real64)
    end subroutine u8_stretched

    !> U9 -- the uniform pair (0.3 | 0.3): every face ghost lies on the partner's centre to
    !  roundoff (the distance is printed); the weights snap to it, so the ghost is the partner's
    !  value bit for bit.
    subroutine u9_snap
        type(obj_block)     :: geo(2)
        type(obj_flowblock) :: sol(2)
        real(real64) :: dmax, h
        integer :: j, k, nx, ndiff
        fa = 300.0_real64; fb = 1000.0_real64; fc = 0.0_real64; fd = 0.0_real64; fq = 2000.0_real64
        call buildPair(geo, sol, 4, 0.3_real64, 4, 0.3_real64, 3, 2, 0.0_real64, .false.)
        call fillPair(geo, sol)
        nx = sol(1)%Nx
        h = norm2(sol(2)%node(:,1,1,1) - sol(2)%node(:,0,0,0))
        dmax = 0.0_real64; ndiff = 0
        do k = 1, sol(1)%Nz; do j = 1, sol(1)%Ny
            dmax = max(dmax, norm2(sol(1)%node(:,nx+1,j,k) - sol(2)%node(:,1,j,k))/h, &
                             norm2(sol(2)%node(:,0,j,k)    - sol(1)%node(:,nx,j,k))/h)
            if (sol(1)%temperature(nx+1,j,k) /= sol(2)%temperature(1,j,k)) ndiff = ndiff + 1
            if (sol(2)%temperature(0,j,k)    /= sol(1)%temperature(nx,j,k)) ndiff = ndiff + 1
            if (any(sol(1)%velocity(:,nx+1,j,k) /= sol(2)%velocity(:,1,j,k))) ndiff = ndiff + 1
            if (any(sol(2)%velocity(:,0,j,k)    /= sol(1)%velocity(:,nx,j,k))) ndiff = ndiff + 1
        enddo; enddo
        print '(a,es10.3)', '  [..] U9 face ghost to partner centre, max distance / dual diagonal = ', dmax
        call expectLE('U9 face ghosts differing from the partner value (T, u)', real(ndiff, real64), 0.0_real64)
    end subroutine u9_snap

    !> U10 -- the two-stage rule on a quadratic field (q h^2 = 1 K, g h = 50 K, h = 0.3): block
    !  1's ghost is evaluated on block 2's stage-1 ring, so both block orders give the same ring.
    subroutine u10_two_stage
        type(obj_block)     :: geoA(2), geoB(2)
        type(obj_flowblock) :: solA(2), solB(2)
        real(real64) :: dfine, dcoarse, x1, x2, want, efine, ecoarse, q
        integer :: j, nf
        q = 1.0_real64/0.09_real64
        fa = 300.0_real64; fb = 50.0_real64/0.3_real64; fc = 0.0_real64; fd = 0.0_real64; fq = q
        call buildPair(geoA, solA, 4, 0.3_real64, 3, 0.6_real64, 3, 1, 0.0_real64, .true.)
        call fillPair(geoA, solA)
        call buildPair(geoB, solB, 4, 0.3_real64, 3, 0.6_real64, 3, 1, 0.0_real64, .true., swap=.true.)
        call fillPair(geoB, solB)
        nf = solA(1)%Nx
        dfine = 0.0_real64; dcoarse = 0.0_real64; efine = 0.0_real64; ecoarse = 0.0_real64
        do j = 1, solA(1)%Ny
            dfine   = max(dfine,   abs(solA(1)%temperature(nf+1,j,1) - solB(2)%temperature(nf+1,j,1)))
            dcoarse = max(dcoarse, abs(solA(2)%temperature(0,j,1)    - solB(1)%temperature(0,j,1)))
            x1 = geoA(2)%center(1,1,j,1); x2 = geoA(2)%center(1,2,j,1)
            want = 1.25_real64*fieldT([x1, 0.0_real64, 0.0_real64]) - 0.25_real64*fieldT([x2, 0.0_real64, 0.0_real64])
            efine = max(efine, abs(solA(1)%temperature(nf+1,j,1) - want))
            ecoarse = max(ecoarse, abs(solA(2)%temperature(0,j,1) - fieldT(solA(2)%node(:,0,j,1))))
        enddo
        print '(a,f9.5,a)', '  [..] U10 fine ghost minus the field at the node: ', &
            solA(1)%temperature(nf+1,1,1) - fieldT(solA(1)%node(:,nf+1,1,1)), ' K'
        call expectLE('U10 fine ghost, block orders 1-2 vs 2-1, |diff|', dfine, 0.0_real64)
        call expectLE('U10 coarse ghost, block orders 1-2 vs 2-1, |diff|', dcoarse, 0.0_real64)
        call expectLE('U10 fine ghost vs 1.25 T(x1) - 0.25 T(x2) of the stage-1 ring, |err|/T', &
                      efine/fa, 1.0e-12_real64)
        call expectLE('U10 coarse ghost vs the field, |err|/(q h^2/4)', ecoarse/(0.25_real64*q*0.09_real64), &
                      1.0_real64 + 1.0e-9_real64)
    end subroutine u10_two_stage

    !> U11 -- the Newton weights: cells of 0.3 | 0.6 along x warped by x(1 + 0.8 y), y(1 + 0.8 x)
    !  (no cell is a parallelogram), linear field: every interface ghost holds the field at the node.
    subroutine u11_warped(planar)
        logical, intent(in) :: planar
        type(obj_block)     :: geo(2)
        type(obj_flowblock) :: sol(2)
        real(real64) :: eT(2), eU(2)
        character(2) :: tag
        fa = 300.0_real64; fb = 100.0_real64; fc = 40.0_real64; fd = 0.0_real64; fq = 0.0_real64
        tag = merge('2D', '3D', planar)
        call buildPair(geo, sol, 4, 0.3_real64, 3, 0.6_real64, 3, merge(1, 2, planar), 0.8_real64, planar)
        call fillPair(geo, sol)
        call planeErr(sol(1), sol(1)%Nx+1, eT(1), eU(1))
        call planeErr(sol(2), 0,           eT(2), eU(2))
        call expectLE('U11 '//tag//' T at the interface ghosts of both blocks, |err|/T', maxval(eT)/fa, 1.0e-12_real64)
        call expectLE('U11 '//tag//' u at the interface ghosts of both blocks, |err|', maxval(eU), 1.0e-12_real64)
    end subroutine u11_warped

    !> G6u -- 102 faces of two overlapping blocks (block 2 shifted by half a cell), quadratic field
    !  (q h^2 = 1 K): each ghost is interpolated between two centres of the other block, within
    !  q h^2/4 of the field; block 1's own linear fill would be off by 2 q h^2. Then the donor
    !  lists pointed at a far cell: the same ring, every 102 node counted as away from its donors.
    subroutine g6u_chimera
        type(obj_block)     :: geo(2)
        type(obj_flowblock) :: sol(2)
        real(real64) :: q, e(2), eU(2), t1(0:4), t2(0:4)
        integer :: nin, nmiss, nfar, j
        q = 1.0_real64/0.09_real64
        fa = 300.0_real64; fb = 50.0_real64/0.3_real64; fc = 0.0_real64; fd = 0.0_real64; fq = q
        call buildOverlap(geo, sol)
        call fillPair(geo, sol)
        call planeErr(sol(1), sol(1)%Nx+1, e(1), eU(1))
        call planeErr(sol(2), 0,           e(2), eU(2))
        call expectLE('G6u 102 ghosts of block 1 vs the field, |err|/(q h^2/4)', e(1)/(0.25_real64*q*0.09_real64), &
                      1.0_real64 + 1.0e-9_real64)
        call expectLE('G6u 102 ghosts of block 2 vs the field, |err|/(q h^2/4)', e(2)/(0.25_real64*q*0.09_real64), &
                      1.0_real64 + 1.0e-9_real64)
        t1 = sol(1)%temperature(sol(1)%Nx+1, 0:4, 1)
        call freePair(geo, sol)
        call buildOverlap(geo, sol)
        do j = 1, geo(1)%Ny
            geo(1)%face(2)%cell(j,1)%chimDonor(:,2) = geo(2)%Nx
        enddo
        call buildGhostLinks(sol, geo, nin, nmiss, nfar)
        call fillPair(geo, sol)
        t2 = sol(1)%temperature(sol(1)%Nx+1, 0:4, 1)
        call expectLE('G6u donors listed far away: ghosts of block 1 changed, max |diff|', maxval(abs(t1 - t2)), &
                      0.0_real64)
        call expectEq('G6u donors listed far away: block 1''s face-2 nodes counted away from their donors', &
                      real(nfar, real64), real(geo(1)%Ny + 2, real64), 0.0_real64)
    end subroutine g6u_chimera


      !> U5 -- a face of the ring provided by a parent (setGhostFace), here a 300 face: the fill keeps
    !  it (no linear fill, no mirror), the edge ghosts beside it are extrapolated from it, every
    !  other ghost is what the block without the provided face gets; on a provided 101 face the face
    !  nodes keep the ring while the edge nodes are interpolated from the other block; a
    !  non-positive provided value falls back to the interior cell's.
    subroutine u5_parent_face
        type(obj_block)     :: geoA, geoB, geo(2)
        type(obj_flowblock) :: solA, solB, sol(2)
        real(real64), allocatable :: rho(:,:,:), vel(:,:,:), t(:,:), one(:,:)
        real(real64) :: e1, e2, eT, eU
        integer :: i, j, k, ny, nz, ndiff
        fa = 300.0_real64; fb = 100.0_real64; fc = 40.0_real64; fd = 20.0_real64; fq = 0.0_real64
        call build3D(geoA, solA, 4, 3, 2); call tagAll(geoA, 400); call tag(geoA, 1, 300); call setField(geoA, solA)
        call build3D(geoB, solB, 4, 3, 2); call tagAll(geoB, 400); call tag(geoB, 1, 300); call setField(geoB, solB)
        ny = solA%Ny; nz = solA%Nz
        allocate(rho(1, ny, nz), vel(3, ny, nz), t(ny, nz), one(ny, nz))
        rho = 2.0_real64; one = 1.0_real64
        vel(1,:,:) = 3.0_real64; vel(2,:,:) = 0.5_real64; vel(3,:,:) = 0.0_real64
        do k = 1, nz; do j = 1, ny
            t(j,k) = 450.0_real64 + 10.0_real64*j + 5.0_real64*k
        enddo; enddo
        call solA%setGhostFace(1, rho, vel, t, 1.8e-5_real64*one, 0.026_real64*one, 1.4_real64*one, 287.0_real64*one)
        call solA%fillGhostGradient(geoA)
        call solB%fillGhostGradient(geoB)
        e1 = max(maxval(abs(solA%temperature(0,1:ny,1:nz) - t)), maxval(abs(solA%velocity(:,0,1:ny,1:nz) - vel)), &
                 maxval(abs(solA%density(:,0,1:ny,1:nz) - rho)))
        call expectLE('U5 the provided face keeps the written ring, max |diff|', e1, 0.0_real64)
        e2 = 0.0_real64
        do k = 1, nz
            e2 = max(e2, abs(solA%temperature(0,0,k) - (2.0_real64*t(1,k) - t(2,k))), &
                         abs(solA%temperature(0,ny+1,k) - (2.0_real64*t(ny,k) - t(ny-1,k))))
        enddo
        do j = 1, ny
            e2 = max(e2, abs(solA%temperature(0,j,0) - (2.0_real64*t(j,1) - t(j,2))), &
                         abs(solA%temperature(0,j,nz+1) - (2.0_real64*t(j,nz) - t(j,nz-1))))
        enddo
        call expectLE('U5 edge ghosts beside it extrapolated from the written ring, max |diff|', e2, 1.0e-12_real64)
        ndiff = 0
        do k = 0, nz+1; do j = 0, ny+1; do i = 1, solA%Nx+1
            if (i <= solA%Nx .and. j >= 1 .and. j <= ny .and. k >= 1 .and. k <= nz) cycle
            if (solA%temperature(i,j,k) /= solB%temperature(i,j,k)) ndiff = ndiff + 1
            if (any(solA%velocity(:,i,j,k) /= solB%velocity(:,i,j,k))) ndiff = ndiff + 1
        enddo; enddo; enddo
        call expectLE('U5 ghosts off face 1 differing from the block without it (T, u)', real(ndiff, real64), 0.0_real64)
        t(2,1) = -1.0_real64
        call solB%setGhostFace(1, rho, vel, t, 1.8e-5_real64*one, 0.026_real64*one, 1.4_real64*one, 287.0_real64*one)
        call solB%fillGhostGradient(geoB)
        call expectEq('U5 a non-positive provided T falls back to the interior cell''s', solB%temperature(0,2,1), &
                      solB%temperature(1,2,1), 0.0_real64)
        call buildPair(geo, sol, 4, 0.3_real64, 3, 0.6_real64, 3, 2, 0.0_real64, .false.)
        t = 777.0_real64
        call sol(1)%setGhostFace(2, rho, vel, t, 1.8e-5_real64*one, 0.026_real64*one, 1.4_real64*one, 287.0_real64*one)
        call fillPair(geo, sol)
        e1 = maxval(abs(sol(1)%temperature(sol(1)%Nx+1, 1:ny, 1:nz) - 777.0_real64))
        call expectLE('U5 a provided 101 face: the face nodes keep the written ring, max |diff|', e1, 0.0_real64)
        eT = 0.0_real64; eU = 0.0_real64
        do k = 0, nz+1; do j = 0, ny+1
            if (j >= 1 .and. j <= ny .and. k >= 1 .and. k <= nz) cycle
            eT = max(eT, abs(sol(1)%temperature(sol(1)%Nx+1,j,k) - fieldT(sol(1)%node(:,sol(1)%Nx+1,j,k))))
            eU = max(eU, abs(sol(1)%velocity(1,sol(1)%Nx+1,j,k) - fieldU(sol(1)%node(:,sol(1)%Nx+1,j,k))))
        enddo; enddo
        call expectLE('U5 a provided 101 face: its edge nodes still interpolated, T |err|/T', eT/fa, 1.0e-12_real64)
        call expectLE('U5 a provided 101 face: its edge nodes still interpolated, u |err|', eU, 1.0e-12_real64)
    end subroutine u5_parent_face

    !> U4 -- the 101 pass on the 0.3 | 0.6 pair (setup order of setup_static): every face ghost node
    !  of the interface is the partner cell's centre bit for bit, its link snaps to that dual node
    !  (one weight 1, the rest 0) and the ghost holds the partner's value bit for bit.
    subroutine u4_partner_node
        type(obj_block)     :: geo(2)
        type(obj_flowblock) :: sol(2)
        type(cellLink), allocatable    :: links(:)
        type(linkDonors)               :: donors
        type(vertexClass), allocatable :: classes(:)
        real(real64) :: dmax
        integer :: b, j, k, l, nx, nmoved, nin, nmiss, npos, nface, nsnap, nval
        fa = 300.0_real64; fb = 100.0_real64; fc = 40.0_real64; fd = 20.0_real64; fq = 0.0_real64
        call buildPair(geo, sol, 4, 0.3_real64, 3, 0.6_real64, 3, 2, 0.0_real64, .false.)
        do b = 1, 2
            call geo(b)%precomputeDualWeights
            call geo(b)%precomputeMetric
            call computeSkewFlag(sol(b), .false.)
            call sol(b)%precomputeDualMetric(.false., geo(b))
            call geo(b)%computeBBox
            call sol(b)%computeBBox
        enddo
        call buildInterfaceLinks(geo, links, donors)
        call assembleInterfaceDual(geo, sol, links, classes, nmoved)
        call buildGhostLinks(sol, geo, nin, nmiss)
        call fillPair(geo, sol)
        nx = sol(1)%Nx
        dmax = 0.0_real64; npos = 0; nval = 0
        do k = 1, sol(1)%Nz; do j = 1, sol(1)%Ny
            dmax = max(dmax, norm2(sol(1)%node(:,nx+1,j,k) - geo(2)%center(:,1,j,k)), &
                             norm2(sol(2)%node(:,0,j,k)    - geo(1)%center(:,nx,j,k)))
            if (any(sol(1)%node(:,nx+1,j,k) /= geo(2)%center(:,1,j,k)))  npos = npos + 1
            if (any(sol(2)%node(:,0,j,k)    /= geo(1)%center(:,nx,j,k))) npos = npos + 1
            if (sol(1)%temperature(nx+1,j,k) /= sol(2)%temperature(1,j,k)) nval = nval + 1
            if (sol(2)%temperature(0,j,k)    /= sol(1)%temperature(nx,j,k)) nval = nval + 1
            if (any(sol(1)%velocity(:,nx+1,j,k) /= sol(2)%velocity(:,1,j,k))) nval = nval + 1
            if (any(sol(2)%velocity(:,0,j,k)    /= sol(1)%velocity(:,nx,j,k))) nval = nval + 1
        enddo; enddo
        nface = 0; nsnap = 0
        do b = 1, 2
            do l = 1, size(sol(b)%glink)
                if (sol(b)%glink(l)%edge) cycle
                nface = nface + 1
                if (count(sol(b)%glink(l)%w == 1.0_real64) /= 1 .or. count(sol(b)%glink(l)%w == 0.0_real64) /= 7) &
                    nsnap = nsnap + 1
            enddo
        enddo
        print '(a,es10.3)', '  [..] U4 face ghost node to partner centre, max distance = ', dmax
        call expectEq('U4 face ghost nodes placed by the pass', real(nmoved, real64), &
                      real(2*sol(1)%Ny*sol(1)%Nz, real64), 0.0_real64)
        call expectLE('U4 face ghost nodes off the partner centre', real(npos, real64), 0.0_real64)
        call expectEq('U4 face ghost links', real(nface, real64), real(2*sol(1)%Ny*sol(1)%Nz, real64), 0.0_real64)
        call expectLE('U4 face ghost links not snapped to one node', real(nsnap, real64), 0.0_real64)
        call expectLE('U4 face ghosts differing from the partner value (T, u)', real(nval, real64), 0.0_real64)
        call freePair(geo, sol)
    end subroutine u4_partner_node


  ! ------------------------------------------------------------------ fixture

    !> y of geo cell row j, and the linear temperature profile on it.
    pure function yc(j) result(y)
        integer, intent(in) :: j
        real(real64) :: y
        y = (real(j,real64) - 0.5_real64)*H
    end function yc

    pure function tprof(j) result(t)
        integer, intent(in) :: j
        real(real64) :: t
        t = 300.0_real64 + 100.0_real64*yc(j)
    end function tprof

    !> 2D fixture: uniform Cartesian geo block through the production geometry path, its dual
    !  node ring through fill_dual_nodes, and a gas block with the ghost ring allocated.
    subroutine build2D(geo, sol, nx, ny)
        type(obj_block),     intent(out) :: geo
        type(obj_flowblock), intent(out) :: sol
        integer,             intent(in)  :: nx, ny
        ord2 = .true.; mesh2D = .true.
        call buildGeo(geo, nx, ny, 1)
        sol%Nx = nx; sol%Ny = ny; sol%Nz = 1
        allocate(sol%node(3, 0:nx+1, 0:ny+1, 1:1))
        call sol%allocate(1, nx, ny, 1, .true.)
        call fill_dual_nodes(sol, geo, .true.)
    end subroutine build2D

    subroutine build3D(geo, sol, nx, ny, nz)
        type(obj_block),     intent(out) :: geo
        type(obj_flowblock), intent(out) :: sol
        integer,             intent(in)  :: nx, ny, nz
        ord2 = .true.; mesh2D = .false.
        call buildGeo(geo, nx, ny, nz)
        sol%Nx = nx; sol%Ny = ny; sol%Nz = nz
        allocate(sol%node(3, 0:nx+1, 0:ny+1, 0:nz+1))
        call sol%allocate(1, nx, ny, nz, .true.)
        call fill_dual_nodes(sol, geo, .false.)
    end subroutine build3D

    subroutine buildGeo(blk, nx, ny, nz)
        type(obj_block), intent(out) :: blk
        integer,         intent(in)  :: nx, ny, nz
        integer :: i, j, k
        blk%Nx = nx; blk%Ny = ny; blk%Nz = nz
        allocate(blk%node(3, 0:nx, 0:ny, 0:nz))
        do k = 0, nz; do j = 0, ny; do i = 0, nx
            blk%node(:, i, j, k) = [i*H, j*H, k*H]
        enddo; enddo; enddo
        allocate(blk%center(3, 1:nx, 1:ny, 1:nz))
        call blk%compute_geometry                 ! allocates face(f)%cell, fills centre + normal
    end subroutine buildGeo

    !> Every face cell tagged with code.
    subroutine tagAll(geo, code)
        type(obj_block), intent(inout) :: geo
        integer,         intent(in)    :: code
        integer :: f
        do f = 1, 6
            geo%face(f)%cell(:,:)%bcdef = code
        enddo
    end subroutine tagAll

    subroutine tag(geo, f, code)
        type(obj_block), intent(inout) :: geo
        integer,         intent(in)    :: f, code
        geo%face(f)%cell(:,:)%bcdef = code
    end subroutine tag

    !> Uniform gas with the G1 scalar set and a linear T profile in y.
    subroutine setUniform(sol, v)
        type(obj_flowblock), intent(inout) :: sol
        real(real64),        intent(in)    :: v(3)
        integer :: j
        sol%density  = 1.2_real64
        sol%velocity(1,:,:,:) = v(1)
        sol%velocity(2,:,:,:) = v(2)
        sol%velocity(3,:,:,:) = v(3)
        sol%mil = 1.8e-5_real64
        sol%kl  = 0.026_real64
        sol%gam = 1.4_real64
        sol%R   = 287.0_real64
        sol%temperature = 300.0_real64
        do j = 1, sol%Ny
            sol%temperature(:, j, :) = tprof(j)
        enddo
    end subroutine setUniform

    !> Gas sampled at p inside dual cell (i,1,1), through the production 2D path.
    subroutine plane2D(sol, i, p, gs)
        type(obj_flowblock), intent(in)  :: sol
        integer,             intent(in)  :: i
        real(real64),        intent(in)  :: p(3)
        real(real64),        intent(out) :: gs(NSP)
        real(real64) :: gn(NSP,4), vert(3,4)
        call sol%gasProperties(gn, [i, 1, 1], 1)
        call sol%getVertices([i, 1, 1], vert, .true.)
        call sampleGas2D(vert, gn, p, NSP, gs)
    end subroutine plane2D

    !> Gas sampled at p inside dual cell si, through the production 3D path.
    subroutine plane3D(sol, si, p, gs)
        type(obj_flowblock), intent(in)  :: sol
        integer,             intent(in)  :: si(3)
        real(real64),        intent(in)  :: p(3)
        real(real64),        intent(out) :: gs(NSP)
        real(real64) :: gn(NSP,8), vert(3,8), xi(3)
        call sol%gasProperties(gn, si, 1)
        call sol%getVertices(si, vert, .false.)
        xi = 0.5_real64
        call interp2ndOrder(vert, gn, p, NSP, xi, gs)
    end subroutine plane3D

    subroutine freeAll(geo, sol)
        type(obj_block),     intent(inout) :: geo
        type(obj_flowblock), intent(inout) :: sol
        call geo%freeBlock
        call sol%freeBlock
    end subroutine freeAll

    pure function fieldT(p) result(t)
        real(real64), intent(in) :: p(3)
        real(real64) :: t
        t = fa + fb*p(1) + fc*p(2) + fd*p(3) + fq*p(1)**2
    end function fieldT

    pure function fieldU(p) result(u)
        real(real64), intent(in) :: p(3)
        real(real64) :: u
        u = 1.0_real64 + (fieldT(p) - fa)/100.0_real64
    end function fieldU

    !> A block on the node lines xn, yn, zn, x scaled by (1 + alpha*y) and y by (1 + alpha*x)
    !  (alpha = 0: a box; else every cell a non-parallelogram bilinear image of the index cube);
    !  planar = one layer (mesh2D). Every face tagged 400.
    subroutine buildLines(geo, sol, xn, yn, zn, alpha, planar)
        type(obj_block),     intent(out) :: geo
        type(obj_flowblock), intent(out) :: sol
        real(real64),        intent(in)  :: xn(0:), yn(0:), zn(0:), alpha
        logical,             intent(in)  :: planar
        integer :: i, j, k, nx, ny, nz
        nx = size(xn) - 1; ny = size(yn) - 1; nz = size(zn) - 1
        ord2 = .true.; mesh2D = planar
        geo%Nx = nx; geo%Ny = ny; geo%Nz = nz
        allocate(geo%node(3, 0:nx, 0:ny, 0:nz))
        do k = 0, nz; do j = 0, ny; do i = 0, nx
            geo%node(:, i, j, k) = [xn(i)*(1.0_real64 + alpha*yn(j)), yn(j)*(1.0_real64 + alpha*xn(i)), zn(k)]
        enddo; enddo; enddo
        allocate(geo%center(3, 1:nx, 1:ny, 1:nz))
        call geo%compute_geometry
        sol%Nx = nx; sol%Ny = ny; sol%Nz = nz
        if (planar) then
            allocate(sol%node(3, 0:nx+1, 0:ny+1, 1:1))
        else
            allocate(sol%node(3, 0:nx+1, 0:ny+1, 0:nz+1))
        endif
        call sol%allocate(1, nx, ny, nz, .true.)
        call fill_dual_nodes(sol, geo, planar)
        call tagAll(geo, 400)
    end subroutine buildLines

    !> Two blocks along x, nx1 cells of dx1 then nx2 of dx2, joined by a 101 face (block 1's face 2,
    !  block 2's face 1); swap puts the second block first in the arrays. The field at the centres.
    subroutine buildPair(geo, sol, nx1, dx1, nx2, dx2, ny, nz, alpha, planar, swap)
        type(obj_block),     intent(out) :: geo(2)
        type(obj_flowblock), intent(out) :: sol(2)
        integer,             intent(in)  :: nx1, nx2, ny, nz
        real(real64),        intent(in)  :: dx1, dx2, alpha
        logical,             intent(in)  :: planar
        logical, optional,   intent(in)  :: swap
        real(real64) :: x1(0:nx1), x2(0:nx2), yn(0:ny), zn(0:nz)
        integer :: i, a, b
        x1 = [(i*dx1, i = 0, nx1)]
        x2 = [(x1(nx1) + i*dx2, i = 0, nx2)]
        yn = [(i*H, i = 0, ny)]
        zn = [(i*H, i = 0, nz)]
        a = 1; b = 2
        if (present(swap)) then
            if (swap) then; a = 2; b = 1; endif
        endif
        call buildLines(geo(a), sol(a), x1, yn, zn, alpha, planar)
        call buildLines(geo(b), sol(b), x2, yn, zn, alpha, planar)
        call link101(geo, a, b)
        call setField(geo(1), sol(1)); call setField(geo(2), sol(2))
    end subroutine buildPair

    !> Block a's face 2 joined to block b's face 1, cell for cell.
    subroutine link101(geo, a, b)
        type(obj_block), intent(inout) :: geo(:)
        integer,         intent(in)    :: a, b
        integer :: j, k
        do k = 1, geo(a)%Nz; do j = 1, geo(a)%Ny
            geo(a)%face(2)%cell(j,k)%bcdef = 101
            geo(a)%face(2)%cell(j,k)%connection = [b, 1, j, k]
            geo(a)%face(2)%cell(j,k)%connectionFace = 1
            geo(a)%face(2)%cell(j,k)%orient = [1, 0, 0, 1]
            geo(b)%face(1)%cell(j,k)%bcdef = 101
            geo(b)%face(1)%cell(j,k)%connection = [a, geo(a)%Nx, j, k]
            geo(b)%face(1)%cell(j,k)%connectionFace = 2
            geo(b)%face(1)%cell(j,k)%orient = [1, 0, 0, 1]
        enddo; enddo
    end subroutine link101

    !> Two one-layer blocks of 6 cells of 0.3 along x overlapping by 1.5 cells (block 2 from x = 1.35),
    !  joined by 102 faces whose layer-1 donors are the two cells of the other block across the
    !  receiver's ghost cell, weight 1/2 each.
    subroutine buildOverlap(geo, sol)
        type(obj_block),     intent(out) :: geo(2)
        type(obj_flowblock), intent(out) :: sol(2)
        real(real64) :: x1(0:6), x2(0:6), yn(0:3), zn(0:1)
        integer :: i, j
        x1 = [(i*0.3_real64, i = 0, 6)]
        x2 = [(1.35_real64 + i*0.3_real64, i = 0, 6)]
        yn = [(i*H, i = 0, 3)]
        zn = [0.0_real64, H]
        call buildLines(geo(1), sol(1), x1, yn, zn, 0.0_real64, .true.)
        call buildLines(geo(2), sol(2), x2, yn, zn, 0.0_real64, .true.)
        do j = 1, 3
            call chimera(geo(1)%face(2)%cell(j,1), 2, [2, 3], j)
            call chimera(geo(2)%face(1)%cell(j,1), 1, [4, 5], j)
        enddo
        call setField(geo(1), sol(1)); call setField(geo(2), sol(2))
    end subroutine buildOverlap

    subroutine chimera(cell, db, di, j)
        type(obj_bc_cell), intent(inout) :: cell
        integer,           intent(in)    :: db, di(2), j
        cell%bcdef = 102
        cell%chimN = [2, 0]
        allocate(cell%chimDonor(2, 4), cell%chimW(2))
        cell%chimDonor(1,:) = [db, di(1), j, 1]
        cell%chimDonor(2,:) = [db, di(2), j, 1]
        cell%chimW = 0.5_real64
    end subroutine chimera

    !> Uniform gas but T and u: the field at the geo cell centres.
    subroutine setField(geo, sol)
        type(obj_block),     intent(in)    :: geo
        type(obj_flowblock), intent(inout) :: sol
        integer :: i, j, k
        sol%density = 1.2_real64; sol%mil = 1.8e-5_real64; sol%kl = 0.026_real64
        sol%gam = 1.4_real64; sol%R = 287.0_real64
        sol%velocity = 0.0_real64; sol%temperature = 0.0_real64
        do k = 1, sol%Nz; do j = 1, sol%Ny; do i = 1, sol%Nx
            sol%temperature(i,j,k) = fieldT(geo%center(:,i,j,k))
            sol%velocity(1,i,j,k)  = fieldU(geo%center(:,i,j,k))
        enddo; enddo; enddo
    end subroutine setField

    !> Stage 1 on both blocks, then the connected-face override.
    subroutine fillPair(geo, sol)
        type(obj_block),     intent(in)    :: geo(2)
        type(obj_flowblock), intent(inout) :: sol(2)
        call sol(1)%fillGhostGradient(geo(1))
        call sol(2)%fillGhostGradient(geo(2))
        call fillGhostPartners(sol, geo)
    end subroutine fillPair

    !> Worst |ghost - field at the node| over the ghost plane i = gi (edges and corners included).
    subroutine planeErr(sol, gi, eT, eU)
        type(obj_flowblock), intent(in)  :: sol
        integer,             intent(in)  :: gi
        real(real64),        intent(out) :: eT, eU
        integer :: j, k, k0, k1
        k0 = merge(1, 0, mesh2D); k1 = merge(1, sol%Nz + 1, mesh2D)
        eT = 0.0_real64; eU = 0.0_real64
        do k = k0, k1; do j = 0, sol%Ny + 1
            eT = max(eT, abs(sol%temperature(gi,j,k) - fieldT(sol%node(:,gi,j,k))))
            eU = max(eU, abs(sol%velocity(1,gi,j,k) - fieldU(sol%node(:,gi,j,k))))
        enddo; enddo
    end subroutine planeErr

    subroutine freePair(geo, sol)
        type(obj_block),     intent(inout) :: geo(2)
        type(obj_flowblock), intent(inout) :: sol(2)
        call freeAll(geo(1), sol(1)); call freeAll(geo(2), sol(2))
    end subroutine freePair


    ! ------------------------------------------------------------------ report

    subroutine expectLE(label, got, tol)
        character(*), intent(in) :: label
        real(real64), intent(in) :: got, tol
        if (abs(got) <= tol) then
            print '(a,a,es13.6)', '  [ok] ', label//' = ', got
        else
            print '(a,a,es13.6,a,es9.2)', '  [FAIL] ', label//' = ', got, ' expected |.| <= ', tol
            nfail = nfail + 1
        endif
    end subroutine expectLE

    subroutine expectEq(label, got, want, tol)
        character(*), intent(in) :: label
        real(real64), intent(in) :: got, want, tol
        if (abs(got - want) <= tol*max(1.0_real64, abs(want))) then
            print '(a,a,es13.6)', '  [ok] ', label//' = ', got
        else
            print '(a,a,es13.6,a,es13.6)', '  [FAIL] ', label//' = ', got, ' expected ', want
            nfail = nfail + 1
        endif
    end subroutine expectEq

end program test_ghost_bc
