!> ifx 2024.1 (-fiopenmp -auto-scalar) crashes on a main-program allocatable that an internal procedure references
module residence_miss_vars
  use IGLOO_particles, only: obj_particle
  implicit none
  type(obj_particle) :: p
end module residence_miss_vars

program test_residence_miss
    !
    ! The residence estimate computeDeltat: the distance along the velocity to the exit face of the cell over the
    ! speed. A ray that meets no face of a hexahedron takes the cell's span, the largest distance between two of its
    ! vertices (a box: its body diagonal). A box of edges (2^-6, 2^-7, 2^-5) m at (0.25, 0.5, 0.125) m, every
    ! coordinate exact, speed 4 m/s:
    !
    !   M1  on the +x face, leaving through it: the only face ahead lies at distance 0 -> span/|v|
    !   M2  on the +y face, moving along +x and out by 2^-20 of the speed: the +x face is met 2^-27 m past the cell
    !       -> span/|v|
    !   M3  2^-10 m past the +z face, moving away along +z: every face behind or parallel -> span/|v|
    !   H1  inside, moving along (4, 2, 1): the exit face's distance, in closed form, to 1e-12
    !   H2  on the edge through the -x,-y,-z corner, moving along it: the +x face met at its corner -> 2^-6/|v|
    !   Z   at rest: dtMax (1e-3 s)
    !   Q   a quadrilateral (a 2D dual cell), on its +x edge leaving through it: eps over the speed (eps = 1e-8 m)
    !
    ! M1-M3 report the miss, H1/H2 not, Q the miss.
    !
    use, intrinsic :: iso_fortran_env, only: R8 => real64
    use IGLOO_particles, only: eps
    use residence_miss_vars
    implicit none

    !> getVertices order of a cell's corners (i, j, k offsets)
    integer, parameter :: CORN(3, 8) = reshape([0,0,0, 0,0,1, 0,1,1, 0,1,0, 1,0,0, 1,0,1, 1,1,1, 1,1,0], [3, 8])
    real(R8), parameter :: X0(3) = [0.25_R8, 0.5_R8, 0.125_R8]
    real(R8), parameter :: H(3) = [2._R8**(-6), 2._R8**(-7), 2._R8**(-5)]
    real(R8), parameter :: U = 4._R8
    real(R8) :: vert(3,8), quad(3,4), span, dt, dExit, dir(3)
    logical  :: miss
    integer  :: c, nbad

    nbad = 0
    allocate(p%oldstate(8)); p%oldstate = 0._R8
    do c = 1, 8
        vert(:,c) = X0 + real(CORN(:,c), R8)*H
    enddo
    span = norm2(H)

    call setState(X0 + [H(1), 0.5_R8*H(2), 0.5_R8*H(3)], [U, 0._R8, 0._R8])
    dt = p%computeDeltat(vert, miss=miss)
    call check('M1 on the +x face, leaving', dt, span/U, 1.e-14_R8, miss, .true.)

    call setState(X0 + [0.5_R8*H(1), H(2), 0.5_R8*H(3)], [U, U*2._R8**(-20), 0._R8])
    dt = p%computeDeltat(vert, miss=miss)
    call check('M2 on the +y face, grazing out', dt, span/norm2([U, U*2._R8**(-20), 0._R8]), 1.e-14_R8, miss, .true.)

    call setState(X0 + [0.5_R8*H(1), 0.5_R8*H(2), H(3) + 2._R8**(-10)], [0._R8, 0._R8, U])
    dt = p%computeDeltat(vert, miss=miss)
    call check('M3 past the +z face, moving away', dt, span/U, 1.e-14_R8, miss, .true.)

    dir = [4._R8, 2._R8, 1._R8]/norm2([4._R8, 2._R8, 1._R8])
    call setState(X0 + [0.25_R8*H(1), 0.5_R8*H(2), 0.5_R8*H(3)], U*dir)
    dExit = minval((X0 + H - p%oldstate(1:3))/dir)
    dt = p%computeDeltat(vert, miss=miss)
    call check('H1 inside, exit face ahead', dt, dExit/U, 1.e-12_R8, miss, .false.)

    call setState(X0, [U, 0._R8, 0._R8])
    dt = p%computeDeltat(vert, miss=miss)
    call check('H2 along an edge from a corner', dt, H(1)/U, 1.e-12_R8, miss, .false.)

    call setState(X0 + 0.5_R8*H, [0._R8, 0._R8, 0._R8])
    dt = p%computeDeltat(vert, miss=miss)
    call check('Z at rest', dt, 1.e-3_R8, 0._R8, miss, .false.)

    quad(:,1) = X0
    quad(:,2) = X0 + [H(1), 0._R8, 0._R8]
    quad(:,3) = X0 + [H(1), H(2), 0._R8]
    quad(:,4) = X0 + [0._R8, H(2), 0._R8]
    call setState(X0 + [H(1), 0.5_R8*H(2), 0._R8], [U, 0._R8, 0._R8])
    dt = p%computeDeltat(quad, miss=miss)
    call check('Q a quadrilateral, on its +x edge leaving', dt, eps/U, 1.e-14_R8, miss, .true.)

    if (nbad == 0) then
        print '(a)', '[PASS] test_residence_miss: a ray that meets no face of a hexahedron takes the cell''s span'
    else
        print '(a,i0,a)', '[FAIL] test_residence_miss: ', nbad, ' check(s) failed'
        error stop 1
    endif

contains

    subroutine setState(x, v)
        real(R8), intent(in) :: x(3), v(3)
        p%oldstate(1:3) = x
        p%oldstate(4:6) = v
    end subroutine setState

    subroutine check(what, got, want, rtol, gotMiss, wantMiss)
        character(*), intent(in) :: what
        real(R8),     intent(in) :: got, want, rtol
        logical,      intent(in) :: gotMiss, wantMiss
        logical :: ok
        ok = abs(got - want) <= rtol*abs(want) .and. (gotMiss .eqv. wantMiss)
        print '(a,a,a,es24.16,a,es24.16,a,l2,a)', merge('[ok]   ', '[FAIL] ', ok), what, ': dt ', got, &
            ' s, expected ', want, ' s, miss', gotMiss, ''
        if (.not. ok) nbad = nbad + 1
    end subroutine check

end program test_residence_miss
