program test_chord_ahead
    !
    ! chordAhead (IGLOO_Mod_Inject): the largest distance from a point along a unit direction to a face of a
    ! hexahedron met ahead, against closed forms, on the cell 0.0375 x 0.025 x 0.025 m of the injection decks (point
    ! (1e-8, 0.0125, 0.0125)) and its variants; every value to 1e-13 relative.
    !   C1  box, along x: 0.0375 - 1e-8 (the i face)
    !   C2  box, (cos 0.3, sin 0.3, 0): (0.0375 - 1e-8)/cos 0.3 (the i face before the j face)
    !   C3  box, (cos 0.6, sin 0.6, 0): 0.0125/sin 0.6 (the j face before the i face)
    !   C4  the box sheared along x by 0.5 y (x' = x + 0.5 y), point (1e-8 + 0.5 y0, y0, z0), (cos 0.2, sin 0.2, 0):
    !       (0.0375 - 1e-8)/(cos 0.2 - 0.5 sin 0.2) (the sheared i face)
    !   C5  one cell layer (0.0375 x 0.025 x 0.05, point z 0.025), (cos 0.8, 0, sin 0.8): slab, the lateral faces only,
    !       the distance along the direction to the i face's plane (0.0375 - 1e-8)/cos 0.8; not slab, the k face first,
    !       0.025/sin 0.8
    !   C6  one cell layer along x: 0.0375 - 1e-8, slab or not
    !   C7  a point behind the cell looking away from it: no face met (hit false, 0)
    !
    use, intrinsic :: iso_fortran_env, only: R8 => real64
    use IGLOO_Mod_Inject, only: chordAhead
    implicit none

    real(R8), parameter :: A = 0.0375_R8, B = 0.025_R8, C = 0.025_R8, EPS = 1.e-8_R8, TOL = 1.e-13_R8
    real(R8) :: v(3,8), l, th
    logical  :: hit
    integer  :: nbad

    nbad = 0
    call boxCell(v, A, B, C, 0._R8)
    l = chordAhead(v, [EPS, B/2, C/2], [1._R8, 0._R8, 0._R8], .false., hit)
    call check(hit .and. near(l, A - EPS), 'C1 box along x: 0.0375 - 1e-8', l, nbad)
    th = 0.3_R8
    l = chordAhead(v, [EPS, B/2, C/2], [cos(th), sin(th), 0._R8], .false., hit)
    call check(hit .and. near(l, (A - EPS)/cos(th)), 'C2 box at 0.3 rad: the i face', l, nbad)
    th = 0.6_R8
    l = chordAhead(v, [EPS, B/2, C/2], [cos(th), sin(th), 0._R8], .false., hit)
    call check(hit .and. near(l, (B/2)/sin(th)), 'C3 box at 0.6 rad: the j face', l, nbad)
    call boxCell(v, A, B, C, 0.5_R8)
    th = 0.2_R8
    l = chordAhead(v, [EPS + 0.5_R8*B/2, B/2, C/2], [cos(th), sin(th), 0._R8], .false., hit)
    call check(hit .and. near(l, (A - EPS)/(cos(th) - 0.5_R8*sin(th))), 'C4 sheared cell: the sheared i face', l, nbad)
    call boxCell(v, A, B, 2._R8*C, 0._R8)
    th = 0.8_R8
    l = chordAhead(v, [EPS, B/2, C], [cos(th), 0._R8, sin(th)], .true., hit)
    call check(hit .and. near(l, (A - EPS)/cos(th)), 'C5 one layer, slab: the i face plane along the direction', l, nbad)
    l = chordAhead(v, [EPS, B/2, C], [cos(th), 0._R8, sin(th)], .false., hit)
    call check(hit .and. near(l, C/sin(th)), 'C5 one layer, six faces: the k face', l, nbad)
    l = chordAhead(v, [EPS, B/2, C], [1._R8, 0._R8, 0._R8], .true., hit)
    call check(hit .and. near(l, A - EPS), 'C6 one layer along x, slab', l, nbad)
    l = chordAhead(v, [EPS, B/2, C], [1._R8, 0._R8, 0._R8], .false., hit)
    call check(hit .and. near(l, A - EPS), 'C6 one layer along x, six faces', l, nbad)
    l = chordAhead(v, [-1._R8, B/2, C], [-1._R8, 0._R8, 0._R8], .false., hit)
    call check(.not. hit .and. l == 0._R8, 'C7 behind the cell, looking away: no face met', l, nbad)

    if (nbad == 0) then
        write(*,'(A)') 'test_chord_ahead: OVERALL PASS'
    else
        write(*,'(A,I0,A)') '[FAIL] test_chord_ahead: ', nbad, ' check(s) failed'
        error stop 1
    endif

contains

    !> The cell [0,a] x [0,b] x [0,c] with x shifted by s y, its vertices in getVertices' order.
    subroutine boxCell(v, a, b, c, s)
        real(R8), intent(out) :: v(3,8)
        real(R8), intent(in)  :: a, b, c, s
        real(R8) :: x(2), y(2), z(2)
        x = [0._R8, a]; y = [0._R8, b]; z = [0._R8, c]
        v(:,1) = [x(1) + s*y(1), y(1), z(1)]
        v(:,2) = [x(1) + s*y(1), y(1), z(2)]
        v(:,3) = [x(1) + s*y(2), y(2), z(2)]
        v(:,4) = [x(1) + s*y(2), y(2), z(1)]
        v(:,5) = [x(2) + s*y(1), y(1), z(1)]
        v(:,6) = [x(2) + s*y(1), y(1), z(2)]
        v(:,7) = [x(2) + s*y(2), y(2), z(2)]
        v(:,8) = [x(2) + s*y(2), y(2), z(1)]
    end subroutine boxCell

    logical function near(a, b)
        real(R8), intent(in) :: a, b
        near = abs(a - b) <= TOL*abs(b)
    end function near

    subroutine check(cond, name, l, nbad)
        logical,          intent(in)    :: cond
        character(len=*), intent(in)    :: name
        real(R8),         intent(in)    :: l
        integer,          intent(inout) :: nbad
        if (cond) then
            write(*,'(a,a,es24.16e3)') '  [PASS] ', name//': ', l
        else
            write(*,'(a,a,es24.16e3)') '  [FAIL] ', name//': ', l
            nbad = nbad + 1
        end if
    end subroutine check

end program test_chord_ahead
