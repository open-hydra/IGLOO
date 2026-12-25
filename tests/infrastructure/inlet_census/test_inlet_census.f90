program test_inlet_census
    !
    ! inletCensus (IGLOO_Mod_Inject) on two blocks of one-cell faces built by hand, every face 400 but the one set:
    !   N1  each code 400-421 and 500-503 on block 1 face 1: 401-403, 411, 413 counted as inlet cells, 404-410, 412,
    !       414-420, 501, 502 returned as the bad code, every other code neither
    !   N2  405 on block 2 face 4 and 406 on block 2 face 5: the first met, 405, on block 2 face 4
    !
    use IGLOO_data_block, only: obj_block
    use IGLOO_Mod_Inject, only: inletCensus
    implicit none

    type(obj_block) :: g(2)
    integer :: b, f, c, nIn, bad, badB, badF, nbad, want, nc

    nbad = 0
    nc = 0
    do b = 1, 2
        do f = 1, 6
            g(b)%face(f)%Nm = 1
            g(b)%face(f)%Nn = 1
            allocate(g(b)%face(f)%cell(1, 1))
            g(b)%face(f)%cell(1, 1)%bcdef = 400
        enddo
    enddo
    do c = 400, 503
        if (c > 421 .and. c < 500) cycle
        nc = nc + 1
        g(1)%face(1)%cell(1, 1)%bcdef = c
        call inletCensus(g, nIn, bad, badB, badF)
        select case (c)
        case (401:403, 411, 413); want = 1
        case (404:410, 412, 414:420, 501:502); want = 2
        case default; want = 0
        end select
        if (want == 1 .and. .not. (nIn == 1 .and. bad == 0)) call fail('N1 inlet code', c, nIn, bad)
        if (want == 2 .and. .not. (nIn == 0 .and. bad == c .and. badB == 1 .and. badF == 1)) &
            call fail('N1 refused code', c, nIn, bad)
        if (want == 0 .and. .not. (nIn == 0 .and. bad == 0)) call fail('N1 code of neither kind', c, nIn, bad)
    enddo
    g(1)%face(1)%cell(1, 1)%bcdef = 400
    g(2)%face(4)%cell(1, 1)%bcdef = 405
    g(2)%face(5)%cell(1, 1)%bcdef = 406
    call inletCensus(g, nIn, bad, badB, badF)
    if (.not. (bad == 405 .and. badB == 2 .and. badF == 4)) &
        call fail('N2 first bad cell: block 2 face 4 (block*10 + face)', badB*10 + badF, nIn, bad)

    if (nbad == 0) then
        write(*,'(A,I0,A)') 'test_inlet_census: OVERALL PASS (', nc, ' codes classified, the first bad on block 2 face 4)'
    else
        write(*,'(A,I0,A)') '[FAIL] test_inlet_census: ', nbad, ' check(s) failed'
        error stop 1
    endif

contains

    subroutine fail(what, c, nIn, bad)
        character(len=*), intent(in) :: what
        integer,          intent(in) :: c, nIn, bad
        write(*,'(A,3(A,I0))') '  [FAIL] ', what//': ', c, ' -> inlet cells ', nIn, ', bad code ', bad
        nbad = nbad + 1
    end subroutine fail

end program test_inlet_census
