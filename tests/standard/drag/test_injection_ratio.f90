program test_injection_ratio
    !
    ! The injection speed ratio over an acceleration length delta (IGLOO_Lib_Drag::injectionSpeedRatio): the speed
    ! ratio K = v/U a particle released at rest reaches over delta in a gas moving at the constant speed U, under the
    ! production drag law (drag(Re, Ma, gamma, Tr, dragSelect)), by the march in W = -ln(1 - v/U).
    !
    !   IR1a  Stokes law: K against the closed form -ln(1 - K) - K = delta/(U tau), tau = rho_p d^2/(18 mu), over
    !         d = 1..750 um and delta = 1e-6..2.3e-2 m (U = 3.87 m/s): the march's quadrature and bisection error
    !   IR1b  the laws with a Stokes limit (Schlichting, Schiller-Naumann, Chang, Wen-Yu, Putnam, Clift-Gauvin,
    !         Morsi-Alexander) in creeping flow, Re(slip U) <= 1e-4 and Ma(slip U) <= 1e-5 asserted: the same
    !         closed form to 1e-3
    !   IR1c  the compressible laws (Carlson-Hoglund, Henderson, Crowe, Hermsen) in creeping continuum flow, also
    !         Ma/Re = mu/(rho_g a d) <= 1e-4 asserted (their rarefaction terms grow with it): the closed form to 1e-3
    !   IR2   a 1 um particle over delta = 1 mm in a motor-chamber gas (rho_g 6, mu 9e-5, T 3400 K), U = 1, 4,
    !         20 m/s, every law with a Stokes limit: K > 0.999
    !   IR3   K non-increasing in d (1..400 um) at delta = 1 mm, U = 4 m/s, every law (Newton included), and
    !         K(1 um) - K(400 um) > 0.1
    !   IR4   delta -> 0 (1e-3..1e-13 m, d = 100 um, Stokes and Henderson): K strictly decreasing, K(1e-13) < 1e-3
    !   IR5   U = 0, U < 0, U NaN or infinite: K = 1 exactly (no march); no ratio (K = -1): delta 0, negative or
    !         NaN, NoDrag and a zero gas viscosity (no finite relaxation time)
    !   IR6   the same K, bit for bit, from an OpenMP loop as from a serial one, and the random stream untouched
    !   IR7   Henderson's law in a grain-port gas (U 3.87 m/s, rho_g 3.06, mu 1e-4, T_g = T_p 3388 K, gamma 1.2,
    !         R 410.4, rho_p 2700), d = 1..750 um, delta 5e-3 and 2.3e-2 m: K against an independent double-precision
    !         reference to 1e-9 relative -- a Python transcription of Lib_Drag's Henderson law (slip Mach w/sqrt(gamma
    !         R T_g), Tr = T_p/T_g) driving the same march (W = -ln(1 - v/U), Simpson panels of 0.05, 60 bisections)
    !
    ! The closed form is solved here by bisection on K (200 steps), independent of the march.
    !
    use, intrinsic :: iso_fortran_env, only: R8 => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use verif_report,   only: init_report, append_row, finalize_report
    use IGLOO_Lib_Drag, only: injectionSpeedRatio
    implicit none

    integer,  parameter :: NEWTON = 1, STOKES = 2, HENDERSON = 11, NODRAG = 14
    integer,  parameter :: CREEP_LAWS(7) = [3, 4, 5, 6, 7, 8, 9], COMP_LAWS(4) = [10, 11, 12, 13]
    real(R8), parameter :: RHO_P = 2700.0_R8
    ! a motor-chamber gas
    real(R8), parameter :: CH_RHO = 6.0_R8, CH_MU = 9.0e-5_R8, CH_T = 3400.0_R8, CH_GAM = 1.2_R8, CH_R = 300.0_R8

    integer :: exit_code
    logical :: ok_all

    ok_all = .true.
    call init_report('verif_injection_ratio.csv')

    call run_IR1a(ok_all)
    call run_IR1bc(ok_all, 'IR1b_creeping_laws', CREEP_LAWS, 1.0_R8, 1.0e-4_R8, 1.0e-5_R8, huge(1.0_R8))
    call run_IR1bc(ok_all, 'IR1c_compressible_laws', COMP_LAWS, 100.0_R8, 1.0e-4_R8, 1.0e-7_R8, 1.0e-4_R8)
    call run_IR2(ok_all)
    call run_IR3(ok_all)
    call run_IR4(ok_all)
    call run_IR5(ok_all)
    call run_IR6(ok_all)
    call run_IR7(ok_all)

    call finalize_report(exit_code)
    if (ok_all .and. exit_code == 0) then
        write(*,'(a)') 'test_injection_ratio: OVERALL PASS'; stop 0
    else
        write(*,'(a)') 'test_injection_ratio: OVERALL FAIL'; stop 1
    end if

contains

    !> K of the closed form -ln(1 - K) - K = g (Stokes drag, constant tau), by bisection.
    pure function closedK(g) result(K)
        real(R8), intent(in) :: g
        real(R8) :: K, lo, hi
        integer  :: it
        lo = 0.0_R8; hi = 1.0_R8 - 1.0e-16_R8
        do it = 1, 200
            K = 0.5_R8*(lo + hi)
            if (-log(1.0_R8 - K) - K < g) then
                lo = K
            else
                hi = K
            end if
        end do
        K = 0.5_R8*(lo + hi)
    end function closedK

    pure function stokesTau(d, mu) result(tau)
        real(R8), intent(in) :: d, mu
        real(R8) :: tau
        tau = RHO_P*d*d/(18.0_R8*mu)
    end function stokesTau

    subroutine report(id, var, err, tol, pass, ok_all)
        character(*), intent(in)    :: id, var
        real(R8),     intent(in)    :: err, tol
        logical,      intent(in)    :: pass
        logical,      intent(inout) :: ok_all
        write(*,'(a,1x,a,a,es10.3,a,es10.3,a)') id, var, ': ', err, ' (tol ', tol, ')  '//merge('PASS', 'FAIL', pass)
        call append_row(id, var, err, err, 0.0_R8, 0.0_R8, tol, pass)
        ok_all = ok_all .and. pass
    end subroutine report

    !> IR1a: Stokes law against the closed form.
    subroutine run_IR1a(ok_all)
        logical, intent(inout) :: ok_all
        real(R8), parameter :: U = 3.87_R8, MU = 1.0e-4_R8, TOL = 1.0e-8_R8
        real(R8), parameter :: D_UM(7) = [1.0_R8, 3.0_R8, 10.0_R8, 30.0_R8, 100.0_R8, 300.0_R8, 750.0_R8]
        real(R8), parameter :: DELTA(5) = [1.0e-6_R8, 1.0e-4_R8, 5.0e-4_R8, 2.0e-3_R8, 2.3e-2_R8]
        real(R8) :: d, K, Kc, err
        integer  :: i, j
        err = 0.0_R8
        do i = 1, size(D_UM)
            d = D_UM(i)*1.0e-6_R8
            do j = 1, size(DELTA)
                K  = injectionSpeedRatio(U, DELTA(j), d, RHO_P, 1.0_R8, MU, 1.2_R8, 300.0_R8, 3000.0_R8, 3000.0_R8, STOKES)
                Kc = closedK(DELTA(j)/(U*stokesTau(d, MU)))
                err = max(err, abs(K - Kc))
            end do
        end do
        call report('IR1a_stokes_closed_form', 'K', err, TOL, err <= TOL, ok_all)
    end subroutine run_IR1a

    !> IR1b/IR1c: laws with a Stokes limit in creeping flow (gas density rhoG, d = 1 um or 100 um at speed U) against
    !  the closed form; the flow regime is asserted first (Ma/Re only where the law reads the Mach number).
    subroutine run_IR1bc(ok_all, id, laws, rhoG, reMax, maMax, kneMax)
        logical,      intent(inout) :: ok_all
        character(*), intent(in)    :: id
        integer,      intent(in)    :: laws(:)
        real(R8),     intent(in)    :: rhoG, reMax, maMax, kneMax
        real(R8), parameter :: MU = 1.0e-4_R8, T = 300.0_R8, GAM = 1.4_R8, RG = 287.0_R8, TOL = 1.0e-3_R8
        real(R8) :: d, U, aG, Re0, Ma0, tau, K, Kc, err, scale(3)
        integer  :: l, j
        logical  :: regime
        aG = sqrt(GAM*RG*T)
        if (rhoG > 10.0_R8) then
            d = 1.0e-4_R8; U = 1.0e-7_R8
        else
            d = 1.0e-6_R8; U = 1.0e-3_R8
        end if
        Re0 = rhoG*U*d/MU; Ma0 = U/aG
        regime = Re0 <= reMax .and. Ma0 <= maMax .and. Ma0/Re0 <= kneMax
        write(*,'(a,a,es9.2,a,es9.2,a,es9.2)') id, ': Re(U) ', Re0, ', Ma(U) ', Ma0, ', Ma/Re ', Ma0/Re0
        call report(id//'_regime', 'Re,Ma,Ma/Re', max(Re0/reMax, Ma0/maMax, (Ma0/Re0)/kneMax), 1.0_R8, regime, ok_all)
        tau = stokesTau(d, MU)
        scale = [0.1_R8, 1.0_R8, 3.0_R8]
        err = 0.0_R8
        do l = 1, size(laws)
            do j = 1, size(scale)
                K  = injectionSpeedRatio(U, scale(j)*U*tau, d, RHO_P, rhoG, MU, GAM, RG, T, T, laws(l))
                Kc = closedK(scale(j))
                err = max(err, abs(K - Kc))
            end do
        end do
        call report(id, 'K', err, TOL, err <= TOL, ok_all)
    end subroutine run_IR1bc

    !> IR2: a 1 um particle over 1 mm reaches the gas speed.
    subroutine run_IR2(ok_all)
        logical, intent(inout) :: ok_all
        real(R8), parameter :: US(3) = [1.0_R8, 4.0_R8, 20.0_R8]
        real(R8) :: K, kmin
        integer  :: l, j
        kmin = 1.0_R8
        do l = STOKES, 13
            do j = 1, size(US)
                K = injectionSpeedRatio(US(j), 1.0e-3_R8, 1.0e-6_R8, RHO_P, CH_RHO, CH_MU, CH_GAM, CH_R, CH_T, CH_T, l)
                kmin = min(kmin, K)
            end do
        end do
        call report('IR2_tiny_particle', '1-K', 1.0_R8 - kmin, 1.0e-3_R8, kmin > 0.999_R8, ok_all)
    end subroutine run_IR2

    !> IR3: K does not grow with the diameter.
    subroutine run_IR3(ok_all)
        logical, intent(inout) :: ok_all
        real(R8), parameter :: D_UM(9) = [1.0_R8, 2.0_R8, 5.0_R8, 10.0_R8, 20.0_R8, 50.0_R8, 100.0_R8, 200.0_R8, 400.0_R8]
        real(R8) :: K(9), rise, spreadMin
        integer  :: l, i
        rise = 0.0_R8; spreadMin = 1.0_R8
        do l = NEWTON, 13
            do i = 1, size(D_UM)
                K(i) = injectionSpeedRatio(4.0_R8, 1.0e-3_R8, D_UM(i)*1.0e-6_R8, RHO_P, CH_RHO, CH_MU, CH_GAM, CH_R, &
                                           CH_T, CH_T, l)
            end do
            rise = max(rise, maxval(K(2:) - K(:size(K)-1)))
            spreadMin = min(spreadMin, K(1) - K(size(K)))
            write(*,'(a,i0,a,9f9.6)') '  IR3 law ', l, ': K = ', K
        end do
        call report('IR3_monotone_in_d', 'max rise', rise, 0.0_R8, rise <= 0.0_R8, ok_all)
        call report('IR3_spread', 'K(1um)-K(400um)', spreadMin, 0.1_R8, spreadMin > 0.1_R8, ok_all)
    end subroutine run_IR3

    !> IR4: delta -> 0 takes K to 0.
    subroutine run_IR4(ok_all)
        logical, intent(inout) :: ok_all
        integer,  parameter :: LAWS(2) = [STOKES, HENDERSON]
        real(R8) :: K(6), rise, last
        integer  :: l, i
        rise = -1.0_R8; last = 0.0_R8
        do l = 1, size(LAWS)
            do i = 1, 6
                K(i) = injectionSpeedRatio(4.0_R8, 10.0_R8**(-1 - 2*i), 1.0e-4_R8, RHO_P, CH_RHO, CH_MU, CH_GAM, CH_R, &
                                           CH_T, CH_T, LAWS(l))
            end do
            write(*,'(a,i0,a,6es11.3)') '  IR4 law ', LAWS(l), ': K = ', K
            rise = max(rise, maxval(K(2:) - K(:5)))
            last = max(last, K(6))
        end do
        call report('IR4_delta_to_zero', 'K(1e-13 m)', last, 1.0e-3_R8, last < 1.0e-3_R8 .and. rise < 0.0_R8, ok_all)
    end subroutine run_IR4

    !> IR5: a gas speed not > 0 or not finite gives 1 without a march; the inputs without a ratio give -1.
    subroutine run_IR5(ok_all)
        logical, intent(inout) :: ok_all
        real(R8) :: nan, inf, K(10)
        nan = ieee_value(nan, ieee_quiet_nan); inf = ieee_value(inf, ieee_positive_inf)
        K(1) = ratio(0.0_R8, 1.0e-3_R8, STOKES)
        K(2) = ratio(-4.0_R8, 1.0e-3_R8, STOKES)
        K(3) = ratio(nan, 1.0e-3_R8, STOKES)
        K(4) = ratio(inf, 1.0e-3_R8, STOKES)
        K(5) = ratio(4.0_R8, 0.0_R8, STOKES)
        K(6) = ratio(4.0_R8, -1.0e-3_R8, STOKES)
        K(7) = ratio(4.0_R8, nan, STOKES)
        K(8) = ratio(4.0_R8, 1.0e-3_R8, NODRAG)
        K(9) = injectionSpeedRatio(4.0_R8, 1.0e-3_R8, 50.0e-6_R8, RHO_P, CH_RHO, 0.0_R8, CH_GAM, CH_R, CH_T, CH_T, STOKES)
        K(10) = ratio(4.0_R8, 1.0e-3_R8, HENDERSON)
        write(*,'(a,10f6.2)') '  IR5 K = ', K
        call report('IR5_bad_speed_and_no_ratio', 'count of K off 1 (bad U) or off -1 (no ratio)', &
                    real(count(K(1:4) /= 1.0_R8) + count(K(5:9) /= -1.0_R8), R8), 0.0_R8, &
                    all(K(1:4) == 1.0_R8) .and. all(K(5:9) == -1.0_R8) .and. K(10) > 0.0_R8 .and. K(10) < 1.0_R8, &
                    ok_all)
    end subroutine run_IR5

    function ratio(U, delta, law) result(K)
        real(R8), intent(in) :: U, delta
        integer,  intent(in) :: law
        real(R8) :: K
        K = injectionSpeedRatio(U, delta, 50.0e-6_R8, RHO_P, CH_RHO, CH_MU, CH_GAM, CH_R, CH_T, CH_T, law)
    end function ratio

    !> IR7: Henderson's law against the reference ratios, d (um) x delta (m), relative difference <= 1e-9.
    subroutine run_IR7(ok_all)
        logical, intent(inout) :: ok_all
        real(R8), parameter :: U = 3.87_R8, RG = 3.06_R8, MU = 1.0e-4_R8, TG = 3388.0_R8, GAM = 1.2_R8, &
                               RGAS = 410.4_R8, RP = 2700.0_R8
        real(R8), parameter :: D_UM(6) = [1.0_R8, 10.0_R8, 30.0_R8, 100.0_R8, 300.0_R8, 750.0_R8]
        real(R8), parameter :: DELTA(2) = [5.0e-3_R8, 2.3e-2_R8]
        real(R8), parameter :: KREF(6, 2) = reshape([ &
            1.000000000000_R8, 0.999934001054_R8, 0.857640302351_R8, 0.443917585515_R8, 0.207810804361_R8, &
            0.108020823941_R8, &
            1.000000000000_R8, 1.000000000000_R8, 0.996272999836_R8, 0.732150117241_R8, 0.395486979788_R8, &
            0.217422067197_R8], [6, 2])
        real(R8) :: K, rel, worst
        integer  :: i, l
        worst = 0.0_R8
        do l = 1, 2
            do i = 1, 6
                K = injectionSpeedRatio(U, DELTA(l), D_UM(i)*1.0e-6_R8, RP, RG, MU, GAM, RGAS, TG, TG, HENDERSON)
                rel = abs(K - KREF(i, l))/KREF(i, l)
                worst = max(worst, rel)
                write(*,'(a,f6.0,a,es9.2,a,f15.12,a,f15.12,a,es9.2)') '  IR7 d ', D_UM(i), ' um delta ', DELTA(l), &
                    ' m: K ', K, ' reference ', KREF(i, l), ' rel ', rel
            end do
        end do
        call report('IR7_henderson_reference', 'worst relative difference', worst, 1.0e-9_R8, &
                    worst <= 1.0e-9_R8, ok_all)
    end subroutine run_IR7

    !> IR6: an OpenMP loop gives the serial bits; the random stream is not drawn.
    subroutine run_IR6(ok_all)
        logical, intent(inout) :: ok_all
        integer, parameter :: N = 13*40
        real(R8) :: Ks(N), Kp(N)
        integer, allocatable :: seed0(:), seed1(:)
        integer :: i, ns
        call random_seed(size=ns)
        allocate(seed0(ns), seed1(ns))
        call random_seed(get=seed0)
        do i = 1, N
            Ks(i) = caseK(i)
        end do
        !$omp parallel do schedule(dynamic, 3)
        do i = 1, N
            Kp(i) = caseK(i)
        end do
        !$omp end parallel do
        call random_seed(get=seed1)
        call report('IR6_threads_and_rng', 'differing K', real(count(Ks /= Kp), R8), 0.0_R8, &
                    all(Ks == Kp) .and. all(seed0 == seed1), ok_all)
    end subroutine run_IR6

    !> Case i of IR6: law 1 + mod(i-1, 13), d from 1 to 400 um, delta 1e-5 to 2.3e-2 m.
    pure function caseK(i) result(K)
        integer, intent(in) :: i
        real(R8) :: K, d, delta
        d = 1.0e-6_R8*400.0_R8**(real(mod(i - 1, 40), R8)/39.0_R8)
        delta = 1.0e-5_R8*2300.0_R8**(real(mod(7*i, 40), R8)/39.0_R8)
        K = injectionSpeedRatio(4.0_R8, delta, d, RHO_P, CH_RHO, CH_MU, CH_GAM, CH_R, CH_T, 2300.0_R8, 1 + mod(i - 1, 13))
    end function caseK

end program test_injection_ratio
