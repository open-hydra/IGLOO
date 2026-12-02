program test_combustion
    !
    ! Unit checks on IGLOO_Lib_Combustion::becksteadRate — the Beckstead
    ! d^n burn-law closure, called DIRECTLY with the metal parameter
    ! block laid out as Lib_RHS packs it (imKb..imQc).
    !
    !   CB1  closed-form oracle: m(t) = rho*pi/6*(d0^n - Keff*t)^(3/n) has an
    !        exact complex-step derivative; becksteadRate must reproduce it.
    !   CB2  d^n-regression identity: n*d^(n-1)*(dd/dt) == -Keff exactly, so
    !        t_b = d0^n/Keff is exact; independent RK4 of the production rate
    !        must land on the closed-form m(t).
    !   CB3  ignition gate: mdot == 0.0 BITWISE below T-ign; burning at/above.
    !   CB4  Beckstead-correlation DISCRIMINATOR: K-burn calibrated at the anchor,
    !        other (D, X_eff) points predicted vs published [Beck05]; RED unless the
    !        X_eff exponent is 1 (linear per Beckstead's final D^1.8 fit). [Beck05]
    !   CB5  the oxide cap (ODE model 8): one rhsBurnCarry call, F(9) = -xi nu F(8).
    !   CB6  rhsBurnCarry at f_ox = 0.1, 0.3, 0.5, 0.9: F(8) = becksteadRate's mdot on the metal's
    !        diameter times F(f_ox) c, the products typed from Gallier's lobe [Gal21].
    !   CB7  the yield is the row's: at yield 1 the drop keeps share x what it burns, F(9) = -xi F(8).
    !   CB8  computeSource of a capped parcel: the energy flow carries the metal and the cap
    !        each at its own heat capacity and enthalpy datum.
    !   CB9  lobeF at ten points of f_ox against Gallier's exposed-surface factor at 2570 K,
    !        typed here, and decreasing over 1001 points. [Gal21]
    !   CB10 carryStretch(0.2, 1.8) = int_0^1 ds/F, the stretch that keeps Beckstead's burn time.
    !   CB11 carryStretchX0(0.2, 1.8, 0.1): the stretch with an initial carried mass.
    !   CB12 Gallier's deposition law (xi-law=Gallier21) at its nodes: Fig. 11's values at 70 um exactly, Fig. 7's
    !        sizes at f_ox = 0 on the least-squares line through Fig. 7's points, both typed here. [Gal21]
    !   CB13 the law between its nodes (linear in f_ox) and past its ends (h held past f_ox = 0.9, g held outside
    !        20-400 um).
    !   CB14 rhsBurnCarry under the law: F(9) = -xi(d_Al, f_ox) nu F(8), the law read through its slot.
    !   CB15 carryLawPath: the law's stretch and the carried mass at burnout on its path, at 30 um and at 200 um with an
    !        initial carried mass, against burn-box-cap-gallier/law_path.py (Gallier's lobe F, the same cells).
    !
    use, intrinsic :: iso_fortran_env, only: R8 => real64
    use IGLOO_Lib_Combustion, only: becksteadRate, nmp, imKb, imN, imXe, imBeta, &
                                    imTig, imQc, aXeff, buildLobeTable, lobeF, carryStretch, carryStretchX0, &
                                    buildXiLaw, xiGallier, carryLawPath
    use verif_norms,  only: assert_lt
    use verif_report, only: init_report, append_row, finalize_report
    use verif_dump,   only: dump_curve
    implicit none

    real(R8), parameter :: PI = 4.0_R8*atan(1.0_R8)
    ! Al-like particle, hot products
    real(R8), parameter :: RHOP = 2700._R8, TP = 3000._R8
    real(R8), parameter :: D0 = 100.0e-6_R8
    real(R8), parameter :: KBURN = 4.28e-6_R8   ! [m^n/s] in pure oxidiser, X = 1
    real(R8), parameter :: NB = 1.8_R8, XEFF = 0.21_R8
    real(R8), parameter :: TIGN = 2350._R8, BETA = 0.3_R8, QCOMB = 31.0e6_R8
    !> The yield of alumina from aluminium, M(Al2O3)/(2 M(Al)): the yield of the Al cases
    real(R8), parameter :: NU_AL = (2._R8*26.9815385_R8 + 3._R8*15.999_R8)/(2._R8*26.9815385_R8)
    real(R8) :: mp(nmp), Keff, tb

    integer :: exit_code
    logical :: ok_all

    mp = 0._R8
    mp(imKb) = KBURN; mp(imN) = NB; mp(imXe) = XEFF
    mp(imBeta) = BETA; mp(imTig) = TIGN; mp(imQc) = QCOMB
    Keff = KBURN * XEFF**aXeff
    tb   = D0**NB / Keff

    ok_all = .true.
    call init_report('verif_combustion.csv')

    call run_CB1(ok_all)
    call run_CB2(ok_all)
    call run_CB3(ok_all)
    call run_CB4(ok_all)
    call buildLobeTable()
    call run_CB5_CB6(ok_all)
    call run_CB7(ok_all)
    call run_CB8(ok_all)
    call run_CB9(ok_all)
    call run_CB10(ok_all)
    call run_CB11(ok_all)
    call buildXiLaw()
    call run_CB12_CB13(ok_all)
    call run_CB14(ok_all)
    call run_CB15(ok_all)

    call dump_CB2()
    call dump_CB3()

    call finalize_report(exit_code)
    if (ok_all .and. exit_code == 0) then
        write(*,'(a)') 'test_combustion: OVERALL PASS'; stop 0
    else
        write(*,'(a)') 'test_combustion: OVERALL FAIL'; stop 1
    end if

contains

    !> closed-form diameter/mass at time t for constant Keff
    pure function d_of_t(t) result(d)
        real(R8), intent(in) :: t
        real(R8) :: d
        d = (D0**NB - Keff*t)**(1._R8/NB)
    end function d_of_t

    subroutine run_CB1(ok)
        !> complex-step dm/dt of the closed form vs becksteadRate, 4 epochs
        logical, intent(inout) :: ok
        real(R8), parameter :: frac(4) = [0.0_R8, 0.3_R8, 0.6_R8, 0.9_R8]
        real(R8), parameter :: h = 1.0e-100_R8
        complex(R8) :: mc
        real(R8) :: t, dref, mdot_ref, mdot, qrel, err, tol, errmax
        logical  :: pass
        integer  :: i
        errmax = 0._R8
        do i = 1, size(frac)
            t    = frac(i)*tb
            dref = d_of_t(t)
            mc   = RHOP*PI/6._R8 * (cmplx(D0**NB - Keff*t, -Keff*h, R8))**(3._R8/NB)
            mdot_ref = aimag(mc)/h
            call becksteadRate(TP, dref, RHOP, mp, mdot, qrel)
            err = abs(mdot - mdot_ref)/abs(mdot_ref)
            errmax = max(errmax, err)
        end do
        tol = 1.0e-13_R8
        pass = assert_lt('CB1 closed-form dm/dt (complex step)', errmax, tol)
        ok = ok .and. pass
        call append_row('CB1_dmdt_oracle', 'mdot', errmax, errmax, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB1

    subroutine run_CB2(ok)
        !> (a) d(d^n)/dt identity == -Keff  =>  t_b = d0^n/Keff exact
        !> (b) RK4 of the production rate vs closed-form m(t)
        logical, intent(inout) :: ok
        real(R8), parameter :: dset(4) = [100.e-6_R8, 50.e-6_R8, 10.e-6_R8, 1.e-6_R8]
        integer,  parameter :: nstep = 20000
        real(R8) :: mdot, qrel, dddt, val, err, tol, errmax
        real(R8) :: m, m0, mex, t, dt, k1, k2, k3, k4
        logical  :: pass
        integer  :: i
        ! (a) identity
        errmax = 0._R8
        do i = 1, size(dset)
            call becksteadRate(TP, dset(i), RHOP, mp, mdot, qrel)
            dddt = mdot / (RHOP*PI/2._R8*dset(i)**2)
            val  = NB * dset(i)**(NB-1._R8) * dddt
            err  = abs(val + Keff)/Keff
            errmax = max(errmax, err)
        end do
        tol = 1.0e-14_R8
        pass = assert_lt('CB2a d^n-regression identity (t_b exact)', errmax, tol)
        ok = ok .and. pass
        call append_row('CB2a_dn_identity', 'K', errmax, errmax, 0._R8, 0._R8, tol, pass)
        ! (b) RK4 to 0.9*t_b
        m0 = RHOP*PI/6._R8*D0**3
        m  = m0; t = 0._R8; dt = 0.9_R8*tb/real(nstep,R8)
        do i = 1, nstep
            k1 = rate(m)
            k2 = rate(m + 0.5_R8*dt*k1)
            k3 = rate(m + 0.5_R8*dt*k2)
            k4 = rate(m + dt*k3)
            m  = m + dt/6._R8*(k1 + 2._R8*k2 + 2._R8*k3 + k4)
            t  = t + dt
        end do
        mex = RHOP*PI/6._R8*d_of_t(t)**3
        err = abs(m - mex)/m0
        tol = 1.0e-10_R8
        pass = assert_lt('CB2b RK4 of production rate vs closed form', err, tol)
        ok = ok .and. pass
        call append_row('CB2b_rk4_mass', 'm', err, err, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB2

    !> production burn rate as dm/dt(m), for the in-test RK4
    function rate(m) result(f)
        real(R8), intent(in) :: m
        real(R8) :: f, d, qrel
        d = (6._R8*m/(RHOP*PI))**(1._R8/3._R8)
        call becksteadRate(TP, d, RHOP, mp, f, qrel)
    end function rate

    subroutine run_CB3(ok)
        !> ignition gate: bitwise-zero mdot below T-ign; heat-release identity above
        logical, intent(inout) :: ok
        real(R8) :: mdot, qrel, err, tol
        logical  :: pass
        call becksteadRate(TIGN - 1.e-12_R8, D0, RHOP, mp, mdot, qrel)
        pass = (mdot == 0.0_R8) .and. (qrel == 0.0_R8)
        call becksteadRate(300._R8, D0, RHOP, mp, mdot, qrel)
        pass = pass .and. (mdot == 0.0_R8) .and. (qrel == 0.0_R8)
        call becksteadRate(TIGN, D0, RHOP, mp, mdot, qrel)   ! gate is Tp < T-ign
        pass = pass .and. (mdot < 0.0_R8)
        if (pass) then; write(*,'(a)') '  [PASS] CB3 ignition gate (bitwise inert below T-ign)'
        else;           write(*,'(a)') '  [FAIL] CB3 ignition gate'; end if
        ok = ok .and. pass
        call append_row('CB3_ignition_gate', 'mdot', 0._R8, 0._R8, 0._R8, 0._R8, 0._R8, pass)
        ! heat release: qrel == -beta*q*mdot (independent product)
        err = abs(qrel - (-BETA*QCOMB*mdot))/abs(BETA*QCOMB*mdot)
        tol = 1.0e-15_R8
        pass = assert_lt('CB3b heat-release identity', err, tol)
        ok = ok .and. pass
        call append_row('CB3b_qrel', 'qrel', err, err, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB3

    subroutine run_CB4(ok)
        !> DISCRIMINATOR: Beckstead-correlation points [Beck05]. K-burn calibrated at the
        !  anchor (100 um, X_eff=0.21, 1 atm, 300 K); the X_eff=0.21 points fail unless the
        !  code's X_eff exponent is 1 (linear, Beckstead final fit). p/T0 folded into K-burn.
        logical, intent(inout) :: ok
        real(R8), parameter :: aC = 0.00735_R8   ! Eq. 7's a for n = 1.8 (ms, um, atm, K)
        real(R8), parameter :: dum(4)  = [100._R8, 50._R8, 200._R8, 100._R8]
        real(R8), parameter :: xe(4)   = [0.21_R8, 0.21_R8, 0.21_R8, 1.0_R8]
        real(R8) :: kb, keffA, tcorr, timpl, mdot, qrel, dm, err, tol
        integer  :: i
        ! calibrate K-burn from the correlation at the anchor point (i=1)
        tcorr = tb_corr(aC, dum(1), xe(1))
        kb    = (dum(1)*1.e-6_R8)**NB / tcorr / xe(1)**1.0_R8
        tol = 0.05_R8
        do i = 1, size(dum)
            tcorr = tb_corr(aC, dum(i), xe(i))
            ! implied K from ONE production-rate evaluation => t_b = d0^n/K_impl
            dm = dum(i)*1.e-6_R8
            mp(imKb) = kb; mp(imXe) = xe(i)
            call becksteadRate(TP, dm, RHOP, mp, mdot, qrel)
            keffA = -NB * dm**(NB-1._R8) * mdot / (RHOP*PI/2._R8*dm**2)
            timpl = dm**NB / keffA
            err = abs(timpl - tcorr)/tcorr
            write(*,'(a,f6.1,a,f5.2,a,es10.3,a,es10.3,a)') '  [INFO] CB4 D=', dum(i), &
                ' um X_eff=', xe(i), ' : t_b impl=', timpl, ' s corr=', tcorr, ' s'
            call append_row('CB4_beckstead_pt', 'tb', err, err, 0._R8, 0._R8, tol, err < tol)
            ok = ok .and. (err < tol)
        end do
        mp(imKb) = KBURN; mp(imXe) = XEFF   ! restore
    end subroutine run_CB4

    !> The IGLOO_variables switches of a zero-slip right-hand side call under NoDrag and NoHeat.
    subroutine set_switches()
        use IGLOO_variables, only: ord2, mesh2D, eulerSwitch, bodyForce, bodyAccel, srcBodyForce, &
                                   dragSelect, heatSelect
        ord2 = .false.;  mesh2D = .false.;  eulerSwitch = .false.
        bodyForce = .false.;  bodyAccel = 0._R8;  srcBodyForce = .false.
        dragSelect = 14;  heatSelect = 7
    end subroutine set_switches

    subroutine run_CB5_CB6(ok)
        !> one production rhsBurnCarry per cap fraction on a burning particle (T = 3000 K > T-ign) at zero slip
        use IGLOO_particles, only: obj_particle
        use Lib_RHS,         only: setupRHS, packAuxVars, nauxvar, nauxstate, rhsBurnCarry
        logical, intent(inout) :: ok
        real(R8), parameter :: XI = 0.2_R8
        real(R8), parameter :: fox(4) = [0.1_R8, 0.3_R8, 0.5_R8, 0.9_R8]
        real(R8), parameter :: Fc(4)  = [1.294539_R8, 1.185062_R8, 1.084161_R8, 0.785019_R8]   ! F(f_ox) c [Gal21]
        type(obj_particle) :: p
        real(R8), allocatable :: aux(:), auxst(:)
        real(R8) :: Z(9), F(9), gas(10), gasNodes(10,8), gasVert(3,8), mAl, mOx, dAl, mdot, qrel
        real(R8) :: err5, err6, nuT, tol
        logical  :: pf(7), pass
        integer  :: i, nAux, nS, nE
        call set_switches()
        p%cp = 1250._R8;  p%rho = RHOP
        p%Kburn = KBURN;  p%nBurn = NB;  p%betaPart = BETA;  p%Tign = TIGN;  p%qComb = QCOMB
        p%carryShare = XI;  p%carryYield = NU_AL;  p%rhoCar = 3950._R8;  p%cpCar = 1887.6_R8
        p%cStretch = carryStretch(XI, NU_AL, NB)
        pf = .false.
        call setupRHS(8, 0, 0, 0, 0, 0, 1, pf, [real(R8)::], 0, 0._R8, nAux, nS, nE)
        allocate(aux(nauxvar), auxst(max(1, nauxstate)))
        call packAuxVars(p, nauxvar, aux)
        gas = [1.2_R8, 10._R8, 0._R8, 0._R8, 2000._R8, 1.8e-5_R8, 1.4_R8, 287._R8, 0.026_R8, XEFF]   ! slot 10: the gas's X
        gasNodes = spread(gas, 2, 8);  gasVert = 0._R8
        nuT = NU_AL
        err5 = 0._R8;  err6 = 0._R8
        do i = 1, size(fox)
            mAl = RHOP*PI/6._R8*D0**3
            mOx = fox(i)/(1._R8 - fox(i))*mAl
            Z = [0._R8, 0._R8, 0._R8, 10._R8, 0._R8, 0._R8, TP, mAl, mOx]
            auxst = 0._R8
            call rhsBurnCarry(9, 0._R8, Z, F, aux, nauxvar, auxst, max(1, nauxstate), gasNodes, gasVert, gas, 10, 8)
            err5 = max(err5, abs(F(9) + XI*nuT*F(8))/abs(XI*nuT*F(8)))
            dAl = (6._R8*mAl/(PI*RHOP))**(1._R8/3._R8)
            call becksteadRate(TP, dAl, RHOP, mp, mdot, qrel)
            err6 = max(err6, abs(F(8) - mdot*Fc(i))/abs(mdot*Fc(i)))
            write(*,'(a,f4.1,a,es23.15,a,es23.15)') '  [INFO] CB6 f_ox ', fox(i), ': F(8) = ', F(8), &
                ', Beckstead mdot x F c = ', mdot*Fc(i)
        end do
        tol = 1.0e-15_R8
        pass = assert_lt('CB5 the cap retains xi nu of the metal burned: |F(9) + xi nu F(8)|/|xi nu F(8)|', err5, tol)
        ok = ok .and. pass
        call append_row('CB5_cap_growth', 'F9', err5, err5, 0._R8, 0._R8, tol, pass)
        tol = 3.0e-6_R8
        pass = assert_lt('CB6 burn rate = Beckstead on d_Al x F(f_ox) c, relative', err6, tol)
        ok = ok .and. pass
        call append_row('CB6_cap_rate', 'F8', err6, err6, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB5_CB6

    subroutine run_CB7(ok)
        !> the yield read through its slot: at yield 1, F(9) = -xi F(8)
        use IGLOO_particles, only: obj_particle
        use Lib_RHS,         only: setupRHS, packAuxVars, rhsBurnCarry, nauxvar, nauxstate
        logical, intent(inout) :: ok
        type(obj_particle) :: p
        real(R8), allocatable :: aux(:), auxst(:)
        real(R8) :: Z(9), F(9), gas(10), gasNodes(10,8), gasVert(3,8), mAl, err, tol
        logical  :: pf(7), pass
        integer  :: nAux, nS, nE
        call set_switches()
        p%cp = 1250._R8;  p%rho = RHOP
        p%Kburn = KBURN;  p%nBurn = NB;  p%betaPart = BETA;  p%Tign = TIGN;  p%qComb = QCOMB
        p%carryShare = 0.2_R8;  p%carryYield = 1._R8;  p%rhoCar = 3950._R8;  p%cpCar = 1887.6_R8
        p%cStretch = carryStretch(0.2_R8, 1._R8, NB)
        pf = .false.
        call setupRHS(8, 0, 0, 0, 0, 0, 1, pf, [real(R8)::], 0, 0._R8, nAux, nS, nE)
        allocate(aux(nauxvar), auxst(max(1, nauxstate)))
        call packAuxVars(p, nauxvar, aux)
        gas = [1.2_R8, 10._R8, 0._R8, 0._R8, 2000._R8, 1.8e-5_R8, 1.4_R8, 287._R8, 0.026_R8, XEFF]   ! slot 10: the gas's X
        gasNodes = spread(gas, 2, 8);  gasVert = 0._R8
        mAl = RHOP*PI/6._R8*D0**3
        Z = [0._R8, 0._R8, 0._R8, 10._R8, 0._R8, 0._R8, TP, mAl, 0.1_R8*mAl]
        auxst = 0._R8
        call rhsBurnCarry(9, 0._R8, Z, F, aux, nauxvar, auxst, max(1, nauxstate), gasNodes, gasVert, gas, 10, 8)
        err = abs(F(9) + 0.2_R8*F(8))/abs(0.2_R8*F(8))
        tol = 1.0e-15_R8
        pass = assert_lt('CB7 the yield is the row''s: at yield 1, |F(9) + xi F(8)|/|xi F(8)|', err, tol)
        ok = ok .and. pass
        call append_row('CB7_yield', 'F9', err, err, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB7

    subroutine run_CB8(ok)
        !> the energy flow of a capped parcel at 900 K: metal and cap at their own c_p and datum
        use IGLOO_particles, only: obj_particle
        logical, intent(inout) :: ok
        real(R8), parameter :: CAL = 1250._R8, HAL = -372687.5_R8, CRES = 1887.6_R8, HRES = -1.723894e7_R8
        real(R8), parameter :: T9 = 900._R8, NPD = 1.0e6_R8
        type(obj_particle) :: p
        real(R8) :: M, P3(3), E, mAl, mOx, v(3), Eref, err, tol
        logical  :: pass
        mAl = 2.0e-11_R8;  mOx = 1.5e-11_R8;  v = [10._R8, -2._R8, 1._R8]
        p%model = 8;  p%varCp = .false.;  p%solidSelect = 0
        p%cp = CAL;  p%hOff = HAL;  p%cpCar = CRES;  p%hOffCar = HRES
        allocate(p%stateVar(9))
        p%stateVar = [0._R8, 0._R8, 0._R8, v(1), v(2), v(3), T9, mAl, mOx]
        p%m = mAl + mOx;  p%npdot = NPD
        call p%computeSource(M, P3, E, [0._R8])
        Eref = NPD*(mAl*(CAL*T9 + HAL) + mOx*(CRES*T9 + HRES) + 0.5_R8*(mAl + mOx)*dot_product(v, v))
        err = abs(E - Eref)/abs(Eref)
        tol = 1.0e-14_R8
        pass = assert_lt('CB8 energy flow of a capped parcel = npdot (m_Al h_Al + m_ox h_res + m v^2/2), relative', &
                         err, tol)
        ok = ok .and. pass
        call append_row('CB8_cap_enthalpy', 'E', err, err, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB8

    subroutine run_CB9(ok)
        !> the lobe table against Gallier's exposed-surface factor at 2570 K, and its monotonicity
        logical, intent(inout) :: ok
        real(R8), parameter :: fp(10) = [0._R8, 0.01_R8, 0.1_R8, 0.3_R8, 0.5_R8, 0.7_R8, 0.9_R8, 0.99_R8, &
                                         0.999_R8, 1._R8]
        real(R8), parameter :: Fg(10) = [1.0000000000_R8, 0.9827270766_R8, 0.9262022266_R8, 0.8478748420_R8, &
                                         0.7756834778_R8, 0.6915082387_R8, 0.5616563064_R8, 0.4171621830_R8, &
                                         0.3581359139_R8, 0.3123823675_R8]
        real(R8) :: err, tol, prev, v
        logical  :: pass, mono
        integer  :: i
        err = 0._R8
        do i = 1, size(fp)
            err = max(err, abs(lobeF(fp(i)) - Fg(i)))
        end do
        tol = 3.0e-6_R8
        pass = assert_lt('CB9a lobeF vs Gallier F(f_ox) at ten points, absolute', err, tol)
        ok = ok .and. pass
        call append_row('CB9a_lobe_table', 'F', err, err, 0._R8, 0._R8, tol, pass)
        mono = .true.;  prev = lobeF(0._R8)
        do i = 1, 1000
            v = lobeF(real(i, R8)/1000._R8)
            mono = mono .and. v < prev
            prev = v
        end do
        if (mono) then; write(*,'(a)') '  [PASS] CB9b lobeF decreasing over 1001 points'
        else;           write(*,'(a)') '  [FAIL] CB9b lobeF decreasing over 1001 points'; end if
        ok = ok .and. mono
        call append_row('CB9b_lobe_monotone', 'F', 0._R8, 0._R8, 0._R8, 0._R8, 0._R8, mono)
    end subroutine run_CB9

    subroutine run_CB10(ok)
        !> the stretch at xi = 0.2, n = 1.8 against int_0^1 ds/F on Gallier's lobe
        logical, intent(inout) :: ok
        real(R8) :: c, err, tol
        logical  :: pass
        c = carryStretch(0.2_R8, NU_AL, 1.8_R8)
        err = abs(c - 1.397686_R8)/1.397686_R8
        tol = 1.0e-5_R8
        pass = assert_lt('CB10 carryStretch(0.2, 1.8) vs 1.397686, relative', err, tol)
        ok = ok .and. pass
        call append_row('CB10_stretch', 'c', err, err, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB10

    subroutine run_CB11(ok)
        !> the stretch with an initial carried mass (x0 = 0.1, rho_Al 2950, rho_res 3950) against (d_Al0/d_p0)^n int_0^1 ds/F
        logical, intent(inout) :: ok
        real(R8) :: c, err, tol
        logical  :: pass
        c = carryStretchX0(0.2_R8, NU_AL, 1.8_R8, 0.1_R8, 2950._R8, 3950._R8)
        err = abs(c - 1.388383_R8)/1.388383_R8
        tol = 1.0e-5_R8
        pass = assert_lt('CB11 carryStretchX0(0.2, 1.8, 0.1) vs 1.388383, relative', err, tol)
        ok = ok .and. pass
        call append_row('CB11_stretch_x0', 'c', err, err, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB11

    !> Gallier's law typed from tests/combustion/burn-box-cap-gallier/reference/: h(f_ox), and g from the
    !  least-squares line through Fig. 7's points, normalised at 70 um
    pure function law_h(f) result(h)
        real(R8), intent(in) :: f
        real(R8), parameter :: fx(6) = [0._R8, 0.1_R8, 0.3_R8, 0.5_R8, 0.7_R8, 0.9_R8]
        real(R8), parameter :: hv(6) = [0.069522_R8, 0.101342_R8, 0.150355_R8, 0.192828_R8, 0.280447_R8, 0.520769_R8]
        real(R8) :: h
        integer  :: k
        if (f <= fx(1)) then; h = hv(1); return; end if
        if (f >= fx(6)) then; h = hv(6); return; end if
        do k = 1, 5
            if (f <= fx(k+1)) exit
        end do
        h = hv(k) + (f - fx(k))/(fx(k+1) - fx(k))*(hv(k+1) - hv(k))
    end function law_h

    pure function law_g(d_um) result(g)
        real(R8), intent(in) :: d_um
        real(R8), parameter :: dx(6) = [20._R8, 50._R8, 70._R8, 100._R8, 220._R8, 400._R8]
        real(R8), parameter :: fp(6) = [7.8595_R8, 7.3922_R8, 6.9633_R8, 6.1459_R8, 3.2639_R8, 1.6087_R8]
        real(R8) :: g, a, b, d
        b = (6._R8*sum(dx*fp) - sum(dx)*sum(fp))/(6._R8*sum(dx*dx) - sum(dx)**2)
        a = (sum(fp) - b*sum(dx))/6._R8
        d = min(max(d_um, 20._R8), 400._R8)
        g = (a + b*d)/(a + b*70._R8)
    end function law_g

    subroutine run_CB12_CB13(ok)
        !> the law at its nodes, between them and past its ends, against law_g x law_h
        logical, intent(inout) :: ok
        real(R8), parameter :: fn(6) = [0._R8, 0.1_R8, 0.3_R8, 0.5_R8, 0.7_R8, 0.9_R8]
        real(R8), parameter :: hv(6) = [0.069522_R8, 0.101342_R8, 0.150355_R8, 0.192828_R8, 0.280447_R8, 0.520769_R8]
        real(R8), parameter :: dn(6) = [20._R8, 50._R8, 70._R8, 100._R8, 220._R8, 400._R8]
        real(R8), parameter :: fb(5) = [0.05_R8, 0.2_R8, 0.4_R8, 0.6_R8, 0.8_R8]
        real(R8), parameter :: db(4) = [30._R8, 85._R8, 160._R8, 310._R8]
        real(R8) :: err12a, err12b, err13a, err13b, x, y, tol
        logical  :: pass
        integer  :: i, j
        err12a = 0._R8; err12b = 0._R8; err13a = 0._R8; err13b = 0._R8
        do i = 1, 6
            err12a = max(err12a, abs(xiGallier(70.e-6_R8, fn(i)) - hv(i)))
            x = xiGallier(dn(i)*1.e-6_R8, 0._R8);  y = law_g(dn(i))*hv(1)
            err12b = max(err12b, abs(x - y)/y)
        end do
        do i = 1, size(fb)
            do j = 1, size(db)
                x = xiGallier(db(j)*1.e-6_R8, fb(i));  y = law_g(db(j))*law_h(fb(i))
                err13a = max(err13a, abs(x - y)/y)
            end do
        end do
        !> past the ends: f_ox 0.95 and 1 hold h(0.9); 10 um and 1 mm hold g(20) and g(400)
        x = xiGallier(70.e-6_R8, 0.95_R8);  err13b = max(err13b, abs(x - hv(6))/hv(6))
        x = xiGallier(70.e-6_R8, 1._R8);    err13b = max(err13b, abs(x - hv(6))/hv(6))
        x = xiGallier(10.e-6_R8, 0.3_R8);   y = law_g(20._R8)*hv(3);   err13b = max(err13b, abs(x - y)/y)
        x = xiGallier(1.e-3_R8, 0.3_R8);    y = law_g(400._R8)*hv(3);  err13b = max(err13b, abs(x - y)/y)
        write(*,'(a,2f10.6)') '  [INFO] CB13 g(20 um), g(400 um) = ', law_g(20._R8), law_g(400._R8)
        pass = assert_lt('CB12a the law at Fig. 11''s nodes, 70 um: exact', err12a, 1.0e-300_R8)
        ok = ok .and. pass
        call append_row('CB12a_law_h_nodes', 'xi', err12a, err12a, 0._R8, 0._R8, 0._R8, pass)
        tol = 1.0e-14_R8
        pass = assert_lt('CB12b the law at Fig. 7''s sizes, f_ox = 0: the regression line, relative', err12b, tol)
        ok = ok .and. pass
        call append_row('CB12b_law_g_nodes', 'xi', err12b, err12b, 0._R8, 0._R8, tol, pass)
        pass = assert_lt('CB13a the law between its nodes, relative', err13a, tol)
        ok = ok .and. pass
        call append_row('CB13a_law_between', 'xi', err13a, err13a, 0._R8, 0._R8, tol, pass)
        pass = assert_lt('CB13b the law past its ends: h(0.9), g(20 um), g(400 um), relative', err13b, tol)
        ok = ok .and. pass
        call append_row('CB13b_law_ends', 'xi', err13b, err13b, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB12_CB13

    subroutine run_CB14(ok)
        !> one production rhsBurnCarry per oxide fraction under the law (slot imLaw = 1), d_Al = 100 um
        use IGLOO_particles, only: obj_particle
        use Lib_RHS,         only: setupRHS, packAuxVars, nauxvar, nauxstate, rhsBurnCarry
        logical, intent(inout) :: ok
        real(R8), parameter :: fox(5) = [0._R8, 0.1_R8, 0.3_R8, 0.6_R8, 0.95_R8]
        type(obj_particle) :: p
        real(R8), allocatable :: aux(:), auxst(:)
        real(R8) :: Z(9), F(9), gas(10), gasNodes(10,8), gasVert(3,8), mAl, mOx, dAl, xi, err, tol
        logical  :: pf(7), pass
        integer  :: i, nAux, nS, nE
        call set_switches()
        p%cp = 1250._R8;  p%rho = RHOP
        p%Kburn = KBURN;  p%nBurn = NB;  p%betaPart = BETA;  p%Tign = TIGN;  p%qComb = QCOMB
        p%carryShare = 0._R8;  p%carryLaw = 1;  p%carryYield = NU_AL;  p%rhoCar = 3950._R8;  p%cpCar = 1887.6_R8
        p%cStretch = 1._R8
        pf = .false.
        call setupRHS(8, 0, 0, 0, 0, 0, 1, pf, [real(R8)::], 0, 0._R8, nAux, nS, nE)
        allocate(aux(nauxvar), auxst(max(1, nauxstate)))
        call packAuxVars(p, nauxvar, aux)
        gas = [1.2_R8, 10._R8, 0._R8, 0._R8, 2000._R8, 1.8e-5_R8, 1.4_R8, 287._R8, 0.026_R8, XEFF]   ! slot 10: the gas's X
        gasNodes = spread(gas, 2, 8);  gasVert = 0._R8
        err = 0._R8
        do i = 1, size(fox)
            mAl = RHOP*PI/6._R8*D0**3
            mOx = fox(i)/(1._R8 - fox(i))*mAl
            Z = [0._R8, 0._R8, 0._R8, 10._R8, 0._R8, 0._R8, TP, mAl, mOx]
            auxst = 0._R8
            call rhsBurnCarry(9, 0._R8, Z, F, aux, nauxvar, auxst, max(1, nauxstate), gasNodes, gasVert, gas, 10, 8)
            dAl = (6._R8*mAl/(PI*RHOP))**(1._R8/3._R8)
            xi  = law_g(dAl*1.e6_R8)*law_h(mOx/(mAl + mOx))
            err = max(err, abs(F(9) + xi*NU_AL*F(8))/abs(xi*NU_AL*F(8)))
        end do
        tol = 1.0e-14_R8
        pass = assert_lt('CB14 rhsBurnCarry under the law: |F(9) + xi(d_Al, f_ox) nu F(8)|/|xi nu F(8)|', err, tol)
        ok = ok .and. pass
        call append_row('CB14_law_cap_growth', 'F9', err, err, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB14

    subroutine run_CB15(ok)
        !> c and m_ox/m_p0 at burnout on the law's path (n 1.8, rho_Al 2950, rho_res 3950) against law_path.py
        logical, intent(inout) :: ok
        real(R8), parameter :: dp(2) = [30.e-6_R8, 200.e-6_R8], x0(2) = [0._R8, 0.1_R8]
        real(R8), parameter :: cRef(2) = [1.340399716_R8, 1.339190401_R8], zRef(2) = [0.327788513_R8, 0.372591084_R8]
        real(R8) :: c, z, errC, errZ, tol
        logical  :: pass
        integer  :: i
        errC = 0._R8; errZ = 0._R8
        do i = 1, 2
            call carryLawPath(dp(i), 1.8_R8, NU_AL, x0(i), 2950._R8, 3950._R8, c, z)
            errC = max(errC, abs(c - cRef(i))/cRef(i))
            errZ = max(errZ, abs(z - zRef(i))/zRef(i))
        end do
        tol = 1.0e-5_R8
        pass = assert_lt('CB15 carryLawPath vs law_path.py at 30 and 200 um (x0 0, 0.1): c, relative', errC, tol)
        ok = ok .and. pass
        call append_row('CB15a_law_stretch', 'c', errC, errC, 0._R8, 0._R8, tol, pass)
        !> the path holds no F: the typed nine digits
        tol = 1.0e-8_R8
        pass = assert_lt('CB15 carryLawPath vs law_path.py: m_ox/m_p0 at burnout, relative', errZ, tol)
        ok = ok .and. pass
        call append_row('CB15b_law_cap_end', 'z', errZ, errZ, 0._R8, 0._R8, tol, pass)
    end subroutine run_CB15

    !> Beckstead (2005) burn-time correlation at p=1 atm, T0=300 K, SI seconds out
    pure function tb_corr(aC, d_um, xeff_) result(t_s)
        real(R8), intent(in) :: aC, d_um, xeff_
        real(R8) :: t_s
        t_s = 1.e-3_R8 * aC * d_um**NB / (xeff_**1.0_R8 * 1._R8**0.1_R8 * 300._R8**0.2_R8)
    end function tb_corr

    !> CB2: particle mass m(t) over [0, 0.95 t_b]. production = RK4 of becksteadRate
    !  (same integrator as run_CB2), reference = closed-form (d0^n - Keff t)^(3/n).
    subroutine dump_CB2()
        integer, parameter :: np = 51, nsub = 400
        real(R8) :: x(np), ys(np, 2)
        real(R8) :: m, m0, t, dt, k1, k2, k3, k4
        integer  :: i, j
        m0 = RHOP*PI/6._R8*D0**3
        dt = 0.95_R8*tb/real((np-1)*nsub, R8)
        m  = m0; t = 0._R8
        x(1)    = 0._R8
        ys(1,1) = m0
        ys(1,2) = RHOP*PI/6._R8*d_of_t(0._R8)**3
        do i = 2, np
            do j = 1, nsub
                k1 = rate(m)
                k2 = rate(m + 0.5_R8*dt*k1)
                k3 = rate(m + 0.5_R8*dt*k2)
                k4 = rate(m + dt*k3)
                m  = m + dt/6._R8*(k1 + 2._R8*k2 + 2._R8*k3 + k4)
                t  = t + dt
            end do
            x(i)    = t
            ys(i,1) = m                                 ! production RK4 mass
            ys(i,2) = RHOP*PI/6._R8*d_of_t(t)**3        ! closed-form mass
        end do
        call dump_curve('combustion-beckstead', 'CB2', &
            'Beckstead burn: particle mass $m(t)$', '$t$ [s]', '$m$ [kg]', &
            'RK4 of becksteadRate|closed form $(d_0^n - K t)^{3/n}$', x, ys)
    end subroutine dump_CB2

    !> CB3: mdot(Tp) across the ignition gate. production = becksteadRate;
    !  reference = piecewise oracle (0 below T-ign, closed-form burn rate above).
    subroutine dump_CB3()
        integer, parameter :: np = 41
        real(R8) :: x(np), ys(np, 2)
        real(R8) :: Tp, mdot, qrel, mdot_cf
        integer  :: i
        mdot_cf = -(RHOP*PI*KBURN*XEFF**aXeff/(2._R8*NB))*D0**(3._R8-NB)
        do i = 1, np
            Tp = TIGN - 200._R8 + 400._R8*real(i-1,R8)/real(np-1,R8)
            call becksteadRate(Tp, D0, RHOP, mp, mdot, qrel)
            x(i)    = Tp
            ys(i,1) = mdot                                     ! production rate
            ys(i,2) = merge(0._R8, mdot_cf, Tp < TIGN)         ! piecewise oracle
        end do
        call dump_curve('combustion-beckstead', 'CB3', &
            'Beckstead ignition gate $\dot{m}(T_p)$', '$T_p$ [K]', '$\dot{m}$ [kg/s]', &
            'becksteadRate|piecewise oracle', x, ys)
    end subroutine dump_CB3

end program test_combustion
