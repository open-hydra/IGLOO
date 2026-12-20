!> ifx 2024.1 (-fiopenmp -auto-scalar) crashes on a main-program allocatable that an internal procedure references
module slot_order_vars
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  implicit none
  real(R8), allocatable :: aux(:)
end module slot_order_vars

program test_slot_order
    !
    ! The packed property slots of the right-hand sides. setupRHS lays out the auxiliary array
    ! (Lib_RHS ind_*), packAuxVars writes each per-material property at its slot, and the readers
    ! take two contiguous slices by their OWN named indices: the evaporation parameters
    ! aux(ind_Mv : ind_Mv+nep-1) as ep(iMv..imuLiq) of IGLOO_Lib_Evaporation (rhsEvaporation,
    ! rhsEvapBreakup), and the metal block aux(ind_mb : ind_mb+nmp-1) as mp(imKb..imQc) of
    ! IGLOO_Lib_Combustion (rhsBurn; imHf and imCps in rhsSolidification). Every property gets
    ! a distinct value, and every named read must return the property of that name.
    !
    !   S1  model 2 (CEM): the ten ep slots; nep = 10; the slice inside aux; ind_Lv.. agree with ep
    !   S2  model 4 (CEM + Reitz-Diwakar): the same ep slots
    !   S3  model 5 (Beckstead): the seventeen metal slots; nmp = nmetal = 17; the slice inside aux; slots
    !       1-9 the burn law's and solidification's, 10-13 the carried material's (its density, heat
    !       capacity, the stretch, the law of the share kept), 14-16 direct's (latent heat, the stop
    !       diameter, the flag of the law), 17 the carried material's yield, appended last
    !   S4  model 6 (solidification): the same metal block, h-fus and cp-solid where its RHS reads them
    !
    use, intrinsic :: iso_fortran_env, only: R8 => real64
    use IGLOO_particles,       only: obj_particle
    use Lib_RHS,               only: setupRHS, packAuxVars, nauxvar, nmetal, ind_mb, &
                                     ind_Mv, ind_Lv, ind_Cv, ind_Le, ind_Yi, ind_e1, ind_e2, ind_e3, ind_e4, ind_e5
    use IGLOO_Lib_Evaporation, only: nep, iMv, iLv, icpv, iLe, iYinf, iLvMvOverRu, iinvTboil, &
                                     ialphaE, ikLiq, imuLiq
    use IGLOO_Lib_Combustion,  only: nmp, imKb, imN, imXe, imBeta, imShare, imTig, imHf, imCps, imQc, imRhoC, imCpC, imStr, imYld, &
                                     imLaw, imLv, imDr, imDir
    use slot_order_vars
    implicit none

    type(obj_particle)    :: p
    logical  :: propFlags(7)
    integer  :: nAux, nAuxSt, nEvV, nbad

    nbad = 0
    propFlags = .false.
    !> distinct values, one per property
    p%cp = 1.0_R8;  p%rho = 2.0_R8;  p%m = 3.0_R8;  p%d = 4.0_R8;  p%mdot = 5.0_R8
    p%sigma = 6.0_R8;  p%mup = 7.0_R8
    p%Mv = 101._R8;  p%Lv = 102._R8;  p%cpv = 103._R8;  p%Le = 104._R8
    p%LvMvOverRu = 106._R8;  p%invTboil = 107._R8;  p%alphaE = 108._R8;  p%kLiq = 109._R8
    p%muLiq = 110._R8
    p%Kburn = 201._R8;  p%nBurn = 202._R8;  p%betaPart = 204._R8
    p%carryShare = 205._R8;  p%Tign = 206._R8;  p%hFus = 207._R8;  p%cpSol = 208._R8;  p%qComb = 209._R8
    p%rhoCar = 210._R8;  p%cpCar = 211._R8;  p%cStretch = 212._R8;  p%carryLaw = 213;  p%dStop = 214._R8
    p%carryYield = 215._R8

    ! ---- S1, S2: the evaporation slice --------------------------------------------------------
    call setupRHS(2, 0, 2, 0, 0, 0, 0, propFlags, [real(R8)::], 0, 0._R8, nAux, nAuxSt, nEvV)
    call pack()
    call check(nep == 10, 'S1 nep = 10 evaporation slots', nbad)
    call checkEvap('S1 model 2')
    call setupRHS(4, 2, 2, 0, 0, 0, 0, propFlags, [0._R8], 1, 1._R8, nAux, nAuxSt, nEvV)
    call pack()
    call checkEvap('S2 model 4')

    ! ---- S3, S4: the metal block ----------------------------------------------------------------
    call setupRHS(5, 0, 0, 0, 0, 0, 1, propFlags, [real(R8)::], 0, 0._R8, nAux, nAuxSt, nEvV)
    call pack()
    call check(nmp == nmetal .and. nmp == 17, 'S3 nmp = nmetal = 17 metal slots', nbad)
    call checkMetal('S3 model 5')
    call setupRHS(6, 0, 0, 0, 0, 0, 0, propFlags, [real(R8)::], 0, 0._R8, nAux, nAuxSt, nEvV)
    call pack()
    call checkMetal('S4 model 6')
    call check(aux(ind_mb+imHf-1) == p%hFus .and. aux(ind_mb+imCps-1) == p%cpSol, &
               'S4 model 6: h-fus and cp-solid where rhsSolidification reads them', nbad)

    write(*,*)
    if (nbad == 0) then
        write(*,'(A)') '[PASS] test_slot_order: every property is read by its own name'
    else
        write(*,'(A,I0,A)') '[FAIL] test_slot_order: ', nbad, ' check(s) failed'
        error stop 1
    endif

contains

    subroutine pack()
        if (allocated(aux)) deallocate(aux)
        allocate(aux(nauxvar))
        call packAuxVars(p, nauxvar, aux)
    end subroutine pack

    !> ep(name) = aux(ind_Mv + name - 1) for the ten names; the slice lies inside aux; the
    !  separately named ind_Lv .. ind_e5 point at the same slots.
    subroutine checkEvap(tag)
        character(len=*), intent(in) :: tag
        real(R8) :: ep(nep)
        call check(ind_Mv > 0 .and. ind_Mv + nep - 1 <= nauxvar, tag//': the ep slice lies inside aux', nbad)
        if (.not. (ind_Mv > 0 .and. ind_Mv + nep - 1 <= nauxvar)) return
        ep = aux(ind_Mv:ind_Mv+nep-1)
        call check(ep(iMv) == p%Mv .and. ep(iLv) == p%Lv .and. ep(icpv) == p%cpv .and. ep(iLe) == p%Le &
                   .and. ep(iYinf) == 0._R8, tag//': ep Mv, Lv, cpv, Le; Yinf 0 (the gas''s, set at each evaluation)', nbad)
        call check(ep(iLvMvOverRu) == p%LvMvOverRu .and. ep(iinvTboil) == p%invTboil .and. &
                   ep(ialphaE) == p%alphaE .and. ep(ikLiq) == p%kLiq .and. ep(imuLiq) == p%muLiq, &
                   tag//': ep LvMv/Ru, 1/Tboil, alpha-e, k-liq, mu-liq', nbad)
        call check(all([ind_Lv, ind_Cv, ind_Le, ind_Yi, ind_e1, ind_e2, ind_e3, ind_e4, ind_e5] - ind_Mv + 1 == &
                       [iLv, icpv, iLe, iYinf, iLvMvOverRu, iinvTboil, ialphaE, ikLiq, imuLiq]), &
                   tag//': ind_Lv..ind_e5 name the same slots as ep', nbad)
        if (nbad > 0) write(*,'(A,10F7.1)') '        ep = ', ep
    end subroutine checkEvap

    !> mp(name) = aux(ind_mb + name - 1) for the sixteen names; the slice lies inside aux.
    subroutine checkMetal(tag)
        character(len=*), intent(in) :: tag
        real(R8) :: mp(nmp)
        call check(ind_mb > 0 .and. ind_mb + nmp - 1 <= nauxvar, tag//': the metal slice lies inside aux', nbad)
        if (.not. (ind_mb > 0 .and. ind_mb + nmp - 1 <= nauxvar)) return
        mp = aux(ind_mb:ind_mb+nmp-1)
        call check(mp(imKb) == p%Kburn .and. mp(imN) == p%nBurn .and. mp(imXe) == 0._R8 .and. &
                   mp(imBeta) == p%betaPart .and. mp(imShare) == p%carryShare .and. mp(imQc) == p%qComb, &
                   tag//': mp K-burn, n-burn, X 0 (the gas''s, set at each evaluation), beta-part, xi-cap, q-comb', nbad)
        call check(mp(imTig) == p%Tign .and. mp(imHf) == p%hFus .and. mp(imCps) == p%cpSol, &
                   tag//': mp T-ign, h-fus, cp-solid', nbad)
        call check(imRhoC == 10 .and. imCpC == 11 .and. imStr == 12 .and. mp(imRhoC) == p%rhoCar .and. &
                   mp(imCpC) == p%cpCar .and. mp(imStr) == p%cStretch, &
                   tag//': mp the cap at slots 10-12: product density, heat capacity, stretch', nbad)
        call check(imLaw == 13 .and. mp(imLaw) == real(p%carryLaw, R8), tag//': mp the law of the retained fraction at slot 13', &
                   nbad)
        call check(imLv == 14 .and. imDr == 15 .and. imDir == 16 .and. mp(imLv) == p%Lv .and. mp(imDr) == p%dStop .and. &
                   mp(imDir) == 0._R8, tag//': mp direct at slots 14-16: latent heat, stop diameter, the flag (0: not direct)', &
                   nbad)
        call check(imYld == 17 .and. mp(imYld) == p%carryYield, tag//': mp the carried material''s yield at slot 17', nbad)
        if (nbad > 0) write(*,'(A,17F7.1)') '        mp = ', mp
    end subroutine checkMetal

    subroutine check(cond, name, nbad)
        logical,          intent(in)    :: cond
        character(len=*), intent(in)    :: name
        integer,          intent(inout) :: nbad
        if (cond) then
            write(*,'(a,a)') '  [PASS] ', name
        else
            write(*,'(a,a)') '  [FAIL] ', name
            nbad = nbad + 1
        end if
    end subroutine check

end program test_slot_order
