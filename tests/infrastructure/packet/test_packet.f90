!> IGLOO_Mod_Packet: a parcel with every component distinct (NaN, -0.0, huge, a negative integer and both logicals
!  among them) packed and unpacked bit for bit in layout FULL; layout TA gives back its record; a wrong magic, a
!  length off by one word, stop (the refusals are the driver's modes); an unallocated and a zero-size array come back
!  unallocated and zero-size, over a target that holds them otherwise.
!  The target's logicals start opposite the sender's, so a logical the unpack skips differs.
program test_packet
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use IGLOO_particles,  only: obj_particle
  use IGLOO_Mod_Packet, only: pack_parcel, unpack_parcel, packet_words, PK_FULL, PK_TA, integrateCont, pack_cont, unpack_cont, PK_CONTWORDS
  use IGLOO_Mod_MPI,    only: mpi_init_env
  implicit none
  type(obj_particle) :: p, q, r, a, b
  type(integrateCont) :: c1, c2
  integer(I8) :: wc(PK_CONTWORDS)
  integer(I8), allocatable :: w(:)
  real(R8) :: x
  integer :: nbad, k
  character(len=16) :: mode
  nbad = 0
  call mpi_init_env()
  call get_command_argument(1, mode)
  x = 0._R8
  allocate(p%stateVar(10), p%oldstate(10), p%intE(3))
  do k = 1, 10
    p%stateVar(k) = 1.25_R8*k; p%oldstate(k) = -0.5_R8*k
  enddo
  p%intE = [huge(1._R8), -0._R8, ieee_value(1._R8, ieee_quiet_nan)]
  p%timeOld = 1.0625_R8*(-1)**1
  p%taU(1) = 2.0625_R8*(-1)**2
  p%taU(2) = 3.0625_R8*(-1)**3
  p%taU(3) = 4.0625_R8*(-1)**4
  p%taU(4) = 5.0625_R8*(-1)**5
  p%taU(5) = 6.0625_R8*(-1)**6
  p%taU(6) = 7.0625_R8*(-1)**7
  p%taU(7) = 8.0625_R8*(-1)**8
  p%taU0(1) = 9.0625_R8*(-1)**9
  p%taU0(2) = 10.0625_R8*(-1)**10
  p%taU0(3) = 11.0625_R8*(-1)**11
  p%taU0(4) = 12.0625_R8*(-1)**12
  p%taU0(5) = 13.0625_R8*(-1)**13
  p%taU0(6) = 14.0625_R8*(-1)**14
  p%taU0(7) = 15.0625_R8*(-1)**15
  p%m = 16.0625_R8*(-1)**16
  p%m0 = 17.0625_R8*(-1)**17
  p%n0 = 18.0625_R8*(-1)**18
  p%d = 19.0625_R8*(-1)**19
  p%tp = 20.0625_R8*(-1)**20
  p%hp = 21.0625_R8*(-1)**21
  p%mdot = 22.0625_R8*(-1)**22
  p%npdot = 23.0625_R8*(-1)**23
  p%npold = 24.0625_R8*(-1)**24
  p%npRef = 25.0625_R8*(-1)**25
  p%time = 26.0625_R8*(-1)**26
  p%Tstay = 27.0625_R8*(-1)**27
  p%deltaL = 28.0625_R8*(-1)**28
  p%brkupVar(1) = 29.0625_R8*(-1)**29
  p%brkupVar(2) = 30.0625_R8*(-1)**30
  p%brkupVar(3) = 31.0625_R8*(-1)**31
  p%angle = 32.0625_R8*(-1)**32
  p%Af = 33.0625_R8*(-1)**33
  p%exitCode = -34
  p%exitCell(1) = -35
  p%exitCell(2) = -36
  p%exitCell(3) = -37
  p%exitCell(4) = -38
  p%lkFail = .true.
  p%vImp(1) = 40.0625_R8*(-1)**40
  p%vImp(2) = 41.0625_R8*(-1)**41
  p%vImp(3) = 42.0625_R8*(-1)**42
  p%xi0(1) = 43.0625_R8*(-1)**43
  p%xi0(2) = 44.0625_R8*(-1)**44
  p%xi0(3) = 45.0625_R8*(-1)**45
  p%i(1) = -46
  p%i(2) = -47
  p%i(3) = -48
  p%i(4) = -49
  p%iold(1) = -50
  p%iold(2) = -51
  p%iold(3) = -52
  p%iold(4) = -53
  p%igas(1) = -54
  p%igas(2) = -55
  p%igas(3) = -56
  p%igasOld(1) = -57
  p%igasOld(2) = -58
  p%igasOld(3) = -59
  p%exitFace = -60
  p%gasExitFace = -61
  p%lost = .false.
  p%iInj(1) = -63
  p%iInj(2) = -64
  p%iInj(3) = -65
  p%iInj(4) = -66
  p%pInj(1) = 67.0625_R8*(-1)**67
  p%pInj(2) = 68.0625_R8*(-1)**68
  p%pInj(3) = 69.0625_R8*(-1)**69
  p%vInj(1) = 70.0625_R8*(-1)**70
  p%vInj(2) = 71.0625_R8*(-1)**71
  p%vInj(3) = 72.0625_R8*(-1)**72
  p%dInj = 73.0625_R8*(-1)**73
  p%tpInj = 74.0625_R8*(-1)**74
  p%mdotInj = 75.0625_R8*(-1)**75
  p%rngState = 76000000000007_I8
  p%fInj = -77
  p%Ninj = -78
  p%Ncell = -79
  p%ID = 80000000000007_I8
  p%parentID = 81000000000007_I8
  p%mID = -82
  p%gID = -83
  p%famID = -84
  p%gone = .true.
  p%wasin = .false.
  p%varCp = .true.
  p%varRho = .false.
  p%varMup = .true.
  p%varSig = .false.
  p%varPsat = .true.
  p%brkupEvent = .false.
  p%newborn = .true.
  p%shedChild = .false.
  p%evapSelect = -95
  p%brkupSelect = -96
  p%liqSelect = -97
  p%intfSelect = -98
  p%boilSelect = -99
  p%combSelect = -100
  p%solidSelect = -101
  p%solidPhase = -102
  p%fSolid = 103.0625_R8*(-1)**103
  p%model = -104
  p%neq = -105
  p%nOde = -106
  p%bodyAccum = .true.
  p%cp = 108.0625_R8*(-1)**108
  p%hOff = 109.0625_R8*(-1)**109
  p%rho = 110.0625_R8*(-1)**110
  p%sigma = 111.0625_R8*(-1)**111
  p%mup = 112.0625_R8*(-1)**112
  p%Mv = 113.0625_R8*(-1)**113
  p%Lv = 114.0625_R8*(-1)**114
  p%Tboil = 115.0625_R8*(-1)**115
  p%cpv = 116.0625_R8*(-1)**116
  p%Le = 117.0625_R8*(-1)**117
  p%LvMvOverRu = 118.0625_R8*(-1)**118
  p%invTboil = 119.0625_R8*(-1)**119
  p%alphaE = 120.0625_R8*(-1)**120
  p%kLiq = 121.0625_R8*(-1)**121
  p%muLiq = 122.0625_R8*(-1)**122
  p%Kburn = 123.0625_R8*(-1)**123
  p%nBurn = 124.0625_R8*(-1)**124
  p%betaPart = 125.0625_R8*(-1)**125
  p%carryShare = 126.0625_R8*(-1)**126
  p%carryYield = 127.0625_R8*(-1)**127
  p%carry0 = 128.0625_R8*(-1)**128
  p%carryLaw = -129
  p%Tign = 130.0625_R8*(-1)**130
  p%Tmelt = 131.0625_R8*(-1)**131
  p%hFus = 132.0625_R8*(-1)**132
  p%Tnuc = 133.0625_R8*(-1)**133
  p%cpSol = 134.0625_R8*(-1)**134
  p%rhoSol = 135.0625_R8*(-1)**135
  p%qComb = 136.0625_R8*(-1)**136
  p%dStop = 137.0625_R8*(-1)**137
  p%dBurn = 138.0625_R8*(-1)**138
  p%emissivity = 139.0625_R8*(-1)**139
  p%rhoCar = 140.0625_R8*(-1)**140
  p%cpCar = 141.0625_R8*(-1)**141
  p%hOffCar = 142.0625_R8*(-1)**142
  p%cStretch = 143.0625_R8*(-1)**143
  p%nShed = -144
  p%handTo = -145
  allocate(w(packet_words(p, PK_FULL)))
  call pack_parcel(p, 2, 3, PK_FULL, w)
  !> q's logicals the negation of p's: a logical the unpack leaves alone differs
  q%lkFail = .not. p%lkFail
  q%lost = .not. p%lost
  q%gone = .not. p%gone
  q%wasin = .not. p%wasin
  q%varCp = .not. p%varCp
  q%varRho = .not. p%varRho
  q%varMup = .not. p%varMup
  q%varSig = .not. p%varSig
  q%varPsat = .not. p%varPsat
  q%brkupEvent = .not. p%brkupEvent
  q%newborn = .not. p%newborn
  q%shedChild = .not. p%shedChild
  q%bodyAccum = .not. p%bodyAccum
  call unpack_parcel(w, q)
  if (any(transfer([p%timeOld], 0_I8, 1) /= transfer([q%timeOld], 0_I8, 1))) call bad('timeOld')
  if (any(transfer([p%taU], 0_I8, 7) /= transfer([q%taU], 0_I8, 7))) call bad('taU')
  if (any(transfer([p%taU0], 0_I8, 7) /= transfer([q%taU0], 0_I8, 7))) call bad('taU0')
  if (any(transfer([p%m], 0_I8, 1) /= transfer([q%m], 0_I8, 1))) call bad('m')
  if (any(transfer([p%m0], 0_I8, 1) /= transfer([q%m0], 0_I8, 1))) call bad('m0')
  if (any(transfer([p%n0], 0_I8, 1) /= transfer([q%n0], 0_I8, 1))) call bad('n0')
  if (any(transfer([p%d], 0_I8, 1) /= transfer([q%d], 0_I8, 1))) call bad('d')
  if (any(transfer([p%tp], 0_I8, 1) /= transfer([q%tp], 0_I8, 1))) call bad('tp')
  if (any(transfer([p%hp], 0_I8, 1) /= transfer([q%hp], 0_I8, 1))) call bad('hp')
  if (any(transfer([p%mdot], 0_I8, 1) /= transfer([q%mdot], 0_I8, 1))) call bad('mdot')
  if (any(transfer([p%npdot], 0_I8, 1) /= transfer([q%npdot], 0_I8, 1))) call bad('npdot')
  if (any(transfer([p%npold], 0_I8, 1) /= transfer([q%npold], 0_I8, 1))) call bad('npold')
  if (any(transfer([p%npRef], 0_I8, 1) /= transfer([q%npRef], 0_I8, 1))) call bad('npRef')
  if (any(transfer([p%time], 0_I8, 1) /= transfer([q%time], 0_I8, 1))) call bad('time')
  if (any(transfer([p%Tstay], 0_I8, 1) /= transfer([q%Tstay], 0_I8, 1))) call bad('Tstay')
  if (any(transfer([p%deltaL], 0_I8, 1) /= transfer([q%deltaL], 0_I8, 1))) call bad('deltaL')
  if (any(transfer([p%brkupVar], 0_I8, 3) /= transfer([q%brkupVar], 0_I8, 3))) call bad('brkupVar')
  if (any(transfer([p%angle], 0_I8, 1) /= transfer([q%angle], 0_I8, 1))) call bad('angle')
  if (any(transfer([p%Af], 0_I8, 1) /= transfer([q%Af], 0_I8, 1))) call bad('Af')
  if (any([p%exitCode] /= [q%exitCode])) call bad('exitCode')
  if (any([p%exitCell] /= [q%exitCell])) call bad('exitCell')
  if (any([p%lkFail] .neqv. [q%lkFail])) call bad('lkFail')
  if (any(transfer([p%vImp], 0_I8, 3) /= transfer([q%vImp], 0_I8, 3))) call bad('vImp')
  if (any(transfer([p%xi0], 0_I8, 3) /= transfer([q%xi0], 0_I8, 3))) call bad('xi0')
  if (any([p%i] /= [q%i])) call bad('i')
  if (any([p%iold] /= [q%iold])) call bad('iold')
  if (any([p%igas] /= [q%igas])) call bad('igas')
  if (any([p%igasOld] /= [q%igasOld])) call bad('igasOld')
  if (any([p%exitFace] /= [q%exitFace])) call bad('exitFace')
  if (any([p%gasExitFace] /= [q%gasExitFace])) call bad('gasExitFace')
  if (any([p%lost] .neqv. [q%lost])) call bad('lost')
  if (any([p%iInj] /= [q%iInj])) call bad('iInj')
  if (any(transfer([p%pInj], 0_I8, 3) /= transfer([q%pInj], 0_I8, 3))) call bad('pInj')
  if (any(transfer([p%vInj], 0_I8, 3) /= transfer([q%vInj], 0_I8, 3))) call bad('vInj')
  if (any(transfer([p%dInj], 0_I8, 1) /= transfer([q%dInj], 0_I8, 1))) call bad('dInj')
  if (any(transfer([p%tpInj], 0_I8, 1) /= transfer([q%tpInj], 0_I8, 1))) call bad('tpInj')
  if (any(transfer([p%mdotInj], 0_I8, 1) /= transfer([q%mdotInj], 0_I8, 1))) call bad('mdotInj')
  if (any([p%rngState] /= [q%rngState])) call bad('rngState')
  if (any([p%fInj] /= [q%fInj])) call bad('fInj')
  if (any([p%Ninj] /= [q%Ninj])) call bad('Ninj')
  if (any([p%Ncell] /= [q%Ncell])) call bad('Ncell')
  if (any([p%ID] /= [q%ID])) call bad('ID')
  if (any([p%parentID] /= [q%parentID])) call bad('parentID')
  if (any([p%mID] /= [q%mID])) call bad('mID')
  if (any([p%gID] /= [q%gID])) call bad('gID')
  if (any([p%famID] /= [q%famID])) call bad('famID')
  if (any([p%gone] .neqv. [q%gone])) call bad('gone')
  if (any([p%wasin] .neqv. [q%wasin])) call bad('wasin')
  if (any([p%varCp] .neqv. [q%varCp])) call bad('varCp')
  if (any([p%varRho] .neqv. [q%varRho])) call bad('varRho')
  if (any([p%varMup] .neqv. [q%varMup])) call bad('varMup')
  if (any([p%varSig] .neqv. [q%varSig])) call bad('varSig')
  if (any([p%varPsat] .neqv. [q%varPsat])) call bad('varPsat')
  if (any([p%brkupEvent] .neqv. [q%brkupEvent])) call bad('brkupEvent')
  if (any([p%newborn] .neqv. [q%newborn])) call bad('newborn')
  if (any([p%shedChild] .neqv. [q%shedChild])) call bad('shedChild')
  if (any([p%evapSelect] /= [q%evapSelect])) call bad('evapSelect')
  if (any([p%brkupSelect] /= [q%brkupSelect])) call bad('brkupSelect')
  if (any([p%liqSelect] /= [q%liqSelect])) call bad('liqSelect')
  if (any([p%intfSelect] /= [q%intfSelect])) call bad('intfSelect')
  if (any([p%boilSelect] /= [q%boilSelect])) call bad('boilSelect')
  if (any([p%combSelect] /= [q%combSelect])) call bad('combSelect')
  if (any([p%solidSelect] /= [q%solidSelect])) call bad('solidSelect')
  if (any([p%solidPhase] /= [q%solidPhase])) call bad('solidPhase')
  if (any(transfer([p%fSolid], 0_I8, 1) /= transfer([q%fSolid], 0_I8, 1))) call bad('fSolid')
  if (any([p%model] /= [q%model])) call bad('model')
  if (any([p%neq] /= [q%neq])) call bad('neq')
  if (any([p%nOde] /= [q%nOde])) call bad('nOde')
  if (any([p%bodyAccum] .neqv. [q%bodyAccum])) call bad('bodyAccum')
  if (any(transfer([p%cp], 0_I8, 1) /= transfer([q%cp], 0_I8, 1))) call bad('cp')
  if (any(transfer([p%hOff], 0_I8, 1) /= transfer([q%hOff], 0_I8, 1))) call bad('hOff')
  if (any(transfer([p%rho], 0_I8, 1) /= transfer([q%rho], 0_I8, 1))) call bad('rho')
  if (any(transfer([p%sigma], 0_I8, 1) /= transfer([q%sigma], 0_I8, 1))) call bad('sigma')
  if (any(transfer([p%mup], 0_I8, 1) /= transfer([q%mup], 0_I8, 1))) call bad('mup')
  if (any(transfer([p%Mv], 0_I8, 1) /= transfer([q%Mv], 0_I8, 1))) call bad('Mv')
  if (any(transfer([p%Lv], 0_I8, 1) /= transfer([q%Lv], 0_I8, 1))) call bad('Lv')
  if (any(transfer([p%Tboil], 0_I8, 1) /= transfer([q%Tboil], 0_I8, 1))) call bad('Tboil')
  if (any(transfer([p%cpv], 0_I8, 1) /= transfer([q%cpv], 0_I8, 1))) call bad('cpv')
  if (any(transfer([p%Le], 0_I8, 1) /= transfer([q%Le], 0_I8, 1))) call bad('Le')
  if (any(transfer([p%LvMvOverRu], 0_I8, 1) /= transfer([q%LvMvOverRu], 0_I8, 1))) call bad('LvMvOverRu')
  if (any(transfer([p%invTboil], 0_I8, 1) /= transfer([q%invTboil], 0_I8, 1))) call bad('invTboil')
  if (any(transfer([p%alphaE], 0_I8, 1) /= transfer([q%alphaE], 0_I8, 1))) call bad('alphaE')
  if (any(transfer([p%kLiq], 0_I8, 1) /= transfer([q%kLiq], 0_I8, 1))) call bad('kLiq')
  if (any(transfer([p%muLiq], 0_I8, 1) /= transfer([q%muLiq], 0_I8, 1))) call bad('muLiq')
  if (any(transfer([p%Kburn], 0_I8, 1) /= transfer([q%Kburn], 0_I8, 1))) call bad('Kburn')
  if (any(transfer([p%nBurn], 0_I8, 1) /= transfer([q%nBurn], 0_I8, 1))) call bad('nBurn')
  if (any(transfer([p%betaPart], 0_I8, 1) /= transfer([q%betaPart], 0_I8, 1))) call bad('betaPart')
  if (any(transfer([p%carryShare], 0_I8, 1) /= transfer([q%carryShare], 0_I8, 1))) call bad('carryShare')
  if (any(transfer([p%carryYield], 0_I8, 1) /= transfer([q%carryYield], 0_I8, 1))) call bad('carryYield')
  if (any(transfer([p%carry0], 0_I8, 1) /= transfer([q%carry0], 0_I8, 1))) call bad('carry0')
  if (any([p%carryLaw] /= [q%carryLaw])) call bad('carryLaw')
  if (any(transfer([p%Tign], 0_I8, 1) /= transfer([q%Tign], 0_I8, 1))) call bad('Tign')
  if (any(transfer([p%Tmelt], 0_I8, 1) /= transfer([q%Tmelt], 0_I8, 1))) call bad('Tmelt')
  if (any(transfer([p%hFus], 0_I8, 1) /= transfer([q%hFus], 0_I8, 1))) call bad('hFus')
  if (any(transfer([p%Tnuc], 0_I8, 1) /= transfer([q%Tnuc], 0_I8, 1))) call bad('Tnuc')
  if (any(transfer([p%cpSol], 0_I8, 1) /= transfer([q%cpSol], 0_I8, 1))) call bad('cpSol')
  if (any(transfer([p%rhoSol], 0_I8, 1) /= transfer([q%rhoSol], 0_I8, 1))) call bad('rhoSol')
  if (any(transfer([p%qComb], 0_I8, 1) /= transfer([q%qComb], 0_I8, 1))) call bad('qComb')
  if (any(transfer([p%dStop], 0_I8, 1) /= transfer([q%dStop], 0_I8, 1))) call bad('dStop')
  if (any(transfer([p%dBurn], 0_I8, 1) /= transfer([q%dBurn], 0_I8, 1))) call bad('dBurn')
  if (any(transfer([p%emissivity], 0_I8, 1) /= transfer([q%emissivity], 0_I8, 1))) call bad('emissivity')
  if (any(transfer([p%rhoCar], 0_I8, 1) /= transfer([q%rhoCar], 0_I8, 1))) call bad('rhoCar')
  if (any(transfer([p%cpCar], 0_I8, 1) /= transfer([q%cpCar], 0_I8, 1))) call bad('cpCar')
  if (any(transfer([p%hOffCar], 0_I8, 1) /= transfer([q%hOffCar], 0_I8, 1))) call bad('hOffCar')
  if (any(transfer([p%cStretch], 0_I8, 1) /= transfer([q%cStretch], 0_I8, 1))) call bad('cStretch')
  if (any([p%nShed] /= [q%nShed])) call bad('nShed')
  if (any([p%handTo] /= [q%handTo])) call bad('handTo')
  if (size(q%stateVar) /= size(p%stateVar)) call bad('stateVar size')
  if (any(transfer(p%stateVar, 0_I8, size(p%stateVar)) /= transfer(q%stateVar, 0_I8, size(q%stateVar)))) call bad('stateVar')
  if (size(q%oldstate) /= size(p%oldstate)) call bad('oldstate size')
  if (any(transfer(p%oldstate, 0_I8, size(p%oldstate)) /= transfer(q%oldstate, 0_I8, size(q%oldstate)))) call bad('oldstate')
  if (size(q%intE) /= size(p%intE)) call bad('intE size')
  if (any(transfer(p%intE, 0_I8, size(p%intE)) /= transfer(q%intE, 0_I8, size(q%intE)))) call bad('intE')
  !> TA: its record into a parcel whose arrays the slot set up
  allocate(r%stateVar(7), r%oldstate(7))
  deallocate(w); allocate(w(packet_words(p, PK_TA)))
  call pack_parcel(p, 1, 1, PK_TA, w)
  call unpack_parcel(w, r)
  if (any([p%ID] /= [r%ID])) call bad('TA ID')
  if (any([p%i] /= [r%i])) call bad('TA i')
  if (any([p%rngState] /= [r%rngState])) call bad('TA rngState')
  if (any(transfer([p%time], 0_I8, 1) /= transfer([r%time], 0_I8, 1))) call bad('TA time')
  if (any(transfer([p%npdot], 0_I8, 1) /= transfer([r%npdot], 0_I8, 1))) call bad('TA npdot')
  if (any(transfer([p%mdot], 0_I8, 1) /= transfer([r%mdot], 0_I8, 1))) call bad('TA mdot')
  if (any(transfer([p%m], 0_I8, 1) /= transfer([r%m], 0_I8, 1))) call bad('TA m')
  if (any(transfer([p%d], 0_I8, 1) /= transfer([r%d], 0_I8, 1))) call bad('TA d')
  if (any(transfer([p%taU], 0_I8, 7) /= transfer([r%taU], 0_I8, 7))) call bad('TA taU')
  if (any(transfer([p%taU0], 0_I8, 7) /= transfer([r%taU0], 0_I8, 7))) call bad('TA taU0')
  if (any(transfer([p%timeOld], 0_I8, 1) /= transfer([r%timeOld], 0_I8, 1))) call bad('TA timeOld')
  if (any([p%iold] /= [r%iold])) call bad('TA iold')
  if (any([p%igas] /= [r%igas])) call bad('TA igas')
  if (any([p%iInj] /= [r%iInj])) call bad('TA iInj')
  if (any([p%fInj] /= [r%fInj])) call bad('TA fInj')
  if (any(transfer(p%oldstate(1:6), 0_I8, 6) /= transfer(r%oldstate(1:6), 0_I8, 6))) call bad('TA oldstate')
  !> the continuation locals: distinct values, a NaN payload, -0.0, round trip bit for bit
  c1%valid = .true.
  c1%located = .true.
  c1%initialised = .true.
  c1%haveRow = .true.
  c1%crossedSeg = .true.
  c1%reflSeg = .true.
  c1%geoSilent = .true.
  c1%resBorn = .true.
  c1%iter = -1009
  c1%nCross = -1010
  c1%nStall = -1011
  c1%nRefl = -1012
  c1%nReflTot = -1013
  c1%nReflW = -1014
  c1%nWrap = -1015
  c1%segment = -1016
  c1%handed = -1017
  c1%tprint = 17.25_R8
  c1%wAcc = 18.25_R8
  c1%dNscat = 28.25_R8
  c1%tL = 19.25_R8
  c1%tRow = 20.25_R8
  c1%taup = 21.25_R8
  c1%posPrev = [(real(22*100 + k, R8) + 0.5_R8, k = 1, 3)]
  c1%posReflW = [(real(23*100 + k, R8) + 0.5_R8, k = 1, 3)]
  c1%xL = [(real(24*100 + k, R8) + 0.5_R8, k = 1, 3)]
  c1%svRow = [(real(25*100 + k, R8) + 0.5_R8, k = 1, 6)]
  c1%gasState = [(real(26*100 + k, R8) + 0.5_R8, k = 1, 10)]
  c1%gasState(10) = transfer(int(z'7FF8000000000123', I8), 0._R8); c1%xL(2) = -0._R8
  c1%aux = [(real(27*100 + k, R8) + 0.5_R8, k = 1, 35)]; c1%aux(35) = transfer(int(z'7FF8000000000456', I8), 0._R8)
  call pack_cont(c1, wc); call unpack_cont(wc, c2)
  if (c1%valid .neqv. c2%valid) call bad('cont valid')
  if (c1%located .neqv. c2%located) call bad('cont located')
  if (c1%initialised .neqv. c2%initialised) call bad('cont initialised')
  if (c1%haveRow .neqv. c2%haveRow) call bad('cont haveRow')
  if (c1%crossedSeg .neqv. c2%crossedSeg) call bad('cont crossedSeg')
  if (c1%reflSeg .neqv. c2%reflSeg) call bad('cont reflSeg')
  if (c1%geoSilent .neqv. c2%geoSilent) call bad('cont geoSilent')
  if (c1%resBorn .neqv. c2%resBorn) call bad('cont resBorn')
  if (c1%iter /= c2%iter) call bad('cont iter')
  if (c1%nCross /= c2%nCross) call bad('cont nCross')
  if (c1%nStall /= c2%nStall) call bad('cont nStall')
  if (c1%nRefl /= c2%nRefl) call bad('cont nRefl')
  if (c1%nReflTot /= c2%nReflTot) call bad('cont nReflTot')
  if (c1%nReflW /= c2%nReflW) call bad('cont nReflW')
  if (c1%nWrap /= c2%nWrap) call bad('cont nWrap')
  if (c1%segment /= c2%segment) call bad('cont segment')
  if (c1%handed /= c2%handed) call bad('cont handed')
  if (any(transfer([c1%tprint], 0_I8, 1) /= transfer([c2%tprint], 0_I8, 1))) call bad('cont tprint')
  if (any(transfer([c1%wAcc], 0_I8, 1) /= transfer([c2%wAcc], 0_I8, 1))) call bad('cont wAcc')
  if (any(transfer([c1%dNscat], 0_I8, 1) /= transfer([c2%dNscat], 0_I8, 1))) call bad('cont dNscat')
  if (any(transfer([c1%tL], 0_I8, 1) /= transfer([c2%tL], 0_I8, 1))) call bad('cont tL')
  if (any(transfer([c1%tRow], 0_I8, 1) /= transfer([c2%tRow], 0_I8, 1))) call bad('cont tRow')
  if (any(transfer([c1%taup], 0_I8, 1) /= transfer([c2%taup], 0_I8, 1))) call bad('cont taup')
  if (any(transfer([c1%posPrev], 0_I8, 3) /= transfer([c2%posPrev], 0_I8, 3))) call bad('cont posPrev')
  if (any(transfer([c1%posReflW], 0_I8, 3) /= transfer([c2%posReflW], 0_I8, 3))) call bad('cont posReflW')
  if (any(transfer([c1%xL], 0_I8, 3) /= transfer([c2%xL], 0_I8, 3))) call bad('cont xL')
  if (any(transfer([c1%svRow], 0_I8, 6) /= transfer([c2%svRow], 0_I8, 6))) call bad('cont svRow')
  if (any(transfer([c1%gasState], 0_I8, 10) /= transfer([c2%gasState], 0_I8, 10))) call bad('cont gasState')
  if (any(transfer([c1%aux], 0_I8, 35) /= transfer([c2%aux], 0_I8, 35))) call bad('cont aux')
  !> the allocation state: stateVar unallocated, oldstate zero-size, intE of 2, over a target holding the opposite
  allocate(a%oldstate(0), a%intE(2)); a%intE = [0.75_R8, -2.5_R8]
  allocate(b%stateVar(5), b%intE(7)); b%stateVar = 1._R8; b%intE = 1._R8
  if (allocated(w)) deallocate(w)
  allocate(w(packet_words(a, PK_FULL)))
  call pack_parcel(a, 1, 1, PK_FULL, w)
  call unpack_parcel(w, b)
  if (allocated(b%stateVar)) call bad('alloc stateVar: unallocated comes back allocated')
  if (.not. allocated(b%oldstate)) then
    call bad('alloc oldstate: zero-size comes back unallocated')
  elseif (size(b%oldstate) /= 0) then
    call bad('alloc oldstate: zero-size comes back of another size')
  endif
  if (.not. allocated(b%intE)) then
    call bad('alloc intE: comes back unallocated')
  elseif (size(b%intE) /= 2) then
    call bad('alloc intE: comes back of another size')
  elseif (any(transfer(b%intE, 0_I8, 2) /= transfer(a%intE, 0_I8, 2))) then
    call bad('alloc intE: its values')
  endif
  deallocate(w)
  allocate(w(packet_words(p, PK_TA)))
  call pack_parcel(p, 1, 1, PK_TA, w)
  if (trim(mode) == 'magic') then
    w(1) = w(1) + 1_I8; call unpack_parcel(w, r)
  elseif (trim(mode) == 'length') then
    w(3) = w(3) + 1_I8; call unpack_parcel(w, r)
  endif
  if (nbad > 0) then
    write(*,'(A,I0,A)') '[FAIL] packet round trip: ', nbad, ' component(s) differ'
    error stop 1
  endif
  write(*,'(A,I0,A)') '[PASS] packet round trip: 110 components (FULL) and 16 (TA) bit for bit, ', size(w), ' TA words'
contains
  subroutine bad(what)
    character(len=*), intent(in) :: what
    write(*,'(A)') '  differs: '//what
    nbad = nbad + 1
  end subroutine bad
end program test_packet
