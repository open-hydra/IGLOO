!> A parcel as one packet of 64-bit words, for the hand-over of a parcel between MPI ranks (IGLOO_Mod_Handover): every
!  component of obj_particle (layout FULL, the steady sweep), or the time-accurate record (layout TA); unpack gives the
!  packed values bit for bit. Header: magic, layout, length, material, group, then the allocatables' sizes (FULL).
module IGLOO_Mod_Packet
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64
  use IGLOO_particles, only: obj_particle
  use IGLOO_Mod_MPI,   only: mpi_abort_all
  implicit none
  private
  public :: pack_parcel, unpack_parcel, packet_words, packet_header, pack_cont, unpack_cont

  !> 'IGLOOPK1' as the first word; the layouts
  integer(I8), parameter, public :: PACKET_MAGIC = 3552021032674805577_I8
  integer, parameter, public :: PK_FULL = 2, PK_TA = 1
  !> Header words; fixed words of the FULL layout (every scalar and fixed-size array of obj_particle); words of TA
  integer, parameter, public :: PK_HEAD = 5
  integer, parameter, public :: PK_FIXED = 145, PK_TAWORDS = 44


  !> Steady block mode: the loop locals of a parcel integrate stopped at a rank face (Lib_Integration), restored by
  !  the rank that continues it (valid); located: a parcel handed at time 0, its first cell found (its
  !  initialisation goes on from there; initialised: a pinned parcel's injection state set too, on its injection
  !  cell's rank); neither: a parcel that starts its own integration. handed: the parcel's hand-overs so far (the
  !  time-0 one included; a newborn starts from its parent's count at its birth), whatever valid holds. aux: the
  !  auxiliary array integrate packs at the parcel's first entry (every slot of every model fits); dNscat: the
  !  scatter quantum wAcc counts in.
  type, public :: integrateCont
    logical  :: valid = .false.
    logical  :: located = .false.
    logical  :: initialised = .false.
    logical  :: haveRow = .false.
    logical  :: crossedSeg = .false.
    logical  :: reflSeg = .false.
    logical  :: geoSilent = .false.
    logical  :: resBorn = .false.
    integer  :: iter = 0
    integer  :: nCross = 0
    integer  :: nStall = 0
    integer  :: nRefl = 0
    integer  :: nReflTot = 0
    integer  :: nReflW = 0
    integer  :: nWrap = 0
    integer  :: segment = 0
    integer  :: handed = 0
    real(R8) :: tprint = 0._R8
    real(R8) :: wAcc = 0._R8
    real(R8) :: dNscat = 0._R8
    real(R8) :: tL = 0._R8
    real(R8) :: tRow = 0._R8
    real(R8) :: taup = 0._R8
    real(R8) :: posPrev(3) = 0._R8
    real(R8) :: posReflW(3) = 0._R8
    real(R8) :: xL(3) = 0._R8
    real(R8) :: svRow(6) = 0._R8
    real(R8) :: gasState(10) = 0._R8
    real(R8) :: aux(35) = 0._R8
  end type integrateCont
  integer, parameter, public :: PK_CONTWORDS = 83

contains

  !> The packet length [words] of parcel p in layout lay.
  pure integer function packet_words(p, lay) result(n)
    type(obj_particle), intent(in) :: p
    integer,            intent(in) :: lay
    if (lay == PK_TA) then
      n = PK_HEAD + PK_TAWORDS
    else
      n = PK_HEAD + 3 + PK_FIXED + asize(p%stateVar) + asize(p%oldstate) + asize(p%intE)
    endif
  contains
    pure integer function asize(a)
      real(R8), allocatable, intent(in) :: a(:)
      asize = 0
      if (allocated(a)) asize = size(a)
    end function asize
  end function packet_words

  !> Parcel p of material m, group g as the packet w(1:packet_words(p, lay)).
  subroutine pack_parcel(p, m, g, lay, w)
    type(obj_particle), intent(in)  :: p
    integer,            intent(in)  :: m, g, lay
    integer(I8),        intent(out) :: w(:)
    integer :: k
    if (size(w) /= packet_words(p, lay)) call mpi_abort_all('IGLOO: pack_parcel: the buffer is not the packet''s length')
    w(1) = PACKET_MAGIC; w(2) = int(lay, I8); w(3) = int(size(w), I8); w(4) = int(m, I8); w(5) = int(g, I8)
    k = PK_HEAD
    if (lay == PK_TA) then
      w(k+1) = p%ID; k = k + 1
      w(k+1:k+4) = int(p%i, I8); k = k + 4
      w(k+1) = p%rngState; k = k + 1
      w(k+1) = transfer(p%time, 0_I8); k = k + 1
      w(k+1) = transfer(p%npdot, 0_I8); k = k + 1
      w(k+1) = transfer(p%mdot, 0_I8); k = k + 1
      w(k+1) = transfer(p%m, 0_I8); k = k + 1
      w(k+1) = transfer(p%d, 0_I8); k = k + 1
      w(k+1:k+7) = transfer(p%taU, [0_I8], 7); k = k + 7
      w(k+1:k+7) = transfer(p%taU0, [0_I8], 7); k = k + 7
      w(k+1) = transfer(p%timeOld, 0_I8); k = k + 1
      w(k+1:k+4) = int(p%iold, I8); k = k + 4
      w(k+1:k+3) = int(p%igas, I8); k = k + 3
      w(k+1:k+4) = int(p%iInj, I8); k = k + 4
      w(k+1) = int(p%fInj, I8); k = k + 1
      w(k+1:k+6) = transfer(p%oldstate(1:6), [0_I8], 6); k = k + 6
      return
    endif
    !> the allocatables' sizes, -1 when unallocated (SIZE only of an allocated one)
    w(k+1:k+3) = -1_I8
    if (allocated(p%stateVar)) w(k+1) = size(p%stateVar, kind=I8)
    if (allocated(p%oldstate)) w(k+2) = size(p%oldstate, kind=I8)
    if (allocated(p%intE))     w(k+3) = size(p%intE, kind=I8)
    k = k + 3
    w(k+1) = transfer(p%timeOld, 0_I8); k = k + 1
    w(k+1:k+7) = transfer(p%taU, [0_I8], 7); k = k + 7
    w(k+1:k+7) = transfer(p%taU0, [0_I8], 7); k = k + 7
    w(k+1) = transfer(p%m, 0_I8); k = k + 1
    w(k+1) = transfer(p%m0, 0_I8); k = k + 1
    w(k+1) = transfer(p%n0, 0_I8); k = k + 1
    w(k+1) = transfer(p%d, 0_I8); k = k + 1
    w(k+1) = transfer(p%tp, 0_I8); k = k + 1
    w(k+1) = transfer(p%hp, 0_I8); k = k + 1
    w(k+1) = transfer(p%mdot, 0_I8); k = k + 1
    w(k+1) = transfer(p%npdot, 0_I8); k = k + 1
    w(k+1) = transfer(p%npold, 0_I8); k = k + 1
    w(k+1) = transfer(p%npRef, 0_I8); k = k + 1
    w(k+1) = transfer(p%time, 0_I8); k = k + 1
    w(k+1) = transfer(p%Tstay, 0_I8); k = k + 1
    w(k+1) = transfer(p%deltaL, 0_I8); k = k + 1
    w(k+1:k+3) = transfer(p%brkupVar, [0_I8], 3); k = k + 3
    w(k+1) = transfer(p%angle, 0_I8); k = k + 1
    w(k+1) = transfer(p%Af, 0_I8); k = k + 1
    w(k+1) = int(p%exitCode, I8); k = k + 1
    w(k+1:k+4) = int(p%exitCell, I8); k = k + 4
    w(k+1) = merge(1_I8, 0_I8, p%lkFail); k = k + 1
    w(k+1:k+3) = transfer(p%vImp, [0_I8], 3); k = k + 3
    w(k+1:k+3) = transfer(p%xi0, [0_I8], 3); k = k + 3
    w(k+1:k+4) = int(p%i, I8); k = k + 4
    w(k+1:k+4) = int(p%iold, I8); k = k + 4
    w(k+1:k+3) = int(p%igas, I8); k = k + 3
    w(k+1:k+3) = int(p%igasOld, I8); k = k + 3
    w(k+1) = int(p%exitFace, I8); k = k + 1
    w(k+1) = int(p%gasExitFace, I8); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%lost); k = k + 1
    w(k+1:k+4) = int(p%iInj, I8); k = k + 4
    w(k+1:k+3) = transfer(p%pInj, [0_I8], 3); k = k + 3
    w(k+1:k+3) = transfer(p%vInj, [0_I8], 3); k = k + 3
    w(k+1) = transfer(p%dInj, 0_I8); k = k + 1
    w(k+1) = transfer(p%tpInj, 0_I8); k = k + 1
    w(k+1) = transfer(p%mdotInj, 0_I8); k = k + 1
    w(k+1) = p%rngState; k = k + 1
    w(k+1) = int(p%fInj, I8); k = k + 1
    w(k+1) = int(p%Ninj, I8); k = k + 1
    w(k+1) = int(p%Ncell, I8); k = k + 1
    w(k+1) = p%ID; k = k + 1
    w(k+1) = p%parentID; k = k + 1
    w(k+1) = int(p%mID, I8); k = k + 1
    w(k+1) = int(p%gID, I8); k = k + 1
    w(k+1) = int(p%famID, I8); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%gone); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%wasin); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%varCp); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%varRho); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%varMup); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%varSig); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%varPsat); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%brkupEvent); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%newborn); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%shedChild); k = k + 1
    w(k+1) = int(p%evapSelect, I8); k = k + 1
    w(k+1) = int(p%brkupSelect, I8); k = k + 1
    w(k+1) = int(p%liqSelect, I8); k = k + 1
    w(k+1) = int(p%intfSelect, I8); k = k + 1
    w(k+1) = int(p%boilSelect, I8); k = k + 1
    w(k+1) = int(p%combSelect, I8); k = k + 1
    w(k+1) = int(p%solidSelect, I8); k = k + 1
    w(k+1) = int(p%solidPhase, I8); k = k + 1
    w(k+1) = transfer(p%fSolid, 0_I8); k = k + 1
    w(k+1) = int(p%model, I8); k = k + 1
    w(k+1) = int(p%neq, I8); k = k + 1
    w(k+1) = int(p%nOde, I8); k = k + 1
    w(k+1) = merge(1_I8, 0_I8, p%bodyAccum); k = k + 1
    w(k+1) = transfer(p%cp, 0_I8); k = k + 1
    w(k+1) = transfer(p%hOff, 0_I8); k = k + 1
    w(k+1) = transfer(p%rho, 0_I8); k = k + 1
    w(k+1) = transfer(p%sigma, 0_I8); k = k + 1
    w(k+1) = transfer(p%mup, 0_I8); k = k + 1
    w(k+1) = transfer(p%Mv, 0_I8); k = k + 1
    w(k+1) = transfer(p%Lv, 0_I8); k = k + 1
    w(k+1) = transfer(p%Tboil, 0_I8); k = k + 1
    w(k+1) = transfer(p%cpv, 0_I8); k = k + 1
    w(k+1) = transfer(p%Le, 0_I8); k = k + 1
    w(k+1) = transfer(p%LvMvOverRu, 0_I8); k = k + 1
    w(k+1) = transfer(p%invTboil, 0_I8); k = k + 1
    w(k+1) = transfer(p%alphaE, 0_I8); k = k + 1
    w(k+1) = transfer(p%kLiq, 0_I8); k = k + 1
    w(k+1) = transfer(p%muLiq, 0_I8); k = k + 1
    w(k+1) = transfer(p%Kburn, 0_I8); k = k + 1
    w(k+1) = transfer(p%nBurn, 0_I8); k = k + 1
    w(k+1) = transfer(p%betaPart, 0_I8); k = k + 1
    w(k+1) = transfer(p%carryShare, 0_I8); k = k + 1
    w(k+1) = transfer(p%carryYield, 0_I8); k = k + 1
    w(k+1) = transfer(p%carry0, 0_I8); k = k + 1
    w(k+1) = int(p%carryLaw, I8); k = k + 1
    w(k+1) = transfer(p%Tign, 0_I8); k = k + 1
    w(k+1) = transfer(p%Tmelt, 0_I8); k = k + 1
    w(k+1) = transfer(p%hFus, 0_I8); k = k + 1
    w(k+1) = transfer(p%Tnuc, 0_I8); k = k + 1
    w(k+1) = transfer(p%cpSol, 0_I8); k = k + 1
    w(k+1) = transfer(p%rhoSol, 0_I8); k = k + 1
    w(k+1) = transfer(p%qComb, 0_I8); k = k + 1
    w(k+1) = transfer(p%dStop, 0_I8); k = k + 1
    w(k+1) = transfer(p%dBurn, 0_I8); k = k + 1
    w(k+1) = transfer(p%emissivity, 0_I8); k = k + 1
    w(k+1) = transfer(p%rhoCar, 0_I8); k = k + 1
    w(k+1) = transfer(p%cpCar, 0_I8); k = k + 1
    w(k+1) = transfer(p%hOffCar, 0_I8); k = k + 1
    w(k+1) = transfer(p%cStretch, 0_I8); k = k + 1
    w(k+1) = int(p%nShed, I8); k = k + 1
    w(k+1) = int(p%handTo, I8); k = k + 1
    if (allocated(p%stateVar)) then
      w(k+1:k+size(p%stateVar)) = transfer(p%stateVar, [0_I8], size(p%stateVar)); k = k + size(p%stateVar)
    endif
    if (allocated(p%oldstate)) then
      w(k+1:k+size(p%oldstate)) = transfer(p%oldstate, [0_I8], size(p%oldstate)); k = k + size(p%oldstate)
    endif
    if (allocated(p%intE)) then
      w(k+1:k+size(p%intE)) = transfer(p%intE, [0_I8], size(p%intE)); k = k + size(p%intE)
    endif
  end subroutine pack_parcel

  !> The header of packet w: its layout, length, material and group (a word that is not the magic stops).
  subroutine packet_header(w, lay, n, m, g)
    integer(I8), intent(in)  :: w(:)
    integer,     intent(out) :: lay, n, m, g
    if (size(w) < PK_HEAD) call mpi_abort_all('IGLOO: packet_header: a packet shorter than its header')
    if (w(1) /= PACKET_MAGIC) call mpi_abort_all('IGLOO: packet_header: not a parcel packet (magic)')
    lay = int(w(2)); n = int(w(3)); m = int(w(4)); g = int(w(5))
  end subroutine packet_header

  !> Packet w into parcel p: layout FULL sets every component (p's allocatables re-allocated to the packed sizes);
  !  layout TA sets the time-accurate record only (the caller takes the slot, then rebuilds the primitives).
  subroutine unpack_parcel(w, p)
    integer(I8),        intent(in)    :: w(:)
    type(obj_particle), intent(inout) :: p
    integer :: k, lay, n, m, g, ns, no, ne
    call packet_header(w, lay, n, m, g)
    if (n /= size(w)) call mpi_abort_all('IGLOO: unpack_parcel: the packet is not its stated length')
    k = PK_HEAD
    if (lay == PK_TA) then
      p%ID = w(k+1); k = k + 1
      p%i = int(w(k+1:k+4)); k = k + 4
      p%rngState = w(k+1); k = k + 1
      p%time = transfer(w(k+1), 0._R8); k = k + 1
      p%npdot = transfer(w(k+1), 0._R8); k = k + 1
      p%mdot = transfer(w(k+1), 0._R8); k = k + 1
      p%m = transfer(w(k+1), 0._R8); k = k + 1
      p%d = transfer(w(k+1), 0._R8); k = k + 1
      p%taU = transfer(w(k+1:k+7), [0._R8], 7); k = k + 7
      p%taU0 = transfer(w(k+1:k+7), [0._R8], 7); k = k + 7
      p%timeOld = transfer(w(k+1), 0._R8); k = k + 1
      p%iold = int(w(k+1:k+4)); k = k + 4
      p%igas = int(w(k+1:k+3)); k = k + 3
      p%iInj = int(w(k+1:k+4)); k = k + 4
      p%fInj = int(w(k+1)); k = k + 1
      p%oldstate(1:6) = transfer(w(k+1:k+6), [0._R8], 6); k = k + 6
      return
    endif
    ns = int(w(k+1)); no = int(w(k+2)); ne = int(w(k+3)); k = k + 3
    p%timeOld = transfer(w(k+1), 0._R8); k = k + 1
    p%taU = transfer(w(k+1:k+7), [0._R8], 7); k = k + 7
    p%taU0 = transfer(w(k+1:k+7), [0._R8], 7); k = k + 7
    p%m = transfer(w(k+1), 0._R8); k = k + 1
    p%m0 = transfer(w(k+1), 0._R8); k = k + 1
    p%n0 = transfer(w(k+1), 0._R8); k = k + 1
    p%d = transfer(w(k+1), 0._R8); k = k + 1
    p%tp = transfer(w(k+1), 0._R8); k = k + 1
    p%hp = transfer(w(k+1), 0._R8); k = k + 1
    p%mdot = transfer(w(k+1), 0._R8); k = k + 1
    p%npdot = transfer(w(k+1), 0._R8); k = k + 1
    p%npold = transfer(w(k+1), 0._R8); k = k + 1
    p%npRef = transfer(w(k+1), 0._R8); k = k + 1
    p%time = transfer(w(k+1), 0._R8); k = k + 1
    p%Tstay = transfer(w(k+1), 0._R8); k = k + 1
    p%deltaL = transfer(w(k+1), 0._R8); k = k + 1
    p%brkupVar = transfer(w(k+1:k+3), [0._R8], 3); k = k + 3
    p%angle = transfer(w(k+1), 0._R8); k = k + 1
    p%Af = transfer(w(k+1), 0._R8); k = k + 1
    p%exitCode = int(w(k+1)); k = k + 1
    p%exitCell = int(w(k+1:k+4)); k = k + 4
    p%lkFail = w(k+1) /= 0_I8; k = k + 1
    p%vImp = transfer(w(k+1:k+3), [0._R8], 3); k = k + 3
    p%xi0 = transfer(w(k+1:k+3), [0._R8], 3); k = k + 3
    p%i = int(w(k+1:k+4)); k = k + 4
    p%iold = int(w(k+1:k+4)); k = k + 4
    p%igas = int(w(k+1:k+3)); k = k + 3
    p%igasOld = int(w(k+1:k+3)); k = k + 3
    p%exitFace = int(w(k+1)); k = k + 1
    p%gasExitFace = int(w(k+1)); k = k + 1
    p%lost = w(k+1) /= 0_I8; k = k + 1
    p%iInj = int(w(k+1:k+4)); k = k + 4
    p%pInj = transfer(w(k+1:k+3), [0._R8], 3); k = k + 3
    p%vInj = transfer(w(k+1:k+3), [0._R8], 3); k = k + 3
    p%dInj = transfer(w(k+1), 0._R8); k = k + 1
    p%tpInj = transfer(w(k+1), 0._R8); k = k + 1
    p%mdotInj = transfer(w(k+1), 0._R8); k = k + 1
    p%rngState = w(k+1); k = k + 1
    p%fInj = int(w(k+1)); k = k + 1
    p%Ninj = int(w(k+1)); k = k + 1
    p%Ncell = int(w(k+1)); k = k + 1
    p%ID = w(k+1); k = k + 1
    p%parentID = w(k+1); k = k + 1
    p%mID = int(w(k+1)); k = k + 1
    p%gID = int(w(k+1)); k = k + 1
    p%famID = int(w(k+1)); k = k + 1
    p%gone = w(k+1) /= 0_I8; k = k + 1
    p%wasin = w(k+1) /= 0_I8; k = k + 1
    p%varCp = w(k+1) /= 0_I8; k = k + 1
    p%varRho = w(k+1) /= 0_I8; k = k + 1
    p%varMup = w(k+1) /= 0_I8; k = k + 1
    p%varSig = w(k+1) /= 0_I8; k = k + 1
    p%varPsat = w(k+1) /= 0_I8; k = k + 1
    p%brkupEvent = w(k+1) /= 0_I8; k = k + 1
    p%newborn = w(k+1) /= 0_I8; k = k + 1
    p%shedChild = w(k+1) /= 0_I8; k = k + 1
    p%evapSelect = int(w(k+1)); k = k + 1
    p%brkupSelect = int(w(k+1)); k = k + 1
    p%liqSelect = int(w(k+1)); k = k + 1
    p%intfSelect = int(w(k+1)); k = k + 1
    p%boilSelect = int(w(k+1)); k = k + 1
    p%combSelect = int(w(k+1)); k = k + 1
    p%solidSelect = int(w(k+1)); k = k + 1
    p%solidPhase = int(w(k+1)); k = k + 1
    p%fSolid = transfer(w(k+1), 0._R8); k = k + 1
    p%model = int(w(k+1)); k = k + 1
    p%neq = int(w(k+1)); k = k + 1
    p%nOde = int(w(k+1)); k = k + 1
    p%bodyAccum = w(k+1) /= 0_I8; k = k + 1
    p%cp = transfer(w(k+1), 0._R8); k = k + 1
    p%hOff = transfer(w(k+1), 0._R8); k = k + 1
    p%rho = transfer(w(k+1), 0._R8); k = k + 1
    p%sigma = transfer(w(k+1), 0._R8); k = k + 1
    p%mup = transfer(w(k+1), 0._R8); k = k + 1
    p%Mv = transfer(w(k+1), 0._R8); k = k + 1
    p%Lv = transfer(w(k+1), 0._R8); k = k + 1
    p%Tboil = transfer(w(k+1), 0._R8); k = k + 1
    p%cpv = transfer(w(k+1), 0._R8); k = k + 1
    p%Le = transfer(w(k+1), 0._R8); k = k + 1
    p%LvMvOverRu = transfer(w(k+1), 0._R8); k = k + 1
    p%invTboil = transfer(w(k+1), 0._R8); k = k + 1
    p%alphaE = transfer(w(k+1), 0._R8); k = k + 1
    p%kLiq = transfer(w(k+1), 0._R8); k = k + 1
    p%muLiq = transfer(w(k+1), 0._R8); k = k + 1
    p%Kburn = transfer(w(k+1), 0._R8); k = k + 1
    p%nBurn = transfer(w(k+1), 0._R8); k = k + 1
    p%betaPart = transfer(w(k+1), 0._R8); k = k + 1
    p%carryShare = transfer(w(k+1), 0._R8); k = k + 1
    p%carryYield = transfer(w(k+1), 0._R8); k = k + 1
    p%carry0 = transfer(w(k+1), 0._R8); k = k + 1
    p%carryLaw = int(w(k+1)); k = k + 1
    p%Tign = transfer(w(k+1), 0._R8); k = k + 1
    p%Tmelt = transfer(w(k+1), 0._R8); k = k + 1
    p%hFus = transfer(w(k+1), 0._R8); k = k + 1
    p%Tnuc = transfer(w(k+1), 0._R8); k = k + 1
    p%cpSol = transfer(w(k+1), 0._R8); k = k + 1
    p%rhoSol = transfer(w(k+1), 0._R8); k = k + 1
    p%qComb = transfer(w(k+1), 0._R8); k = k + 1
    p%dStop = transfer(w(k+1), 0._R8); k = k + 1
    p%dBurn = transfer(w(k+1), 0._R8); k = k + 1
    p%emissivity = transfer(w(k+1), 0._R8); k = k + 1
    p%rhoCar = transfer(w(k+1), 0._R8); k = k + 1
    p%cpCar = transfer(w(k+1), 0._R8); k = k + 1
    p%hOffCar = transfer(w(k+1), 0._R8); k = k + 1
    p%cStretch = transfer(w(k+1), 0._R8); k = k + 1
    p%nShed = int(w(k+1)); k = k + 1
    p%handTo = int(w(k+1)); k = k + 1
    if (allocated(p%stateVar)) deallocate(p%stateVar)
    if (ns >= 0) then
      allocate(p%stateVar(ns))
      p%stateVar = transfer(w(k+1:k+ns), [0._R8], ns); k = k + ns
    endif
    if (allocated(p%oldstate)) deallocate(p%oldstate)
    if (no >= 0) then
      allocate(p%oldstate(no))
      p%oldstate = transfer(w(k+1:k+no), [0._R8], no); k = k + no
    endif
    if (allocated(p%intE)) deallocate(p%intE)
    if (ne >= 0) then
      allocate(p%intE(ne))
      p%intE = transfer(w(k+1:k+ne), [0._R8], ne); k = k + ne
    endif
    if (k /= n) call mpi_abort_all('IGLOO: unpack_parcel: the packet''s length does not match its layout')
  end subroutine unpack_parcel


  !> The continuation locals as PK_CONTWORDS words (reals by their bits, logicals 0/1).
  subroutine pack_cont(c, w)
    type(integrateCont), intent(in)  :: c
    integer(I8),         intent(out) :: w(PK_CONTWORDS)
    integer :: k
    k = 0
    k = k + 1; w(k) = merge(1_I8, 0_I8, c%valid)
    k = k + 1; w(k) = merge(1_I8, 0_I8, c%located)
    k = k + 1; w(k) = merge(1_I8, 0_I8, c%initialised)
    k = k + 1; w(k) = merge(1_I8, 0_I8, c%haveRow)
    k = k + 1; w(k) = merge(1_I8, 0_I8, c%crossedSeg)
    k = k + 1; w(k) = merge(1_I8, 0_I8, c%reflSeg)
    k = k + 1; w(k) = merge(1_I8, 0_I8, c%geoSilent)
    k = k + 1; w(k) = merge(1_I8, 0_I8, c%resBorn)
    k = k + 1; w(k) = int(c%iter, I8)
    k = k + 1; w(k) = int(c%nCross, I8)
    k = k + 1; w(k) = int(c%nStall, I8)
    k = k + 1; w(k) = int(c%nRefl, I8)
    k = k + 1; w(k) = int(c%nReflTot, I8)
    k = k + 1; w(k) = int(c%nReflW, I8)
    k = k + 1; w(k) = int(c%nWrap, I8)
    k = k + 1; w(k) = int(c%segment, I8)
    k = k + 1; w(k) = int(c%handed, I8)
    k = k + 1; w(k) = transfer(c%tprint, 0_I8)
    k = k + 1; w(k) = transfer(c%wAcc, 0_I8)
    k = k + 1; w(k) = transfer(c%dNscat, 0_I8)
    k = k + 1; w(k) = transfer(c%tL, 0_I8)
    k = k + 1; w(k) = transfer(c%tRow, 0_I8)
    k = k + 1; w(k) = transfer(c%taup, 0_I8)
    w(k+1:k+3) = transfer(c%posPrev, 0_I8, 3); k = k + 3
    w(k+1:k+3) = transfer(c%posReflW, 0_I8, 3); k = k + 3
    w(k+1:k+3) = transfer(c%xL, 0_I8, 3); k = k + 3
    w(k+1:k+6) = transfer(c%svRow, 0_I8, 6); k = k + 6
    w(k+1:k+10) = transfer(c%gasState, 0_I8, 10); k = k + 10
    w(k+1:k+35) = transfer(c%aux, 0_I8, 35); k = k + 35
  end subroutine pack_cont

  !> The continuation locals from pack_cont's words, bit for bit.
  subroutine unpack_cont(w, c)
    integer(I8),         intent(in)  :: w(PK_CONTWORDS)
    type(integrateCont), intent(out) :: c
    integer :: k
    k = 0
    k = k + 1; c%valid = w(k) /= 0_I8
    k = k + 1; c%located = w(k) /= 0_I8
    k = k + 1; c%initialised = w(k) /= 0_I8
    k = k + 1; c%haveRow = w(k) /= 0_I8
    k = k + 1; c%crossedSeg = w(k) /= 0_I8
    k = k + 1; c%reflSeg = w(k) /= 0_I8
    k = k + 1; c%geoSilent = w(k) /= 0_I8
    k = k + 1; c%resBorn = w(k) /= 0_I8
    k = k + 1; c%iter = int(w(k))
    k = k + 1; c%nCross = int(w(k))
    k = k + 1; c%nStall = int(w(k))
    k = k + 1; c%nRefl = int(w(k))
    k = k + 1; c%nReflTot = int(w(k))
    k = k + 1; c%nReflW = int(w(k))
    k = k + 1; c%nWrap = int(w(k))
    k = k + 1; c%segment = int(w(k))
    k = k + 1; c%handed = int(w(k))
    k = k + 1; c%tprint = transfer(w(k), 0._R8)
    k = k + 1; c%wAcc = transfer(w(k), 0._R8)
    k = k + 1; c%dNscat = transfer(w(k), 0._R8)
    k = k + 1; c%tL = transfer(w(k), 0._R8)
    k = k + 1; c%tRow = transfer(w(k), 0._R8)
    k = k + 1; c%taup = transfer(w(k), 0._R8)
    c%posPrev = transfer(w(k+1:k+3), 0._R8, 3); k = k + 3
    c%posReflW = transfer(w(k+1:k+3), 0._R8, 3); k = k + 3
    c%xL = transfer(w(k+1:k+3), 0._R8, 3); k = k + 3
    c%svRow = transfer(w(k+1:k+6), 0._R8, 6); k = k + 6
    c%gasState = transfer(w(k+1:k+10), 0._R8, 10); k = k + 10
    c%aux = transfer(w(k+1:k+35), 0._R8, 35); k = k + 35
  end subroutine unpack_cont
end module IGLOO_Mod_Packet
