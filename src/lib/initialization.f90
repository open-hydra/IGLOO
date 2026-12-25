!> Particle pinning (injection placement) and accumulator zeroing.
module IGLOO_IC
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private :: real64

  !> Bucket count above which pinGridInit doubles the bucket edge.
  integer, parameter :: NBMAX = 2**24

  !> Uniform bucket grid over the points one pin_particles_bc_ds call pins (the minimum-distance search set).
  type, public :: pinGrid
    real(real64) :: lo(3) = 0._real64, h = 0._real64, L = 0._real64  !> origin, bucket edge, largest |coordinate| [m]
    integer      :: nb(3) = 0                                        !> buckets per direction
    integer, allocatable :: head(:), next(:)                         !> first point of a bucket (0: none); next in it
  end type pinGrid

contains

!> Sizes g over the box [lo, hi] at bucket edge h, doubled until it holds at most NBMAX buckets, for nmax points.
subroutine pinGridInit(g, lo, hi, h, nmax)
  implicit none
  type(pinGrid), intent(out) :: g
  real(real64),  intent(in)  :: lo(3), hi(3), h
  integer,       intent(in)  :: nmax

  g%lo = lo
  g%h  = h
  g%L  = maxval(abs([lo, hi]))
  do
    if (all((hi - lo)/g%h < real(NBMAX, real64))) then
      g%nb = max(1, ceiling((hi - lo)/g%h))
      if (product(real(g%nb, real64)) <= real(NBMAX, real64)) exit
    endif
    g%h = 2._real64*g%h
  enddo
  allocate(g%head(product(g%nb)), source=0)
  allocate(g%next(nmax))
end subroutine pinGridInit

!> Bucket of coordinate x along direction c: floor((x - lo)/h) + 1, clamped to 1..nb.
pure integer function pinGridBucket(g, x, c)
  implicit none
  type(pinGrid), intent(in) :: g
  real(real64),  intent(in) :: x
  integer,       intent(in) :: c
  real(real64) :: t

  t = (x - g%lo(c))/g%h
  if (.not. (t >= 1._real64)) then
    pinGridBucket = 1
  elseif (t >= real(g%nb(c), real64)) then
    pinGridBucket = g%nb(c)
  else
    pinGridBucket = int(t) + 1
  endif
end function pinGridBucket

!> Files point ip, at p, in its bucket.
subroutine pinGridAdd(g, ip, p)
  implicit none
  type(pinGrid), intent(inout) :: g
  integer,       intent(in)    :: ip
  real(real64),  intent(in)    :: p(3)
  integer :: ib

  ib = pinGridBucket(g, p(1), 1) + g%nb(1)*(pinGridBucket(g, p(2), 2) - 1 + g%nb(2)*(pinGridBucket(g, p(3), 3) - 1))
  g%next(ip) = g%head(ib)
  g%head(ib) = ip
end subroutine pinGridAdd

!> Whether p lies at least R/2 from every point filed in g (Inj holds their coordinates).
logical function pinGridFar(g, Inj, R, p)
  implicit none
  type(pinGrid), intent(in) :: g
  real(real64),  intent(in) :: Inj(:,:), R, p(3)
  real(real64) :: r2, mg
  integer :: blo(3), bhi(3), c, i1, i2, i3, q

  r2 = R/2
  mg = max(1.e-6_real64*r2, 64._real64*epsilon(1._real64)*g%L)   !> covers the rounding of the query range
  do c = 1, 3
    blo(c) = pinGridBucket(g, p(c) - r2 - mg, c)
    bhi(c) = pinGridBucket(g, p(c) + r2 + mg, c)
  enddo
  pinGridFar = .false.
  do i3 = blo(3), bhi(3); do i2 = blo(2), bhi(2); do i1 = blo(1), bhi(1)
    q = g%head(i1 + g%nb(1)*(i2 - 1 + g%nb(2)*(i3 - 1)))
    do while (q > 0)
      if (norm2(p-Inj(:,q))<(R/2)) return
      q = g%next(q)
    enddo
  enddo; enddo; enddo
  pinGridFar = .true.
end function pinGridFar

!> Pins the group's injection particles: boundary-centred, boundary-spaced (ds / mdotMax) or
!  at assigned positions (DB and assigned streams).
subroutine pin_particles(group, block, gas, method, pos0,vel,temp,mdot,diam,fam,npart)
  use IGLOO_variables,    only: ds, mdotMax, dsSwitch
  use IGLOO_RayFaceIntersection3D
  use IGLOO_data_phases, only: obj_group
  use IGLOO_data_block, only: obj_block, obj_flowblock
  implicit none
  type(obj_block),     intent(inout) :: block(:)   !> inout: pin_particles_bc_ds writes cell%nInj
  type(obj_flowblock), intent(in)    :: gas(:)
  type(obj_group),     intent(inout) :: group
  character(len=2), intent(in)    :: method
  real(8), intent(in)    :: mdot(:), diam(:), temp(:)
  real(8), intent(in)    :: pos0(:,:), vel(:,:)
  integer, intent(in)    :: fam
  integer, intent(out)   :: npart
  integer                :: np

  if     (method=='FB' .and. ds==0.0 .and. mdotMax==0.0 .and. .not.dsSwitch) then
    call pin_particles_bc_center(group,block,fam,npart)
  elseif (method=='FB') then
    call pin_particles_bc_ds(group,block,gas,fam,npart)
  else
    npart = size(pos0,1)
    if (npart==0) then
      error stop ( '[ERROR] NO PARTICLES INJECTED!' )
    endif
    allocate(group%particle(1:npart))
      do np = 1, npart
        associate(part => group%particle(np))
        part%ID = np
        part%pInj = pos0(np,:)
        part%iInj = [0,0,0,0]
        part%iold = [0,0,0,0]
        !> Only the *Inj capture is written here; reset_state fans it out to the live fields.
        part%mdotInj = mdot(np)
        part%dInj    = diam(np)
        part%tpInj   = temp(np)
        part%vInj = vel(np,:)   ! stateVar not yet allocated here; handed off in integrate's init
        end associate
      enddo
  endif

contains

  !> One particle every fsample injection cells, at the centre of the injection face, eps inside it along the
  !  normal. The centre of a warped face (the mean of its four vertices) lies off the two triangle planes of the
  !  containment test: where the face bulges outwards the point so placed is outside its injection cell, and no
  !  cell holds it. It is then moved further in along the normal, past the nearer triangle plane, until the
  !  injection cell's test accepts it (3D; a plane face keeps its point, and so does a point that the move does
  !  not bring in: the cell rejects it through another face, and integrate's search places it).
  subroutine pin_particles_bc_center(group, block, fam, npart)
    use IGLOO_variables, only: fsample, mesh2D
    use IGLOO_Lib_Statistics, only: sampleDiameter
    implicit none
    type(obj_block),  intent(in)    :: block(:)
    type(obj_group),  intent(inout) :: group
    integer, intent(in)  :: fam
    integer, intent(out) :: npart
    integer  :: nn, p
    integer  :: nb, b, f, m, n, i, j, k, it, nWarp
    real(8), parameter :: eps=1.0e-8_R8
    real(8) :: vert(3,8), q(3)
    logical :: held

    write(*,*)
    write(*,'(A,I3,A)')'  Placing particles at the bounday every', fsample ,' cells...'

    nb = size(block)
    npart = 0
    nn = 0                  !> no initializers above: those give implicit SAVE
    p  = 0
    do b = 1, nb; do f = 1, 6
      associate(face => block(b)%face(f))
      do m = 1, face%Nm; do n = 1, face%Nn
          if (isInj(face%cell(m,n)%bcdef)) then
              nn = nn+1
            if (mod(nn,fsample)==0) npart = npart+1
          endif
      enddo; enddo
      end associate
    enddo; enddo
    allocate(group%particle(1:npart))
    associate(particle => group%particle)
    nn = 0; nWarp = 0
    do b = 1, nb; do f = 1, 6
      associate(face => block(b)%face(f))
      do m = 1, face%Nm; do n = 1, face%Nn
        if (isInj(face%cell(m,n)%bcdef)) then
            nn = nn+1
          if (mod(nn,fsample)==0) then
            p = p+1
            call block(b)%fmn2ijk(f,m,n,i,j,k)
            particle(p)%ID = p
            particle(p)%pInj = face%cell(m,n)%center - eps*face%cell(m,n)%normal
            if (.not. mesh2D) then
              call block(b)%getVertices([i,j,k], vert)
              if (.not. isPointInsideHexahedron12(particle(p)%pInj, vert)) then
                q = particle(p)%pInj; held = .false.
                do it = 1, 8
                  q = q - (1.05_R8*cellOutDistance(q, vert, .false.) + eps)*face%cell(m,n)%normal
                  held = isPointInsideHexahedron12(q, vert)
                  if (held) exit
                enddo
                if (held) then
                  particle(p)%pInj = q
                  nWarp = nWarp + 1
                endif
              endif
            endif
            particle(p)%iInj = [b, i, j, k]
            particle(p)%fInj = f
            particle(p)%Ninj = 1
            particle(p)%dInj = sampleDiameter( 2._R8*face%cell(m,n)%properties(fam,6), &  ! dp = 2*rp
                                                     face%cell(m,n)%properties(fam,7), &  ! sigmap
                                               nint( face%cell(m,n)%properties(fam,8) ) ) ! law code
          endif
        endif
      enddo; enddo
      end associate
    enddo; enddo
    end associate
    if (nWarp > 0) write(*,'(A,I0,A)') '  ', nWarp, &
      ' injection point(s) behind a warped face: moved in along the normal until the injection cell holds them'
  end subroutine pin_particles_bc_center

end subroutine pin_particles


!> Pins one or more particles per inflow boundary cell at a spacing set by compute_ds:
!  2D faces use an in-plane circle/line sweep, 3D faces an advancing-front hexagonal packing.
subroutine pin_particles_bc_ds(group, block, gas, fam, npart)
  use, intrinsic :: iso_fortran_env, only : R8 => real64
  use IGLOO_variables, only: ds, mdotMax, nb, pi
  use IGLOO_RayFaceIntersection3D, only: isPointInsideHexahedron12, isInsideHex12Fast, precomputeHex12
  use IGLOO_VectorModule, only: rotateVector
  use IGLOO_Lib_Statistics, only: sampleDiameter
  use IGLOO_data_phases, only: obj_group
  use IGLOO_data_block,  only: obj_block, obj_flowblock
  implicit none
  type(obj_block),     intent(inout) :: block(:)
  type(obj_flowblock), intent(in)    :: gas(:)
  type(obj_group),     intent(inout) :: group
  integer,             intent(in)    :: fam
  integer,             intent(out)   :: npart
  integer, parameter :: alloc=10000000
  integer  :: p, b, f, m, n, i, j, k, Nm, Nn
  integer  :: mInj, nInj, head, m0, n0, mc, nc, m2, n2, i2, j2, k2, kd
  integer,      allocatable :: ind(:,:)
  real(R8),     allocatable :: Inj(:,:)
  logical,      allocatable :: singleCell(:,:)
  real(R8),     allocatable :: Rcell(:,:), Dsize(:,:)
  real(R8),     allocatable :: Frm(:,:)   !> tangent frame each placed point is expanded with (3D)
  real(R8),     allocatable :: hexN(:,:,:,:,:), hexC(:,:,:,:,:), hexT(:,:)   !> 12-plane cache of the face's inlet cells
  logical,      allocatable :: hexD(:,:,:,:)
  logical  :: startSlot, injected, skip, retry, found, single, overflow
  real(R8) :: cA, cB, xInj, yInj, const, ratio, R, dsR, dcell, dir, orient
  real(R8) :: eps, toll, delta, array(3), pCand(3), start(3), vertices(3,8)
  real(R8) :: pt(3), Pc(3), dvec(3), tng(3), nrm(3), n2v(3), Rc
  real(R8) :: glo(3), ghi(3), hmin, tf(3), tfn
  logical  :: packed
  integer  :: c
  type(pinGrid) :: grid
  !> getVertices columns of the four nodes of face f
  integer, parameter :: FACEV(4,6) = reshape([1,2,3,4, 5,6,7,8, 1,2,5,6, 3,4,7,8, 1,4,5,8, 2,3,6,7], [4,6])

  write(*,*)
  if     ((ds/=0._R8) .and. (mdotMax==0._R8)) then
    write(*,'(A,F9.5,A)')'  Placing particles at the bounday every', ds*100 ,' cm...'
  elseif ((ds==0._R8) .and. (mdotMax/=0._R8)) then
    write(*,'(A,F9.5,A)')'  Placing particles such that maximum mdot <', mdotMax*1000 ,' g/s...'
  else
    write(*,'(A,F9.5,A)')'  Placing particles such that maximum mdot <', mdotMax*1000 ,' g/s'
    write(*,'(A,F9.5,A)')'  - maximum distance between injection points is', ds*100 ,' cm...'
  endif

  npart    = 0
  toll     = 1.0e-10_R8
  eps      = 1.0e-8_R8
  overflow = .false.
  allocate(ind(7,alloc))
  allocate(Inj(3,alloc))

  if (block(1)%Nz==1) then
    !> 2D injection: in-plane circle/line sweep along m.
    write(*,*)' >> Using 2D injection algorithm'
    write(*,*) ''
    blockCycle: do b = 1, nb; do f = 1, 6
      pinFace: associate(face => block(b)%face(f))
      Nm = face%Nm; Nn = face%Nn
      allocate(singleCell(Nm,Nn))

      !> Pass 0: reset tallies, classify single cells, seed them with one centred point.
      do n = 1, Nn; do m = 1, Nm
        face%cell(m,n)%nInj = 0
        singleCell(m,n)     = .false.
        if (.not.isInj(face%cell(m,n)%bcdef)) cycle
        call block(b)%fmn2ijk(f,m,n,i,j,k)
        call block(b)%getVertices([i,j,k],vertices)
        call compute_ds(block(b),gas(b),f,m,n,i,j,k,vertices,group,ds,mdotMax,dsR,single,dcell)
        singleCell(m,n) = single
        if (single) then
          pCand = face%cell(m,n)%center - eps*face%cell(m,n)%normal
          if (injViable(pCand,vertices,dcell)) then
            call place(b,i,j,k,f,m,n, pCand)
            if (overflow) exit blockCycle
          endif
        endif
      enddo; enddo

      !> Pass 1: sweep the multi-particle cells.
      do n = 1, Nn
        mInj = 0
        do m = 1, Nm
          startSlot = .true.
          pinCell: associate(cell => face%cell)
          if (isInj(cell(m,n)%bcdef) .and. (m >= mInj) .and. .not.singleCell(m,n)) then
            mInj = m
            nInj = n
            call block(b)%fmn2ijk(f,mInj,nInj,i,j,k)
            select case (f)
            case (1,3,5)
              start = block(b)%node(:,i-1,j-1,k-1)
            case (2)
              start = block(b)%node(:, i ,j-1,k-1)
            case (4)
              start = block(b)%node(:,i-1, j ,k-1)
            case (6)
              start = block(b)%node(:,i-1,j-1, k )
            end select
            call block(b)%getVertices([i,j,k],vertices)
            call compute_ds(block(b),gas(b),f,mInj,nInj,i,j,k,vertices,group,ds,mdotMax,dsR,single,dcell)
            R = 0.5_R8*dsR
            do while ((mInj <= Nm) .and. isInj(cell(mInj,n)%bcdef) .and. .not.singleCell(mInj,n))
              injected = .false.
              skip  = .false.
              retry = .true.
              do while ((.not.injected) .and. isInj(cell(mInj,n)%bcdef) .and. .not.singleCell(mInj,n))
                associate(cc => cell(mInj,nInj)%center, &
                          cn => cell(mInj,nInj)%normal)

                !> Choose direction (increasing/decreasing x coordinate)
                if (startSlot) then
                  array  = [0.0_R8,1.0_R8,0.0_R8]
                  orient = dot_product(cn, array)
                  dir = sign(1._R8, orient)
                endif

                !> Compute Intersection (circumference-line)
                if (abs(cn(1)) < toll) then
                  xInj = start(1) + dir*sqrt(R*R - (cc(2)-start(2))**2)
                  yInj = cc(2)
                elseif (abs(cn(2)) < toll) then
                  xInj = cc(1)
                  yInj = start(2) + dir*sqrt(R*R - (cc(1)-start(1))**2)
                else
                  ratio = cn(1)/cn(2)
                  const = cc(1)*ratio + cc(2) - start(2)
                  cA = 1 + ratio*ratio                      !> A
                  cB = const*ratio + start(1)               !> -B/2
                  delta = cA*R*R - ((cc(2)-start(2))+ratio*(cc(1)-start(1)))**2
                  xInj  = (cB + dir*sqrt(delta))/cA
                  yInj  = ratio*(cc(1)-xInj) + cc(2)
                endif
                if (isnan(xInj) .or. isnan(yInj)) then
                  error stop ( '[ERROR] Computing injection points: NaN' )
                endif
                array = [xInj, yInj, 0.0_R8]
                pCand = array - eps*cn

                !> Injection point inside cell verification
                if (isPointInsideHexahedron12(pCand,vertices)) then
                  call place(b,i,j,k,f,mInj,nInj,pCand)
                  if (overflow) exit
                  startSlot = .false.
                  injected  = .true.
                  R = dsR
                elseif (skip.and.retry) then
                  dir   = -dir
                  retry = .false.
                  if (startSlot) startSlot = .false.
                else
                  skip  = .true.
                  retry = .true.
                  mInj  = mInj + 1
                  if (mInj>Nm) exit
                  call block(b)%fmn2ijk(f,mInj,nInj,i,j,k)
                  call block(b)%getVertices([i,j,k],vertices)
                  if (mdotMax/=0._R8) then
                    select case (f)
                    case (1,3,5)
                      start = block(b)%node(:,i-1,j-1,k-1)
                    case (2)
                      start = block(b)%node(:, i ,j-1,k-1)
                    case (4)
                      start = block(b)%node(:,i-1, j ,k-1)
                    case (6)
                      start = block(b)%node(:,i-1,j-1, k )
                    end select
                    call compute_ds(block(b),gas(b),f,mInj,nInj,i,j,k,vertices,group,ds,mdotMax,dsR,single,dcell)
                    R = 0.5_R8*dsR
                  endif
                endif
                end associate
              enddo
              if (injected) start = array
              if (overflow .or. mInj>Nm) exit
            enddo
          endif
          if (overflow) exit blockCycle
          end associate pinCell
        enddo
      enddo

      !> Pass 2: one centred particle in every injection cell the sweep missed.
      do n = 1, Nn; do m = 1, Nm
        if (.not.isInj(face%cell(m,n)%bcdef)) cycle
        if (singleCell(m,n) .or. face%cell(m,n)%nInj>0) cycle
        call block(b)%fmn2ijk(f,m,n,i,j,k)
        call block(b)%getVertices([i,j,k],vertices)
        call compute_ds(block(b),gas(b),f,m,n,i,j,k,vertices,group,ds,mdotMax,dsR,single,dcell)
        pCand = face%cell(m,n)%center - eps*face%cell(m,n)%normal
        if (injViable(pCand,vertices,dcell)) then
          call place(b,i,j,k,f,m,n, pCand)
          if (overflow) exit blockCycle
        endif
      enddo; enddo

      deallocate(singleCell)
      end associate pinFace
    enddo; enddo blockCycle
    if (allocated(singleCell)) deallocate(singleCell)

  else
    !> 3D injection: advancing-front hexagonal packing; each placed point spawns six
    !  neighbour candidates at spacing R around the cell normal.
    write(*,*)' >> Using 3D injection algorithm'
    write(*,*) ''
    allocate(Frm(3,alloc))
    !> The bucket grid over every injecting face cell, its edge the smallest spacing of a packed cell.
    glo = huge(1._R8); ghi = -huge(1._R8); hmin = huge(1._R8); packed = .false.
    do b = 1, nb; do f = 1, 6
      do n = 1, block(b)%face(f)%Nn; do m = 1, block(b)%face(f)%Nm
        if (.not.isInj(block(b)%face(f)%cell(m,n)%bcdef)) cycle
        call block(b)%fmn2ijk(f,m,n,i,j,k)
        call block(b)%getVertices([i,j,k],vertices)
        do c = 1, 4
          glo = min(glo, vertices(:,FACEV(c,f))); ghi = max(ghi, vertices(:,FACEV(c,f)))
        enddo
        call compute_ds(block(b),gas(b),f,m,n,i,j,k,vertices,group,ds,mdotMax,dsR,single,dcell)
        if (single) cycle
        packed = .true.
        if (dsR > 0._R8) hmin = min(hmin, dsR)
      enddo; enddo
    enddo; enddo
    if (packed) then
      if (hmin == huge(1._R8)) hmin = maxval(ghi - glo) + 4._R8*eps
      call pinGridInit(grid, glo - 2._R8*eps, ghi + 2._R8*eps, hmin, alloc)
    endif
    blockCycle3D: do b = 1, nb; do f = 1, 6
      associate(face => block(b)%face(f))
      Nm = face%Nm; Nn = face%Nn
      allocate(singleCell(Nm,Nn), Rcell(Nm,Nn), Dsize(Nm,Nn))
      allocate(hexN(3,2,6,Nm,Nn), hexC(3,2,6,Nm,Nn), hexD(2,6,Nm,Nn), hexT(Nm,Nn))

      !> Pass 0 — reset tally, cache per-cell spacing & size, seed viable single cells.
      do n = 1, Nn; do m = 1, Nm
        face%cell(m,n)%nInj = 0
        singleCell(m,n)     = .false.
        Rcell(m,n)          = 0._R8
        Dsize(m,n)          = 0._R8
        if (.not.isInj(face%cell(m,n)%bcdef)) cycle
        call block(b)%fmn2ijk(f,m,n,i,j,k)
        call block(b)%getVertices([i,j,k],vertices)
        call precomputeHex12(vertices, hexN(:,:,:,m,n), hexC(:,:,:,m,n), hexD(:,:,m,n), hexT(m,n))
        call compute_ds(block(b),gas(b),f,m,n,i,j,k,vertices,group,ds,mdotMax,dsR,single,dcell)
        Rcell(m,n)      = dsR
        Dsize(m,n)      = dcell
        singleCell(m,n) = single
        if (single) then
          pCand = face%cell(m,n)%center - eps*face%cell(m,n)%normal
          if (injViable(pCand,vertices,dcell)) then
            call place(b,i,j,k,f,m,n, pCand)
            if (overflow) exit blockCycle3D
          endif
        endif
      enddo; enddo

      !> Pass 1: advancing front over the remaining injection cells (Inj/ind double as the queue).
      head = npart
      do n0 = 1, Nn; do m0 = 1, Nm
        if (.not.isInj(face%cell(m0,n0)%bcdef)) cycle
        if (singleCell(m0,n0) .or. face%cell(m0,n0)%nInj>0) cycle
        call block(b)%fmn2ijk(f,m0,n0,i,j,k)
        call block(b)%getVertices([i,j,k],vertices)
        pCand = face%cell(m0,n0)%center - eps*face%cell(m0,n0)%normal
        if (.not.injViable(pCand,vertices,Dsize(m0,n0))) cycle
        call place(b,i,j,k,f,m0,n0, pCand)
        if (overflow) exit blockCycle3D
        Frm(:,npart) = cellTangent(b,f,i,j,k,face%cell(m0,n0)%normal)
        do while (head < npart)
          head = head + 1
          pt = Inj(:,head)
          mc = ind(6,head); nc = ind(7,head)
          nrm = face%cell(mc,nc)%normal
          tng = Frm(:,head)
          Rc  = Rcell(mc,nc)
          do kd = 0, 5
            !> The negative angle fixes the kd <-> direction pairing (particle IDs and RNG streams).
            dvec = rotateVector(tng, nrm, -real(kd,R8)*pi/3._R8)
            Pc   = pt + Rc*dvec
            call locate_inj_cell(b,f,Nm,Nn,mc,nc,Pc, m2,n2,found)
            if (.not.found) cycle
            if (singleCell(m2,n2)) cycle
            !> project the candidate onto the target cell plane, push just inside
            n2v = face%cell(m2,n2)%normal
            Pc  = Pc - dot_product(Pc-face%cell(m2,n2)%center, n2v)*n2v - eps*n2v
            if (.not.isInsideHex12Fast(Pc,hexN(:,:,:,m2,n2),hexC(:,:,:,m2,n2),hexD(:,:,m2,n2),tol=hexT(m2,n2))) cycle
            if (.not.pinGridFar(grid,Inj,Rc,Pc)) cycle
            call block(b)%fmn2ijk(f,m2,n2,i2,j2,k2)
            call place(b,i2,j2,k2,f,m2,n2, Pc)
            if (overflow) exit
            !> the parent's frame projected onto the child's cell plane; its cell's own across a fold
            tf  = tng - dot_product(tng,n2v)*n2v
            tfn = norm2(tf)
            if (tfn > toll) then
              Frm(:,npart) = tf/tfn
            else
              Frm(:,npart) = cellTangent(b,f,i2,j2,k2,n2v)
            endif
          enddo
          if (overflow) exit
        enddo
        if (overflow) exit blockCycle3D
      enddo; enddo

      !> Pass 2: one centred particle in every injection cell the front never reached.
      do n = 1, Nn; do m = 1, Nm
        if (.not.isInj(face%cell(m,n)%bcdef)) cycle
        if (singleCell(m,n) .or. face%cell(m,n)%nInj>0) cycle
        call block(b)%fmn2ijk(f,m,n,i,j,k)
        call block(b)%getVertices([i,j,k],vertices)
        pCand = face%cell(m,n)%center - eps*face%cell(m,n)%normal
        if (.not.injViable(pCand,vertices,Dsize(m,n))) cycle
        call place(b,i,j,k,f,m,n, pCand)
        if (overflow) exit blockCycle3D
      enddo; enddo

      deallocate(singleCell, Rcell, Dsize, hexN, hexC, hexD, hexT)
      end associate
    enddo; enddo blockCycle3D
    if (allocated(singleCell)) deallocate(singleCell)
    if (allocated(Rcell))      deallocate(Rcell)
    if (allocated(Dsize))      deallocate(Dsize)
    if (allocated(hexN))       deallocate(hexN, hexC, hexD, hexT)
  endif

  !> Final assembly: one obj_particle per pinned point; Ninj = cell tally.
  allocate(group%particle(1:npart))
  associate(particle => group%particle)
  do p = 1, npart
    particle(p)%ID   = p
    particle(p)%pInj = Inj(:,p)
    particle(p)%iInj = ind(1:4,p)
    particle(p)%fInj = ind( 5 ,p)
    b = ind(1,p); f = ind(5,p); m = ind(6,p); n = ind(7,p)
    particle(p)%Ninj = block(b)%face(f)%cell(m,n)%nInj
    particle(p)%dInj = sampleDiameter( 2._R8*block(b)%face(f)%cell(m,n)%properties(fam,6), &  ! dp = 2*rp
                                             block(b)%face(f)%cell(m,n)%properties(fam,7), &  ! sigmap
                                       nint( block(b)%face(f)%cell(m,n)%properties(fam,8) ) ) ! law code
  enddo
  end associate

contains

  !> Viability of a centred placement: cell tangential size >= dsDegen and the point passes
  !  the same bbox + point-in-cell test findParticle uses.
  logical function injViable(point,verts,dcell)
    use IGLOO_variables,             only: mesh2D, dsDegen
    use IGLOO_RayFaceIntersection3D, only: isPointInsideCell
    implicit none
    real(R8), intent(in) :: point(3), verts(3,8), dcell
    real(R8) :: cmin(3), cmax(3)
    integer  :: d

    injViable = .false.
    if (dcell < dsDegen) return
    do d = 1, 3
      cmin(d) = minval(verts(d,:)); cmax(d) = maxval(verts(d,:))
    enddo
    if (point(1) < cmin(1) .or. point(1) > cmax(1)) return
    if (point(2) < cmin(2) .or. point(2) > cmax(2)) return
    if (point(3) < cmin(3) .or. point(3) > cmax(3)) return
    injViable = isPointInsideCell(point, verts, mesh2D)
  end function injViable

  !> Appends one pinned point to Inj/ind and bumps the cell's nInj tally (overflow-guarded).
  subroutine place(b,i,j,k,f,m,n,point)
    implicit none
    integer,  intent(in) :: b,i,j,k,f,m,n
    real(R8), intent(in) :: point(3)

    if (npart >= alloc) then
      if (.not.overflow) write(*,*) '[WARNING] Exceeded maximum particle number (', alloc,')'
      overflow = .true.
      return
    endif
    npart = npart + 1
    Inj(:,npart) = point
    ind(:,npart) = [b,i,j,k,f,m,n]
    if (allocated(grid%head)) call pinGridAdd(grid, npart, point)
    block(b)%face(f)%cell(m,n)%nInj = block(b)%face(f)%cell(m,n)%nInj + 1
  end subroutine place

  !> Injection cell of face (b,f) containing P: the current cell and its 8 neighbours first,
  !  then a full face scan.
  subroutine locate_inj_cell(b,f,Nm,Nn,mc,nc,P, m2,n2,found)
    implicit none
    integer,  intent(in)  :: b,f,Nm,Nn,mc,nc
    real(R8), intent(in)  :: P(3)
    integer,  intent(out) :: m2,n2
    logical,  intent(out) :: found
    integer  :: mm, nq, dm, dn
    real(R8) :: nr(3)

    found = .false.; m2 = 0; n2 = 0
    !> neighbourhood first (current cell included at dm=dn=0)
    do dn = -1, 1; do dm = -1, 1
      mm = mc+dm; nq = nc+dn
      if (mm<1 .or. mm>Nm .or. nq<1 .or. nq>Nn) cycle
      if (.not.isInj(block(b)%face(f)%cell(mm,nq)%bcdef)) cycle
      nr = block(b)%face(f)%cell(mm,nq)%normal
      if (isInsideHex12Fast(P - eps*nr, hexN(:,:,:,mm,nq), hexC(:,:,:,mm,nq), hexD(:,:,mm,nq), tol=hexT(mm,nq))) then
        m2 = mm; n2 = nq; found = .true.; return
      endif
    enddo; enddo
    !> full face scan
    do nq = 1, Nn; do mm = 1, Nm
      if (.not.isInj(block(b)%face(f)%cell(mm,nq)%bcdef)) cycle
      nr = block(b)%face(f)%cell(mm,nq)%normal
      if (isInsideHex12Fast(P - eps*nr, hexN(:,:,:,mm,nq), hexC(:,:,:,mm,nq), hexD(:,:,mm,nq), tol=hexT(mm,nq))) then
        m2 = mm; n2 = nq; found = .true.; return
      endif
    enddo; enddo
  end subroutine locate_inj_cell

  !> In-plane unit tangent of cell (i,j,k) on face f: its first m-edge projected onto the cell plane.
  function cellTangent(b,f,i,j,k,normal) result(t)
    implicit none
    integer,  intent(in) :: b,f,i,j,k
    real(R8), intent(in) :: normal(3)
    real(R8) :: t(3), tn

    select case (f)
    case (1); t = block(b)%node(:,i-1, j ,k-1) - block(b)%node(:,i-1,j-1,k-1)
    case (2); t = block(b)%node(:, i , j ,k-1) - block(b)%node(:, i ,j-1,k-1)
    case (3); t = block(b)%node(:, i ,j-1,k-1) - block(b)%node(:,i-1,j-1,k-1)
    case (4); t = block(b)%node(:, i , j ,k-1) - block(b)%node(:,i-1, j ,k-1)
    case (5); t = block(b)%node(:, i ,j-1,k-1) - block(b)%node(:,i-1,j-1,k-1)
    case (6); t = block(b)%node(:, i ,j-1, k ) - block(b)%node(:,i-1,j-1, k )
    end select
    t  = t - dot_product(t,normal)*normal
    tn = norm2(t)
    if (tn > toll) t = t/tn
  end function cellTangent

end subroutine pin_particles_bc_ds


!> Injection spacing R of one boundary cell from the per-cell/global ds or from mdotMax; flags
!  cells that take a single centred particle and returns the cell's tangential size.
subroutine compute_ds(block,gas,f,m,n,i,j,k,vertices,group,ds,mdotMax,R,single,dcell)
  use, intrinsic :: iso_fortran_env, only : R8 => real64
  use IGLOO_data_phases, only: obj_group
  use IGLOO_data_block,     only: obj_block, obj_flowblock
  implicit none
  class(obj_block),    intent(in)  :: block
  type(obj_flowblock), intent(in)  :: gas
  type(obj_group),     intent(in)  :: group
  real(R8),            intent(in)  :: vertices(3,8)
  real(8),             intent(in)  :: ds, mdotMax
  integer,             intent(in)  :: f, m, n, i, j, k
  real(8),             intent(out) :: R
  logical,             intent(out) :: single   !> .true. => exactly one centred particle in this cell
  real(R8),            intent(out) :: dcell     !> cell tangential (mid-edge) size [m]
  real(R8) :: dl(3), dsCell, dsEff
  integer  :: NpMin

  single = .false.

  ! cell tangential size (mid-edge along m)
  select case (f)
  case (1); dl = 0.5_R8*(block%node(:,i-1, j ,k-1) - block%node(:,i-1,j-1,k-1) + &
                         block%node(:,i-1, j , k ) - block%node(:,i-1,j-1, k ))
  case (2); dl = 0.5_R8*(block%node(:, i , j ,k-1) - block%node(:, i ,j-1,k-1) + &
                         block%node(:, i , j , k ) - block%node(:, i ,j-1, k ))
  case (3); dl = 0.5_R8*(block%node(:, i ,j-1,k-1) - block%node(:,i-1,j-1,k-1) + &
                         block%node(:, i ,j-1, k ) - block%node(:,i-1,j-1, k ))
  case (4); dl = 0.5_R8*(block%node(:, i , j ,k-1) - block%node(:,i-1, j ,k-1) + &
                         block%node(:, i , j , k ) - block%node(:,i-1, j , k ))
  case (5); dl = 0.5_R8*(block%node(:,i-1, j ,k-1) - block%node(:,i-1,j-1,k-1) + &
                         block%node(:, i , j ,k-1) - block%node(:, i ,j-1,k-1))
  case (6); dl = 0.5_R8*(block%node(:,i-1, j , k ) - block%node(:,i-1,j-1, k ) + &
                         block%node(:, i , j , k ) - block%node(:, i ,j-1, k ))
  end select
  dcell = norm2(dl)

  ! per-cell ds (bc.txt col 9) overrides the global ds
  dsCell = block%face(f)%cell(m,n)%properties(group%famID, 9)
  if (dsCell > 0._R8) then; dsEff = dsCell; else; dsEff = ds; endif

  if (mdotMax==0._R8) then
    if (dsEff <= 0._R8 .or. dsEff >= dcell) then
      single = .true.    ! ds >= cell (or unset): exactly one centred particle
      R = dcell
    else
      R = dsEff
    endif
    return
  endif

  associate(cell => block%face(f)%cell(m,n), &
            prop => block%face(f)%cell(m,n)%properties(group%famID,1:7))
  select case (cell%bcdef)
  case (401, 411)
    ! mdot_p = krho'/Ninj · (mdotGas + G area), krho' col 1 and G col 10 (ATLAS's mixture rule over the phases)
    ! NpMin (~ Ninj when mdot_p hits mdotMax) inverts that relation.
    NpMin = ceiling(prop(1) / mdotMax * &
                    (abs(cell%mdotGas) + cell%properties(group%famID,10) * cell%area))
  case (402, 403, 413)
    ! prop(1) is gp [kg/(s·m²)]; mdot_p = gp*area/Ninj => NpMin = gp*area/mdotMax
    NpMin = ceiling(prop(1) * cell%area / mdotMax)
  case default
    write(*,'(A,I0)') ' [compute_ds] unsupported cell%bcdef=', cell%bcdef
    error stop 1
  end select
  end associate
  if (NpMin <= 1) then
    single = .true.    ! mdotMax already satisfied by one particle
    R = dcell
    return
  endif
  R = dcell/NpMin
  if (dsEff > 0._R8) R = min(dsEff,R)

end subroutine compute_ds

!> Whether a boundary cell injects mass (bcdef 401-420 inlet/outlet -- 411/413 included --, 501-502 SRM grain).
logical function isInj(bcdef)
  implicit none
  integer, intent(in) :: bcdef

  select case (bcdef)
  case (401:420, 501:502)
    isInj = .true.
  case default
    isInj = .false.
  end select

end function isInj

!> Zeroes the source and euler accumulators.
subroutine initialize_fields(sourceblock,eulerblock,srcSwitch,eulSwitch)
  use, intrinsic :: iso_fortran_env, only : R8 => real64
  use IGLOO_variables,  only: nb
  use IGLOO_data_block, only: obj_sourceblock, obj_eulerblock
  implicit none
  logical,               intent(in)    :: srcSwitch, eulSwitch
  type(obj_sourceblock), intent(inout) :: sourceblock(nb)
  type(obj_eulerblock),  intent(inout) :: eulerblock(:,:)
  integer :: b, fam

  do b = 1, nb
    if (srcSwitch) then
      sourceblock(b)%sourceMass(:,:,:,:) = 0.0_R8
      sourceblock(b)%sourceMom(:,:,:,:)  = 0.0_R8
      sourceblock(b)%sourceEn(:,:,:)     = 0.0_R8
      if (allocated(sourceblock(b)%depN)) then
        sourceblock(b)%depN = 0
        sourceblock(b)%depA = 0.0_R8
        sourceblock(b)%depS = 0.0_R8
      endif
    endif
    if (eulSwitch) then
      do fam = 1, size(eulerblock(b,:))
        eulerblock(b,fam)%density(:,:,:)     = 0.0_R8
        eulerblock(b,fam)%velocity(:,:,:,:)  = 0.0_R8
        eulerblock(b,fam)%temperature(:,:,:) = 0.0_R8
        eulerblock(b,fam)%np(:,:,:)          = 0.0_R8
      enddo
    endif
  enddo

end subroutine initialize_fields

end module IGLOO_IC
