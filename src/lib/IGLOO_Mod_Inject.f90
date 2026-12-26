!> Time-accurate injection: the inlet sites from the pinning, their rates and the releases of a step offer.
module IGLOO_Mod_Inject
  use, intrinsic :: iso_fortran_env, only: R8 => real64, I8 => int64
  implicit none
  private
  public :: inletCensus, buildSites, siteRate, ownBorn, chordAhead, siteCandidates

contains

  !> Cells of codes 401-403, 411, 413 (nIn); the first code 404-410, 412, 414-420, 501-502 met (bad, 0: none), its
  !  block and face (badB, badF).
  subroutine inletCensus(geoblock, nIn, bad, badB, badF)
    use IGLOO_data_block, only: obj_block
    type(obj_block), intent(in)  :: geoblock(:)
    integer,         intent(out) :: nIn, bad
    integer, optional, intent(out) :: badB, badF
    integer :: b, f, m, n

    nIn = 0
    bad = 0
    if (present(badB)) badB = 0
    if (present(badF)) badF = 0
    do b = 1, size(geoblock)
      do f = 1, 6
        do n = 1, geoblock(b)%face(f)%Nn
          do m = 1, geoblock(b)%face(f)%Nm
            select case (geoblock(b)%face(f)%cell(m, n)%bcdef)
            case (401:403, 411, 413)
              nIn = nIn + 1
            case (404:410, 412, 414:420, 501:502)
              if (bad == 0) then
                bad = geoblock(b)%face(f)%cell(m, n)%bcdef
                if (present(badB)) badB = b
                if (present(badF)) badF = f
              endif
            end select
          enddo
        enddo
      enddo
    enddo
  end subroutine inletCensus


  !> Group gr's pinned points as its sites (one per face cell, pinning order) and its release template; parcels emptied.
  subroutine buildSites(gr, geoblock, nPts)
    use IGLOO_data_phases,    only: obj_group
    use IGLOO_data_block,     only: obj_block
    use IGLOO_Lib_Statistics, only: DiracDistr
    use IGLOO_Mod_MPI,        only: stop_text
    type(obj_group), intent(inout) :: gr
    type(obj_block), intent(in)    :: geoblock(:)
    integer,         intent(out)   :: nPts
    integer, allocatable :: key(:,:), at(:), cnt(:)
    integer  :: ip, b, f, fm, fn, s, ns
    real(R8) :: pr(3)
    character(len=240) :: msg
    character(len=16)  :: rtxt

    nPts = gr%nparticles
    if (allocated(gr%site)) deallocate(gr%site)
    if (allocated(gr%siteOf)) deallocate(gr%siteOf)
    allocate(gr%siteOf(size(geoblock), 6))
    allocate(key(4, nPts), at(nPts), cnt(nPts))
    ns = 0
    cnt = 0
    do ip = 1, nPts
      b = gr%particle(ip)%iInj(1)
      f = gr%particle(ip)%fInj
      call geoblock(b)%ijk2fmn(gr%particle(ip)%iInj(2), gr%particle(ip)%iInj(3), gr%particle(ip)%iInj(4), f, fm, fn)
      if (.not. allocated(gr%siteOf(b, f)%s)) then
        allocate(gr%siteOf(b, f)%s(geoblock(b)%face(f)%Nm, geoblock(b)%face(f)%Nn))
        gr%siteOf(b, f)%s = 0
      endif
      if (gr%siteOf(b, f)%s(fm, fn) == 0) then
        ns = ns + 1
        gr%siteOf(b, f)%s(fm, fn) = ns
        key(:, ns) = [b, f, fm, fn]
      endif
      at(ip) = gr%siteOf(b, f)%s(fm, fn)
      cnt(at(ip)) = cnt(at(ip)) + 1
    enddo
    allocate(gr%site(ns))
    do s = 1, ns
      gr%site(s)%key  = key(:, s)
      gr%site(s)%code = geoblock(key(1, s))%face(key(2, s))%cell(key(3, s), key(4, s))%bcdef
      allocate(gr%site(s)%pts(3, cnt(s)))
      !> a Dirac site (field 8; a spread, field 7, not positive reads as one) of radius (field 6) not positive is refused
      pr = geoblock(key(1, s))%face(key(2, s))%cell(key(3, s), key(4, s))%properties(gr%famID, 6:8)
      if (nint(pr(3)) == DiracDistr .and. .not. (pr(1) > 0._R8)) then
        write(rtxt, '(ES12.4)') pr(1)
        write(msg, '(A,3(I0,A),I0,A,I0,A)') 'IGLOO: time-accurate injection: face cell (', key(1, s), ',', key(2, s), &
          ',', key(3, s), ',', key(4, s), '), family ', gr%famID, ': its size law gives no positive diameter (field 6, '// &
          'the radius, is '//trim(adjustl(rtxt))//')'
        call stop_text(trim(msg))
      endif
    enddo
    cnt = 0
    do ip = 1, nPts
      s = at(ip)
      cnt(s) = cnt(s) + 1
      gr%site(s)%pts(:, cnt(s)) = gr%particle(ip)%pInj
      if (cnt(s) == 1) gr%site(s)%cell = gr%particle(ip)%iInj
    enddo
    !> a parcel of the group, its properties and state sizes set: the template of a release
    if (nPts > 0) then
      call gr%setup_particleODE(1, 1)
      call gr%assign_group2particle(1, 1)
      gr%injTmpl = gr%particle(1)
    endif
    if (allocated(gr%particle)) deallocate(gr%particle)
    allocate(gr%particle(0))
    gr%nparticles = 0
    gr%nactive    = 0
  end subroutine buildSites


  !> A site's mass flow [kg/s]: krho (|mdotGas| + G area) on 401/411, gp area on 402/403/413 (column 1; G column 10).
  pure real(R8) function siteRate(cell, fam) result(r)
    use IGLOO_data_block, only: obj_bc_cell
    type(obj_bc_cell), intent(in) :: cell
    integer,           intent(in) :: fam
    select case (cell%bcdef)
    case (401, 411)
      r = cell%properties(fam, 1)*(abs(cell%mdotGas) + cell%properties(fam, 10)*cell%area)
    case default
      r = cell%properties(fam, 1)*cell%area
    end select
  end function siteRate


  !> The live parcels of group gr born at each of its sites and still in its injection cell (birth record iInj, fInj).
  subroutine ownBorn(gr, geoblock, own)
    use IGLOO_data_phases, only: obj_group
    use IGLOO_data_block,  only: obj_block
    type(obj_group), intent(in)  :: gr
    type(obj_block), intent(in)  :: geoblock(:)
    integer,         intent(out) :: own(:)
    integer :: ip, b, f, fm, fn, s

    own = 0
    do ip = 1, gr%nactive
      if (gr%particle(ip)%time < 0._R8) cycle
      b = gr%particle(ip)%iInj(1)
      f = gr%particle(ip)%fInj
      if (f < 1 .or. f > 6 .or. b < 1 .or. b > size(geoblock)) cycle
      if (any(gr%particle(ip)%i /= gr%particle(ip)%iInj)) cycle
      if (.not. allocated(gr%siteOf(b, f)%s)) cycle
      call geoblock(b)%ijk2fmn(gr%particle(ip)%iInj(2), gr%particle(ip)%iInj(3), gr%particle(ip)%iInj(4), f, fm, fn)
      if (fm < 1 .or. fn < 1 .or. fm > size(gr%siteOf(b, f)%s, 1) .or. fn > size(gr%siteOf(b, f)%s, 2)) cycle
      s = gr%siteOf(b, f)%s(fm, fn)
      if (s > 0) own(s) = own(s) + 1
    enddo
  end subroutine ownBorn


  !> The largest distance [m] from x along the unit vector dir to a face of hexahedron vert met ahead; hit: one is.
  function chordAhead(vert, x, dir, slab, hit) result(l)
    use IGLOO_RayFaceIntersection3D, only: Ray_t, Quadrilateral, guide, intersectRayQuadrilateral
    real(R8), intent(in)  :: vert(3,8), x(3), dir(3)
    logical,  intent(in)  :: slab
    logical,  intent(out) :: hit
    real(R8) :: l, d, pt(3), kn(3), dp(3), s
    type(Ray_t)         :: ray
    type(Quadrilateral) :: q
    integer :: f, c, nf

    l = 0._R8
    hit = .false.
    dp = dir
    s  = 1._R8
    nf = 6
    !> one cell layer: the k-faces (5, 6) skipped, dir's in-plane part cast, l back along dir to that face's plane
    if (slab) then
      nf = 4
      kn = sum(vert(:, [3, 2, 6, 7]), dim=2) - sum(vert(:, [5, 1, 4, 8]), dim=2)
      kn = kn/norm2(kn)
      dp = dir - dot_product(dir, kn)*kn
      s  = norm2(dp)
      if (.not. (s > 1.e-12_R8)) return
      dp = dp/s
    endif
    ray%origin    = x
    ray%direction = dp
    do f = 1, nf
      do c = 1, 4
        q%vertices(:, c) = vert(:, guide(f, c))
      enddo
      if (.not. intersectRayQuadrilateral(ray, q, pt, d)) cycle
      if (d > 0._R8) then
        hit = .true.
        l = max(l, d)
      endif
    enddo
    l = l/s
  end function chordAhead


  !> Site s's release at the clock: the template at its next point, ID id, d from the parcel's stream, initializePart.
  subroutine candidateAt(gr, mat, geoblock, gasblock, s, id, clock, p)
    use IGLOO_data_phases,    only: obj_group, obj_material
    use IGLOO_data_block,     only: obj_block, obj_flowblock
    use IGLOO_particles,      only: obj_particle
    use IGLOO_Lib_Statistics, only: rngSeedFor, sampleDiameterS
    use IGLOO_Mod_Population, only: consFromPrim, primFromCons
    type(obj_group),     intent(in)  :: gr
    type(obj_material),  intent(in)  :: mat
    type(obj_block),     intent(in)  :: geoblock(:)
    type(obj_flowblock), intent(in)  :: gasblock(:)
    integer,             intent(in)  :: s
    integer(I8),         intent(in)  :: id
    real(R8),            intent(in)  :: clock
    type(obj_particle),  intent(out) :: p
    real(R8) :: x(3), v(3)
    integer  :: np, b, f, fm, fn

    np = size(gr%site(s)%pts, 2)
    x  = gr%site(s)%pts(:, 1 + mod(gr%site(s)%nReleased, np))
    b  = gr%site(s)%key(1)
    f  = gr%site(s)%key(2)
    fm = gr%site(s)%key(3)
    fn = gr%site(s)%key(4)
    p = gr%injTmpl
    p%iInj = gr%site(s)%cell
    p%fInj = f
    p%Ninj = np
    p%pInj = x
    p%i    = gr%site(s)%cell
    p%iold = gr%site(s)%cell
    p%stateVar(1:3) = x
    p%ID       = id
    p%parentID = 0
    p%newborn  = .false.
    p%shedChild = .false.
    p%rngState = rngSeedFor(gr%famID, id)
    p%d = sampleDiameterS(2._R8*geoblock(b)%face(f)%cell(fm, fn)%properties(gr%famID, 6), &
                          geoblock(b)%face(f)%cell(fm, fn)%properties(gr%famID, 7), &
                          nint(geoblock(b)%face(f)%cell(fm, fn)%properties(gr%famID, 8)), p%rngState)
    call p%initializePart(geoblock, gasblock, mat%rhoTab)
    v = p%stateVar(4:6)
    call p%injectionMass(mat%rhoTab)
    p%mdot  = gr%site(s)%pending
    p%npdot = p%mdot/p%m
    p%time = clock
    p%timeOld = clock
    p%igas = 0; p%exitFace = 0; p%gasExitFace = 0; p%exitCode = 0; p%exitCell = 0
    p%gone = .false.; p%wasin = .true.; p%lost = .false.; p%angle = 0._R8; p%Af = 0._R8
    call consFromPrim(p, x, v, p%tp, mat%hTab)
    p%taU0 = p%taU
    call primFromCons(p, mat%hTab, mat%rhoTab)
    p%oldstate = p%stateVar
  end subroutine candidateAt


  !> The releases due at the clock at gr's sites, site order: mass pending, room, inward, tau_res/(N+1); changes nothing.
  subroutine siteCandidates(gr, mat, geoblock, gasblock, clock, cand, at, n)
    use IGLOO_data_phases,           only: obj_group, obj_material
    use IGLOO_data_block,            only: obj_block, obj_flowblock
    use IGLOO_particles,             only: obj_particle
    use IGLOO_variables,             only: perCell, mesh2D
    use IGLOO_RayFaceIntersection3D, only: cellSpan
    use IGLOO_Mod_MPI,               only: stop_text, block_mode, owns_block, mpi_abort_all
    type(obj_group),     intent(in)    :: gr
    type(obj_material),  intent(in)    :: mat
    type(obj_block),     intent(in)    :: geoblock(:)
    type(obj_flowblock), intent(in)    :: gasblock(:)
    real(R8),            intent(in)    :: clock
    type(obj_particle), allocatable, intent(inout) :: cand(:)
    integer,            allocatable, intent(inout) :: at(:)
    integer,             intent(out)   :: n
    type(obj_particle)   :: p
    integer, allocatable :: own(:)
    real(R8) :: vert(3,8), v(3), nrm(3), sp, l, tres
    integer  :: s
    integer(I8) :: s8, nS
    logical  :: hit
    character(len=200) :: msg

    n = 0
    if (perCell <= 0 .or. .not. allocated(gr%site)) return
    if (size(gr%site) == 0) return
    if (allocated(cand)) then
      if (size(cand) < size(gr%site)) deallocate(cand, at)
    endif
    if (.not. allocated(cand)) allocate(cand(size(gr%site)), at(size(gr%site)))
    allocate(own(size(gr%site)))
    call ownBorn(gr, geoblock, own)
    do s = 1, size(gr%site)
      !> block mode: a site is evaluated by the rank of its face cell's block (its records, its parcels) alone
      if (.not. owns_block(gr%site(s)%key(1))) cycle
      if (.not. (gr%site(s)%pending > 0._R8) .or. own(s) > perCell) cycle
      !> the cell rule: the k-th release of site s of S is idBase + s + S k (no other site's releases enter it); the
      !  release that would pass the largest 64-bit integer stops the run
      s8 = int(s, I8); nS = int(size(gr%site), I8)
      !> a site's release count is a default integer (32 bits in the population file): no release past its largest
      if (gr%site(s)%nReleased >= huge(gr%site(s)%nReleased)) then
        write(msg, '(A,I0,A,I0,A,I0,A)') 'IGLOO: time-accurate injection: material '//trim(mat%matName)//' group ', &
          gr%gID, ', injection site ', s, ' has released ', huge(gr%site(s)%nReleased), &
          ' parcels, the most its release count holds'
        !> block mode: the site's rank alone gets here, inside next_step: it ends every rank
        if (block_mode()) call mpi_abort_all(trim(msg))
        call stop_text(trim(msg))
      endif
      if (gr%idBase > huge(1_I8) - s8 .or. int(gr%site(s)%nReleased, I8) > (huge(1_I8) - gr%idBase - s8)/nS) then
        write(msg, '(A,I0,A,I0,A)') 'IGLOO: time-accurate injection: material '//trim(mat%matName)//' group ', gr%gID, &
          ' has released parcel IDs up to the largest one, ', huge(1_I8), ' (parcel IDs are 64-bit integers)'
        !> block mode: the site's rank alone gets here, inside next_step: it ends every rank
        if (block_mode()) call mpi_abort_all(trim(msg))
        call stop_text(trim(msg))
      endif
      call candidateAt(gr, mat, geoblock, gasblock, s, gr%idBase + s8 + nS*int(gr%site(s)%nReleased, I8), clock, p)
      v  = p%stateVar(4:6)
      sp = norm2(v)
      nrm = geoblock(gr%site(s)%key(1))%face(gr%site(s)%key(2))%cell(gr%site(s)%key(3), gr%site(s)%key(4))%normal
      !> the face normal points out of the domain
      if (.not. (sp > 0._R8) .or. .not. (dot_product(v, -nrm) > 0._R8)) cycle
      call geoblock(gr%site(s)%key(1))%getVertices(gr%site(s)%cell(2:4), vert)
      l = chordAhead(vert, p%pInj, v/sp, mesh2D, hit)
      if (.not. hit) l = cellSpan(vert)
      tres = l/sp
      if (.not. (clock - gr%site(s)%tLast >= tres/real(perCell + 1, R8)*(1._R8 - 1.e-12_R8))) cycle
      n = n + 1
      cand(n) = p
      at(n) = s
    enddo
  end subroutine siteCandidates

end module IGLOO_Mod_Inject
