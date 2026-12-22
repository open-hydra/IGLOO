!> Time-accurate injection: the inlet sites from the pinning, their rates and the releases of a step offer.
module IGLOO_Mod_Inject
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  implicit none
  private
  public :: inletCensus, buildSites

contains

  !> Cells of codes 401-403, 411, 413 (nIn); the first code 404-410, 412, 414-420, 501-502 met (bad, 0: none).
  subroutine inletCensus(geoblock, nIn, bad)
    use IGLOO_data_block, only: obj_block
    type(obj_block), intent(in)  :: geoblock(:)
    integer,         intent(out) :: nIn, bad
    integer :: b, f, m, n

    nIn = 0
    bad = 0
    do b = 1, size(geoblock)
      do f = 1, 6
        do n = 1, geoblock(b)%face(f)%Nn
          do m = 1, geoblock(b)%face(f)%Nm
            select case (geoblock(b)%face(f)%cell(m, n)%bcdef)
            case (401:403, 411, 413)
              nIn = nIn + 1
            case (404:410, 412, 414:420, 501:502)
              if (bad == 0) bad = geoblock(b)%face(f)%cell(m, n)%bcdef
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

end module IGLOO_Mod_Inject
