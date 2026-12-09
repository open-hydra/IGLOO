!> A cut-overlap mesh: an owner block H covers part of a block G, and G is cut along H's boundary (bc.txt codes 105, a
!  facelet of H on the cut, and 106, a facelet of G inside H, both with the donor payload of a 102 record). ATLAS's BCB
!  writes the cut beside bc.txt in INPUT/<prefix>cut.txt, one record per line of blank-separated numbers:
!
!    CUT 1                      format version
!    # ...                      a comment
!    PAIRS np                   then np lines:  H G ratio n_coarser
!    CELLS nc                   then nc lines:  block i j k class group volume xc yc zc
!    FACES nf                   then nf lines:  block d i j k Sx Sy Sz xf yf zf
!    PIECES npc                 then npc lines: Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp
!    RETIRED nr                 then per retired cell the line block i j k nd and nd lines Hb Hi Hj Hk weight
!
!  A cell of G is untouched (class 0), cut (1: `volume` its open volume, (xc, yc, zc) its open centroid) or retired (2:
!  wholly inside H, solved nowhere). A cut cell with less than half of its volume open is merged with one face
!  neighbour, its partner: an untouched cell (class 0, its whole volume) or a cut cell with half or more of its volume
!  open (class 1, its open volume). The pair is one cell for the data, held by its lower (k, j, i) member. A piece is
!  the part of one 105 facelet of H inside one cut cell. The donors of a retired cell are cells of H. Every point of
!  the domain belongs to one cell: H's, an untouched or cut cell of G, or a group. The donors and the pieces of a pair
!  lie in its two blocks: a 105 facelet's in G, a 106 facelet's and a retired cell's in H.
!
!  read_cut_file reads and checks the file once (setup_static) into this module's data, kept for the tracking, the
!  deposits and the coupler's queries; nothing changes it afterwards: per block the class of each cell, the cell
!  holding its data, the volume those data refer to, the cell's own volume and the position the cell stands for; per
!  cut cell its pieces; per cut or retired cell the cells of H a search for a point in it starts from. Of FACES only
!  the faces on the blocks' boundaries are kept (a covered inlet is refused). A mesh with neither 105/106 records nor
!  the file leaves cutMesh false and allocates nothing.
!
!  On such a mesh a parcel's deposits go to the holder of its geometry cell (deposit_cell), a per-volume deposit is
!  divided by the volume the holder's data refer to (deposit_volume), and the mollifier smooths each field on the
!  cells' own volumes with every face of a retired cell closed, a group carried by both members during the passes
!  (cut_mollify_sources, cut_mollify_euler); cut_composite sums the sources over the cells holding data.
module IGLOO_cut
  use, intrinsic :: iso_fortran_env, only : R8 => real64, I1 => int8
  use IGLOO_Lib_Mollify, only: faceMask, blockField, cellLink, linkDonors, mollifyBlocks
  implicit none
  private
  public :: read_cut_file
  public :: deposit_cell, deposit_volume, cut_smooth, cut_mollify_sources, cut_mollify_euler, cut_composite
  public :: owns_block, piece_distance

  !> The cut data of one block (allocated for every block of a cut-overlap mesh).
  type, public :: cutBlock
    integer,  allocatable :: cls(:,:,:)      !> 0 untouched, 1 cut, 2 retired
    integer,  allocatable :: grp(:,:,:)      !> the cell's group, 1..nGroups; 0 when not merged
    integer,  allocatable :: line(:,:,:)     !> its line of CELLS; 0 when not listed
    integer,  allocatable :: hold(:,:,:,:)   !> (4,i,j,k) the cell holding its data, [b, i, j, k]: itself, or the
                                             !  holder of its group; 0 for a retired cell
    real(R8), allocatable :: vown(:,:,:)     !> the volume its data refer to: the cell's, its open volume, the group's
                                             !  (on both members); 0 for a retired cell
    real(R8), allocatable :: xref(:,:,:,:)   !> (3,i,j,k) the position it stands for: CELLS' for a listed cell, else
                                             !  the node mean
    real(R8), allocatable :: vsm(:,:,:)      !> the cell's own volume, the one the smoothing works on: CELLS' for a
                                             !  listed cell (a partner's whole volume, a cut cell's open one), else
                                             !  the cell's (a retired cell's too: every face of it is closed)
    type(faceMask)        :: shut            !> the faces the smoothing keeps closed: every face of a retired cell
  end type cutBlock

  !> One overlap: the owner H, the block G it cuts, the mean ratio of their cell sizes at the cut and the number of
  !  H's facelets there where H is the coarser.
  type, public :: cutPair
    integer  :: H = 0, G = 0, nCoarser = 0
    real(R8) :: ratio = 0._R8
  end type cutPair

  logical, public :: cutMesh = .false.
  type(cutBlock), allocatable, public :: cutBlk(:)
  type(cutPair),  allocatable, public :: cutPairs(:)
  !> Per line c of CELLS: the pieces of a cut cell, pcFirst(c) .. pcFirst(c) + pcCount(c) - 1 of pcS (area vector, out
  !  of H into the cell's open part), pcX (centroid) and pcH (H's cell and face, [Hb, Hi, Hj, Hk, Hf]); the cells of H
  !  a search for a point in a cut or retired cell starts from, seedFirst(c) .. seedFirst(c) + seedCount(c) - 1 of
  !  seedCell ([b, i, j, k], inside H's index range): the cells behind its pieces, or its donors.
  integer,  allocatable, public :: pcFirst(:), pcCount(:), pcH(:,:)
  real(R8), allocatable, public :: pcS(:,:), pcX(:,:)
  integer,  allocatable, public :: seedFirst(:), seedCount(:), seedCell(:,:)
  !> Per group: its holder [b, i, j, k], its other member, its volume (the sum of its members' own) and its id in the
  !  file.
  integer,  allocatable, public :: grpHold(:,:), grpOther(:,:), grpFileId(:)
  real(R8), allocatable, public :: grpVol(:)
  !> Counts of the mesh: facelets 105 and 106, cut cells, groups, retired cells.
  integer, public :: n105 = 0, n106 = 0, nCutCells = 0, nGroups = 0, nRetired = 0

  !> The merge threshold of a cut cell is an open fraction of 0.5 (BCB merges below 0.5 - 1e-12); the fraction is
  !  recomputed here from the printed volumes, so a check that a fraction is not below it carries this band.
  real(R8), parameter :: MERGE_BAND = 1.e-9_R8
  !> The printed volumes are the mesh's to this relative tolerance (an untouched partner's whole volume, a cut cell's
  !  bound). IGLOO's cell volume comes from the nodes of its gas file (or of the gas solver's mesh in memory): the
  !  production writers of those nodes keep 17 significant digits (ORION's tec writer, 64-bit TecIO), so the nodes
  !  read back are ATLAS's doubles and the two volumes differ by the evaluation order only (3e-16 measured); 1e-9 is
  !  the scale of the other readers and also holds a gas file of 16 digits (the test fixtures') up to coordinates 3e5
  !  cells from the origin, one of 15 up to 3e4.
  real(R8), parameter :: VOL_TOL = 1.e-9_R8
  !> The donor weights of a layer, and of a retired cell, sum to 1 to this tolerance (BCB writes them to round-off).
  real(R8), parameter :: WSUM_TOL = 1.e-12_R8
  integer,  parameter :: LLEN = 512
  !> The payload of a refusal's error stop: a variable, as ifx (2023.1) prints the payload of an error stop whose
  !  stop code is an expression (a concatenation, trim) as garbage.
  character(len=2*LLEN), save :: stopText = ''

  !> Faces seen in FACES, per block and direction (allocated when the first one is read).
  type :: faceSeen
    integer(I1), allocatable :: d(:,:,:)
  end type faceSeen
  type :: blockFaces
    type(faceSeen) :: dir(3)
    logical, allocatable :: covered1(:,:), covered2(:,:), covered3(:,:), covered4(:,:), covered5(:,:), covered6(:,:)
  end type blockFaces

contains

  !> Read and check INPUT/<prefix>cut.txt against the blocks and the 105/106 records read from bc.txt; refuse (on every
  !  rank, with the reason) what the file and the records do not hold together. Sets cutMesh, the module's data, and
  !  prints the set-up line (root rank).
  subroutine read_cut_file(prefix, geoblock)
    use IGLOO_data_block, only: obj_block
    use IGLOO_Mod_MPI,    only: mpi_is_root
    implicit none
    character(len=*), intent(in) :: prefix
    type(obj_block),  intent(in) :: geoblock(:)
    character(len=:), allocatable :: path
    character(len=LLEN) :: line
    character(len=16)   :: key
    integer  :: nb, b, f, m, n, d, u, ios, l, ver, np, nc, nf, npc, nr, c, q, p, g, nd, lhead, i, j, k
    integer  :: n102, ia(9), lo(3), idx(3), dims(3), ncls(0:2), nRSeed, nSeed
    real(R8) :: ra(6), wsum, wbad, v, vol
    logical  :: there
    integer,  allocatable :: fid(:), cl4(:,:), cls(:), order(:), pcN(:), pcLine(:), tH(:,:), rSeed(:,:)
    integer,  allocatable :: rFirst(:), rCount(:)
    real(R8), allocatable :: cvol(:), cx(:,:), tS(:,:), tX(:,:)
    logical,  allocatable :: hasRet(:)
    type(blockFaces), allocatable :: bf(:)

    call reset()
    nb = size(geoblock)
    path = 'INPUT/'//trim(prefix)//'cut.txt'

    ! ---- the records of bc.txt, the file's presence
    n102 = 0
    do b = 1, nb
      do f = 1, 6
        if (.not. allocated(geoblock(b)%face(f)%cell)) cycle
        n102 = n102 + count(geoblock(b)%face(f)%cell(:,:)%bcdef == 102)
        n105 = n105 + count(geoblock(b)%face(f)%cell(:,:)%bcdef == 105)
        n106 = n106 + count(geoblock(b)%face(f)%cell(:,:)%bcdef == 106)
      enddo
    enddo
    inquire(file=path, exist=there)
    if (n105 + n106 == 0 .and. .not. there) return
    if (n102 > 0 .and. n105 + n106 > 0) &
      call refuse('chimera (102) and cut-overlap (105/106) records in one bc.txt are not supported')
    if (.not. there) call refuse('cut.txt: '//path//' is missing: bc.txt holds cut-overlap (105/106) records')
    if (n105 + n106 == 0) call refuse('cut.txt: '//path//' is present but bc.txt holds no cut-overlap (105/106) record')

    open(newunit=u, file=path, action='read', status='old', iostat=ios)
    if (ios /= 0) call refuse('cut.txt: '//path//' cannot be opened')
    l = 0

    ! ---- CUT <version>, the comment line
    call next_line('the line CUT <version>')
    read(line, *, iostat=ios) key, ver
    if (ios /= 0 .or. trim(key) /= 'CUT') call syntax('the line CUT <version>')
    if (ver /= 1) call refuse('cut.txt: format version '//itoa(ver)//': this version reads CUT 1')
    call next_line('the comment line # ...')
    if (index(adjustl(line), '#') /= 1) call syntax('the comment line # ...')

    ! ---- PAIRS
    np = section('PAIRS')
    allocate(cutPairs(np))
    do p = 1, np
      call next_line('a line of PAIRS, H G ratio n_coarser')
      read(line, *, iostat=ios) ia(1:2), ra(1), ia(3)
      if (ios /= 0) call syntax('a line of PAIRS, H G ratio n_coarser')
      do q = 1, 2
        if (ia(q) < 1 .or. ia(q) > nb .or. ia(1) == ia(2)) call out_of_range('PAIRS', 'block', [ia(q), 0, 0, 0])
      enddo
      cutPairs(p) = cutPair(H=ia(1), G=ia(2), nCoarser=ia(3), ratio=ra(1))
    enddo

    ! ---- CELLS: every block gets its arrays; a listed cell its class, file group, volume and position
    allocate(cutBlk(nb))
    do b = 1, nb
      dims = [geoblock(b)%Nx, geoblock(b)%Ny, geoblock(b)%Nz]
      allocate(cutBlk(b)%cls(dims(1), dims(2), dims(3)), source=0)
      allocate(cutBlk(b)%grp(dims(1), dims(2), dims(3)), source=0)
      allocate(cutBlk(b)%line(dims(1), dims(2), dims(3)), source=0)
      allocate(cutBlk(b)%hold(4, dims(1), dims(2), dims(3)), source=0)
      allocate(cutBlk(b)%vown(dims(1), dims(2), dims(3)), source=geoblock(b)%cellVol)
      allocate(cutBlk(b)%xref(3, dims(1), dims(2), dims(3)), source=geoblock(b)%center)
      allocate(cutBlk(b)%vsm(dims(1), dims(2), dims(3)), source=geoblock(b)%cellVol)
    enddo
    nc = section('CELLS')
    allocate(fid(nc), cl4(4, nc), cls(nc), cvol(nc), cx(3, nc))
    do c = 1, nc
      call next_line('a line of CELLS, block i j k class group volume xc yc zc')
      read(line, *, iostat=ios) ia(1:6), ra(1:4)
      if (ios /= 0) call syntax('a line of CELLS, block i j k class group volume xc yc zc')
      if (.not. any(cutPairs(:)%G == ia(1))) call out_of_range('CELLS', 'block', ia(1:4))
      if (.not. in_block(ia(1:4))) call out_of_range('CELLS', 'cell', ia(1:4))
      if (ia(5) < 0 .or. ia(5) > 2 .or. (ia(5) == 0 .and. ia(6) == 0)) call out_of_range('CELLS', 'class', ia(1:4))
      if (ia(6) < 0) call out_of_range('CELLS', 'group', ia(1:4))
      if (cutBlk(ia(1))%line(ia(2), ia(3), ia(4)) /= 0) &
        call refuse('cut.txt: CELLS line '//itoa(l)//': '//cell_txt(ia(1:4))//' is listed twice')
      cutBlk(ia(1))%line(ia(2), ia(3), ia(4)) = c
      cutBlk(ia(1))%cls(ia(2), ia(3), ia(4))  = ia(5)
      vol = geoblock(ia(1))%cellVol(ia(2), ia(3), ia(4))
      if (ia(5) == 1 .and. .not. (ra(1) > 0._R8 .and. ra(1) <= vol*(1._R8 + VOL_TOL))) &
        call refuse('cut.txt: '//cell_txt(ia(1:4))//': open volume '//rtoa(ra(1))//' outside (0, V = '//rtoa(vol)//']')
      if (ia(5) == 0 .and. .not. (abs(ra(1) - vol) <= VOL_TOL*vol)) &
        call refuse('cut.txt: '//cell_txt(ia(1:4))//': volume '//rtoa(ra(1))//' is not this mesh''s '//rtoa(vol)// &
                    ' (relative difference '//rtoa3((ra(1) - vol)/vol)//')')
      cl4(:, c) = ia(1:4)
      cls(c)    = ia(5)
      fid(c)    = ia(6)
      cvol(c)   = ra(1)
      cx(:, c)  = ra(2:4)
    enddo

    ! ---- FACES: every face once; of a face on a block's boundary, that H covers part of it (a covered inlet)
    allocate(bf(nb))
    do b = 1, nb
      call alloc_covered(bf(b)%covered1, geoblock(b)%face(1)%Nm, geoblock(b)%face(1)%Nn)
      call alloc_covered(bf(b)%covered2, geoblock(b)%face(2)%Nm, geoblock(b)%face(2)%Nn)
      call alloc_covered(bf(b)%covered3, geoblock(b)%face(3)%Nm, geoblock(b)%face(3)%Nn)
      call alloc_covered(bf(b)%covered4, geoblock(b)%face(4)%Nm, geoblock(b)%face(4)%Nn)
      call alloc_covered(bf(b)%covered5, geoblock(b)%face(5)%Nm, geoblock(b)%face(5)%Nn)
      call alloc_covered(bf(b)%covered6, geoblock(b)%face(6)%Nm, geoblock(b)%face(6)%Nn)
    enddo
    nf = section('FACES')
    do q = 1, nf
      call next_line('a line of FACES, block d i j k Sx Sy Sz xf yf zf')
      read(line, *, iostat=ios) ia(1:5), ra(1:6)
      if (ios /= 0) call syntax('a line of FACES, block d i j k Sx Sy Sz xf yf zf')
      b = ia(1)
      d = ia(2)
      idx = ia(3:5)
      if (b < 1 .or. b > nb) call out_of_range('FACES', 'block', [b, idx])
      if (d < 1 .or. d > 3) call out_of_range('FACES', 'face', [b, idx])
      dims = [geoblock(b)%Nx, geoblock(b)%Ny, geoblock(b)%Nz]
      lo = 1
      lo(d) = 0
      if (any(idx < lo) .or. any(idx > dims)) call out_of_range('FACES', 'face', [b, idx])
      if (.not. allocated(bf(b)%dir(d)%d)) then
        allocate(bf(b)%dir(d)%d(lo(1):dims(1), lo(2):dims(2), lo(3):dims(3)), source=0_I1)
      endif
      if (bf(b)%dir(d)%d(idx(1), idx(2), idx(3)) /= 0_I1) call refuse('cut.txt: FACES line '//itoa(l)//': block '// &
        itoa(b)//' face '//itoa(d)//' '//itoa(idx(1))//' '//itoa(idx(2))//' '//itoa(idx(3))//' is listed twice')
      bf(b)%dir(d)%d(idx(1), idx(2), idx(3)) = 1_I1
      if (idx(d) /= 0 .and. idx(d) /= dims(d)) cycle
      f = 2*d - merge(1, 0, idx(d) == 0)
      if (idx(d) == 0) idx(d) = 1
      call geoblock(b)%ijk2fmn(idx(1), idx(2), idx(3), f, m, n)
      call set_covered(bf(b), f, m, n)
    enddo

    ! ---- PIECES, kept per cut cell
    npc = section('PIECES')
    allocate(tH(5, npc), tS(3, npc), tX(3, npc), pcLine(npc))
    do p = 1, npc
      call next_line('a line of PIECES, Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp')
      read(line, *, iostat=ios) ia(1:9), ra(1:6)
      if (ios /= 0) call syntax('a line of PIECES, Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp')
      if (.not. in_block(ia(1:4))) call out_of_range('PIECES', 'cell', ia(1:4))
      if (ia(5) < 1 .or. ia(5) > 6) call out_of_range('PIECES', 'facelet', ia(1:4))
      d = (ia(5) + 1)/2
      dims = [geoblock(ia(1))%Nx, geoblock(ia(1))%Ny, geoblock(ia(1))%Nz]
      if (ia(1+d) /= merge(1, dims(d), mod(ia(5), 2) == 1)) call out_of_range('PIECES', 'facelet', ia(1:4))
      if (.not. in_block(ia(6:9)) .or. ia(6) == ia(1)) call out_of_range('PIECES', 'cell', ia(6:9))
      if (.not. is_pair(ia(1), ia(6))) call refuse('cut.txt: piece '//itoa(p)//': block '//itoa(ia(1))// &
                                                   ' does not cut block '//itoa(ia(6))//' (PAIRS)')
      call geoblock(ia(1))%ijk2fmn(ia(2), ia(3), ia(4), ia(5), m, n)
      c = cutBlk(ia(6))%line(ia(7), ia(8), ia(9))
      q = 0
      if (c > 0) q = cls(c)
      if (q /= 1) call refuse('cut.txt: piece '//itoa(p)//' names a cell of G that is not cut ('// &
                              cell_txt(ia(6:9))//')')
      if (geoblock(ia(1))%face(ia(5))%cell(m, n)%bcdef /= 105) call refuse('cut.txt: piece '//itoa(p)// &
        ' names a facelet of H that is not 105 (block '//itoa(ia(1))//' face '//itoa(ia(5))//' cell ('//itoa(m)// &
        ','//itoa(n)//'))')
      tH(:, p)  = ia(1:5)
      tS(:, p)  = ra(1:3)
      tX(:, p)  = ra(4:6)
      pcLine(p) = c
    enddo

    ! ---- RETIRED: the donors of each retired cell (its search seeds), their weights
    nr = section('RETIRED')
    allocate(hasRet(nc), source=.false.)
    allocate(rFirst(nc), rCount(nc), source=0)
    allocate(rSeed(4, 64))
    nRSeed = 0
    do q = 1, nr
      call next_line('a line of RETIRED, block i j k nd')
      read(line, *, iostat=ios) ia(1:5)
      if (ios /= 0) call syntax('a line of RETIRED, block i j k nd')
      if (.not. in_block(ia(1:4))) call out_of_range('RETIRED', 'cell', ia(1:4))
      c = cutBlk(ia(1))%line(ia(2), ia(3), ia(4))
      if (c == 0) call refuse('cut.txt: the retired cells and the RETIRED records differ ('//cell_txt(ia(1:4))//')')
      if (cls(c) /= 2) call refuse('cut.txt: the retired cells and the RETIRED records differ ('//cell_txt(ia(1:4))//')')
      if (hasRet(c)) call refuse('cut.txt: RETIRED line '//itoa(l)//': '//cell_txt(ia(1:4))//' is listed twice')
      hasRet(c) = .true.
      nd = ia(5)
      if (nd < 1) call syntax('a line of RETIRED, block i j k nd with nd > 0')
      lhead = l
      wsum = 0._R8
      wbad = 0.5_R8
      rFirst(c) = nRSeed + 1
      do p = 1, nd
        call next_line('a donor line of RETIRED, Hb Hi Hj Hk weight')
        read(line, *, iostat=ios) ia(6:9), ra(1)
        if (ios /= 0) call syntax('a donor line of RETIRED, Hb Hi Hj Hk weight')
        if (.not. ghost_ok(ia(6:9))) call refuse('cut.txt: RETIRED donor ('//cell_txt(ia(6:9))//') is neither a cell'// &
          ' of block '//itoa(ia(6))//' nor of its first ghost layer across one face')
        if (in_block(ia(6:9))) then
          if (cutBlk(ia(6))%cls(ia(7), ia(8), ia(9)) == 2) &
            call refuse('cut.txt: RETIRED donor ('//cell_txt(ia(6:9))//') is a retired cell')
        endif
        if (.not. is_pair(ia(6), ia(1))) call refuse('cut.txt: RETIRED donor ('//cell_txt(ia(6:9))// &
                                                     ') is not in a block that cuts block '//itoa(ia(1)))
        if (.not. (ra(1) >= 0._R8 .and. ra(1) <= 1._R8)) wbad = ra(1)
        wsum = wsum + ra(1)
        call add_seed(rSeed, nRSeed, rFirst(c), rCount(c), clamp(ia(6:9)))
      enddo
      if (.not. (wbad >= 0._R8 .and. wbad <= 1._R8)) call refuse('cut.txt: RETIRED line '//itoa(lhead)// &
        ': a weight of '//cell_txt(ia(1:4))//' is outside [0, 1]')
      if (.not. (abs(wsum - 1._R8) <= WSUM_TOL)) call refuse('cut.txt: RETIRED line '//itoa(lhead)// &
        ': the weights of '//cell_txt(ia(1:4))//' do not sum to 1')
    enddo
    close(u)
    do c = 1, nc
      if (cls(c) == 2 .and. .not. hasRet(c)) &
        call refuse('cut.txt: the retired cells and the RETIRED records differ ('//cell_txt(cl4(:, c))//')')
    enddo

    ! ---- groups: the file's ids (numbered over the mesh) in increasing order become groups 1..nGroups
    order = pack([(c, c = 1, nc)], fid > 0)
    call sort_by_key(fid, order)
    allocate(grpHold(4, size(order)/2 + 1), grpOther(4, size(order)/2 + 1), grpVol(size(order)/2 + 1), &
             grpFileId(size(order)/2 + 1))
    q = 1
    do while (q <= size(order))
      g = fid(order(q))
      p = q
      do while (p < size(order))
        if (fid(order(p + 1)) /= g) exit
        p = p + 1
      enddo
      if (p - q /= 1) call refuse('cut.txt: group '//itoa(g)//' is not a pair of one cut cell below half open and '// &
                                  'one partner')
      call make_group(order(q), order(p), g)
      q = p + 1
    enddo

    ! ---- a cut cell with less than half of its volume open (beyond the band) is in a group
    do c = 1, nc
      if (cls(c) /= 1 .or. fid(c) /= 0) cycle
      v = cvol(c)/geoblock(cl4(1, c))%cellVol(cl4(2, c), cl4(3, c), cl4(4, c))
      if (v < 0.5_R8 - MERGE_BAND) call refuse('cut.txt: '//cell_txt(cl4(:, c))//': open fraction '//ftoa(v)// &
                                               ' below 0.5 and no group')
    enddo

    ! ---- the face neighbours of a retired cell in its block are cut or retired: an untouched cell never borders H
    do c = 1, nc
      if (cls(c) /= 2) cycle
      do d = 1, 3
        do q = -1, 1, 2
          idx = cl4(2:4, c)
          idx(d) = idx(d) + q
          if (.not. in_block([cl4(1, c), idx])) cycle
          if (cutBlk(cl4(1, c))%cls(idx(1), idx(2), idx(3)) == 0) call refuse('cut.txt: '//cell_txt(cl4(:, c))// &
            ' is retired beside a cell that is neither cut nor retired')
        enddo
      enddo
    enddo

    ! ---- the cells' data: the position of a listed cell, the volume and the holder of every cell; the counts
    do c = 1, nc
      cutBlk(cl4(1, c))%xref(:, cl4(2, c), cl4(3, c), cl4(4, c)) = cx(:, c)
      if (cls(c) == 1) cutBlk(cl4(1, c))%vown(cl4(2, c), cl4(3, c), cl4(4, c)) = cvol(c)
      if (cls(c) /= 2) cutBlk(cl4(1, c))%vsm(cl4(2, c), cl4(3, c), cl4(4, c)) = cvol(c)
    enddo
    do b = 1, nb
      call build_mask(b)
    enddo
    do b = 1, nb
      do k = 1, geoblock(b)%Nz; do j = 1, geoblock(b)%Ny; do i = 1, geoblock(b)%Nx
        g = cutBlk(b)%grp(i, j, k)
        if (cutBlk(b)%cls(i, j, k) == 2) then
          cutBlk(b)%hold(:, i, j, k) = 0
          cutBlk(b)%vown(i, j, k)    = 0._R8
        elseif (g > 0) then
          cutBlk(b)%hold(:, i, j, k) = grpHold(:, g)
          cutBlk(b)%vown(i, j, k)    = grpVol(g)
        else
          cutBlk(b)%hold(:, i, j, k) = [b, i, j, k]
        endif
      enddo; enddo; enddo
    enddo
    ncls = 0
    do c = 1, nc
      ncls(cls(c)) = ncls(cls(c)) + 1
    enddo
    nCutCells = ncls(1)
    nRetired  = ncls(2)

    ! ---- the pieces grouped by cut cell; the search seeds: of a cut cell the cells of H behind its pieces, of a
    !      retired cell its donors
    allocate(pcFirst(nc), pcCount(nc), pcN(nc), source=0)
    do p = 1, npc
      pcCount(pcLine(p)) = pcCount(pcLine(p)) + 1
    enddo
    q = 1
    do c = 1, nc
      pcFirst(c) = q
      q = q + pcCount(c)
    enddo
    allocate(pcH(5, npc), source=0)
    allocate(pcS(3, npc), pcX(3, npc), source=0._R8)
    do p = 1, npc
      c = pcLine(p)
      q = pcFirst(c) + pcN(c)
      pcH(:, q) = tH(:, p)
      pcS(:, q) = tS(:, p)
      pcX(:, q) = tX(:, p)
      pcN(c) = pcN(c) + 1
    enddo
    allocate(seedFirst(nc), seedCount(nc), source=0)
    allocate(seedCell(4, 64))
    nSeed = 0
    do c = 1, nc
      seedFirst(c) = nSeed + 1
      if (cls(c) == 1) then
        do p = pcFirst(c), pcFirst(c) + pcCount(c) - 1
          call add_seed(seedCell, nSeed, seedFirst(c), seedCount(c), pcH(1:4, p))
        enddo
      elseif (cls(c) == 2) then
        do p = rFirst(c), rFirst(c) + rCount(c) - 1
          call add_seed(seedCell, nSeed, seedFirst(c), seedCount(c), rSeed(:, p))
        enddo
      endif
    enddo
    seedCell = seedCell(:, 1:nSeed)
    grpHold = grpHold(:, 1:nGroups)
    grpOther = grpOther(:, 1:nGroups)
    grpVol = grpVol(1:nGroups)
    grpFileId = grpFileId(1:nGroups)

    ! ---- the 105 and 106 records: their layer-1 donors (the ones IGLOO keeps) and weights
    do b = 1, nb
      do f = 1, 6
        if (.not. allocated(geoblock(b)%face(f)%cell)) cycle
        do n = 1, geoblock(b)%face(f)%Nn; do m = 1, geoblock(b)%face(f)%Nm
          if (geoblock(b)%face(f)%cell(m, n)%bcdef == 105 .or. geoblock(b)%face(f)%cell(m, n)%bcdef == 106) &
            call check_donors(b, f, m, n)
        enddo; enddo
      enddo
    enddo

    ! ---- an inlet facelet that H covers: its cell retired, or cut with the face in FACES
    do b = 1, nb
      do f = 1, 6
        if (.not. allocated(geoblock(b)%face(f)%cell)) cycle
        do n = 1, geoblock(b)%face(f)%Nn; do m = 1, geoblock(b)%face(f)%Nm
          select case (geoblock(b)%face(f)%cell(m, n)%bcdef)
          case (401:403, 411, 413)
            call geoblock(b)%fmn2ijk(f, m, n, i, j, k)
            q = cutBlk(b)%cls(i, j, k)
            if (q == 2 .or. (q == 1 .and. is_covered(bf(b), f, m, n))) &
              call refuse('block '//itoa(b)//' face '//itoa(f)//' cell ('//itoa(m)//','//itoa(n)// &
                          '): an inlet facelet is covered by block '//itoa(owner_block(b, i, j, k))// &
                          ' (cut-overlap): not supported')
          end select
        enddo; enddo
      enddo
    enddo

    cutMesh = .true.
    if (mpi_is_root) write(*,'(A,6(I0,A))') ' [IGLOO] cut-overlap: ', size(cutPairs), ' pair(s), ', n105, &
      ' owner facelets (105), ', n106, ' cut-block facelets (106), ', nCutCells, ' cut cells (', nGroups, &
      ' groups), ', nRetired, ' retired cells'

  contains

    !> The next line of the file into line; a file that ends before it is refused.
    subroutine next_line(what)
      character(len=*), intent(in) :: what
      read(u, '(A)', iostat=ios) line
      l = l + 1
      if (ios /= 0) call syntax(what)
    end subroutine next_line

    !> The header line of a section, <key> <count>: the count.
    integer function section(key_expected) result(cnt)
      character(len=*), intent(in) :: key_expected
      call next_line('the line '//key_expected//' <count>')
      read(line, *, iostat=ios) key, cnt
      if (ios /= 0 .or. trim(key) /= key_expected .or. cnt < 0) call syntax('the line '//key_expected//' <count>')
    end function section

    subroutine syntax(what)
      character(len=*), intent(in) :: what
      call refuse('cut.txt: line '//itoa(l)//': cannot read '//what)
    end subroutine syntax

    subroutine out_of_range(sec, what, c4)
      character(len=*), intent(in) :: sec, what
      integer,          intent(in) :: c4(4)
      call refuse('cut.txt: '//sec//' line '//itoa(l)//': '//what//' out of range ('//cell_txt(c4)//')')
    end subroutine out_of_range

    !> Cell [b, i, j, k] is an interior cell of a block of the mesh.
    logical function in_block(c4)
      integer, intent(in) :: c4(4)
      in_block = c4(1) >= 1 .and. c4(1) <= nb
      if (in_block) in_block = all(c4(2:4) >= 1 .and. c4(2:4) <= [geoblock(c4(1))%Nx, geoblock(c4(1))%Ny, &
                                                                  geoblock(c4(1))%Nz])
    end function in_block

    !> Cell [b, i, j, k] is an interior cell of block b or of its first ghost layer across one face (one index 0 or
    !  N + 1, the other two inside): not across an edge or a corner.
    logical function ghost_ok(c4)
      integer, intent(in) :: c4(4)
      integer :: nn(3)
      ghost_ok = c4(1) >= 1 .and. c4(1) <= nb
      if (.not. ghost_ok) return
      nn = [geoblock(c4(1))%Nx, geoblock(c4(1))%Ny, geoblock(c4(1))%Nz]
      ghost_ok = all(c4(2:4) >= 0 .and. c4(2:4) <= nn + 1) .and. count(c4(2:4) < 1 .or. c4(2:4) > nn) <= 1
    end function ghost_ok

    !> As a search seed, a donor of the first ghost layer stands for the interior cell behind it.
    function clamp(c4) result(s)
      integer, intent(in) :: c4(4)
      integer :: s(4)
      s(1) = c4(1)
      s(2:4) = max(1, min(c4(2:4), [geoblock(c4(1))%Nx, geoblock(c4(1))%Ny, geoblock(c4(1))%Nz]))
    end function clamp

    !> Group gid of the file from its two lines a and z of CELLS: two face neighbours of one block, one cut cell with
    !  less than half of its volume open, the other untouched or cut with half or more open (within the band); held by
    !  the lower (k, j, i) member; its volume the sum of the two printed volumes.
    subroutine make_group(a, z, gid)
      integer, intent(in) :: a, z, gid
      real(R8) :: fr(2)
      integer  :: s, mm(2), h
      logical  :: ok
      mm = [a, z]
      do s = 1, 2
        fr(s) = 1._R8
        if (cls(mm(s)) == 1) fr(s) = cvol(mm(s))/geoblock(cl4(1, mm(s)))%cellVol(cl4(2, mm(s)), cl4(3, mm(s)), &
                                                                                cl4(4, mm(s)))
      enddo
      ok = cl4(1, a) == cl4(1, z) .and. sum(abs(cl4(2:4, a) - cl4(2:4, z))) == 1 .and. cls(a) /= 2 .and. cls(z) /= 2
      if (ok) ok = (cls(a) == 1 .and. fr(1) < 0.5_R8 .and. fr(2) >= 0.5_R8 - MERGE_BAND) .or. &
                   (cls(z) == 1 .and. fr(2) < 0.5_R8 .and. fr(1) >= 0.5_R8 - MERGE_BAND)
      if (.not. ok) call refuse('cut.txt: group '//itoa(gid)//' is not a pair of one cut cell below half open and '// &
                                'one partner')
      h = a
      do s = 4, 2, -1
        if (cl4(s, a) /= cl4(s, z)) then
          h = merge(a, z, cl4(s, a) < cl4(s, z))
          exit
        endif
      enddo
      nGroups = nGroups + 1
      grpHold(:, nGroups)  = cl4(:, h)
      grpOther(:, nGroups) = cl4(:, merge(z, a, h == a))
      grpVol(nGroups)      = cvol(a) + cvol(z)
      grpFileId(nGroups)  = gid
      cutBlk(cl4(1, a))%grp(cl4(2, a), cl4(3, a), cl4(4, a)) = nGroups
      cutBlk(cl4(1, z))%grp(cl4(2, z), cl4(3, z), cl4(4, z)) = nGroups
    end subroutine make_group

    !> The layer-1 donors of the 105 or 106 facelet (m, n) of face f of block bb: a 105 facelet on a block that cuts
    !  another (H), a 106 facelet on a block another cuts (G), at least one donor; the donors cells of another block of
    !  the mesh, of a block bb cuts (105) or that cuts bb (106); a 105 donor a cell of G that is not retired and, in a
    !  group, its holder; a 106 donor a cell of H or of its first ghost layer across one face; the weights summing to 1.
    subroutine check_donors(bb, ff, mm, nn)
      integer, intent(in) :: bb, ff, mm, nn
      integer :: dd, code, c4(4)
      character(len=:), allocatable :: ft
      code = geoblock(bb)%face(ff)%cell(mm, nn)%bcdef
      ft = 'block '//itoa(bb)//' face '//itoa(ff)//' cell ('//itoa(mm)//','//itoa(nn)//')'
      if (code == 105 .and. .not. any(cutPairs(:)%H == bb)) call refuse('bc.txt: a 105 facelet ('//ft// &
                                                                         ') is on a block that cuts no block (PAIRS)')
      if (code == 106 .and. .not. any(cutPairs(:)%G == bb)) call refuse('bc.txt: a 106 facelet ('//ft// &
                                                                         ') is on a block no block cuts (PAIRS)')
      if (geoblock(bb)%face(ff)%cell(mm, nn)%chimN(1) < 1) &
        call refuse('bc.txt: a '//itoa(code)//' facelet ('//ft//') has no layer-1 donor')
      do dd = 1, geoblock(bb)%face(ff)%cell(mm, nn)%chimN(1)
        c4 = geoblock(bb)%face(ff)%cell(mm, nn)%chimDonor(dd, :)
        if (c4(1) < 1 .or. c4(1) > nb .or. c4(1) == bb) &
          call refuse('bc.txt: a '//itoa(code)//' donor ('//cell_txt(c4)//') is not a cell of another block of the mesh')
        if (code == 105) then
          if (.not. in_block(c4)) &
            call refuse('bc.txt: a 105 donor ('//cell_txt(c4)//') is not a cell of another block of the mesh')
          if (cutBlk(c4(1))%cls(c4(2), c4(3), c4(4)) == 2) &
            call refuse('bc.txt: a 105 donor ('//cell_txt(c4)//') is a retired cell')
          if (any(cutBlk(c4(1))%hold(:, c4(2), c4(3), c4(4)) /= c4)) &
            call refuse('bc.txt: a 105 donor ('//cell_txt(c4)//') is a group''s member other than its holder')
          if (.not. is_pair(bb, c4(1))) &
            call refuse('bc.txt: a 105 donor ('//cell_txt(c4)//') is not in a block that block '//itoa(bb)//' cuts')
        else
          if (.not. ghost_ok(c4)) call refuse('bc.txt: a 106 donor ('//cell_txt(c4)//') is neither a cell of block '// &
                                              itoa(c4(1))//' nor of its first ghost layer across one face')
          if (.not. is_pair(c4(1), bb)) &
            call refuse('bc.txt: a 106 donor ('//cell_txt(c4)//') is not in a block that cuts block '//itoa(bb))
        endif
      enddo
      if (.not. (abs(sum(geoblock(bb)%face(ff)%cell(mm, nn)%chimW) - 1._R8) <= WSUM_TOL)) &
        call refuse('bc.txt: the layer-1 donors of a '//itoa(code)//' facelet ('//ft//') do not sum to 1')
    end subroutine check_donors

    !> Block hb cuts block gb: a line of PAIRS.
    logical function is_pair(hb, gb)
      integer, intent(in) :: hb, gb
      is_pair = any(cutPairs(:)%H == hb .and. cutPairs(:)%G == gb)
    end function is_pair

    !> The owner block of the overlap that covers a cell of block bb: the block of its first search seed, else the
    !  owner of the first pair that cuts bb.
    integer function owner_block(bb, ii, jj, kk)
      integer, intent(in) :: bb, ii, jj, kk
      integer :: cc, pp
      owner_block = 0
      cc = cutBlk(bb)%line(ii, jj, kk)
      if (cc > 0) then
        if (seedCount(cc) > 0) owner_block = seedCell(1, seedFirst(cc))
      endif
      do pp = 1, size(cutPairs)
        if (owner_block == 0 .and. cutPairs(pp)%G == bb) owner_block = cutPairs(pp)%H
      enddo
    end function owner_block

  end subroutine read_cut_file


  !> The cell [i, j, k] of block b that holds a deposit made in geometry cell (i, j, k): the cell itself, or on a
  !  cut-overlap mesh the holder of its group (a cell of the same block). No parcel is located in a retired cell; one
  !  stands for itself.
  pure function deposit_cell(b, i, j, k) result(c)
    implicit none
    integer, intent(in) :: b, i, j, k
    integer :: c(3)
    c = [i, j, k]
    if (.not. cutMesh) return
    if (cutBlk(b)%cls(i, j, k) /= 2) c = cutBlk(b)%hold(2:4, i, j, k)
  end function deposit_cell


  !> The volume a per-volume deposit held by cell (i, j, k) of block b is divided by: v, the cell's volume, or on a
  !  cut-overlap mesh the volume the cell's data refer to (its open volume, its group's).
  pure real(R8) function deposit_volume(b, i, j, k, v) result(vol)
    implicit none
    integer,  intent(in) :: b, i, j, k
    real(R8), intent(in) :: v
    vol = v
    if (.not. cutMesh) return
    if (cutBlk(b)%vown(i, j, k) > 0._R8) vol = cutBlk(b)%vown(i, j, k)
  end function deposit_volume


  !> Block h is the owner block of a pair whose cut block is g (a line of PAIRS); false off a cut-overlap mesh.
  pure logical function owns_block(h, g)
    implicit none
    integer, intent(in) :: h, g
    owns_block = .false.
    if (.not. cutMesh) return
    owns_block = any(cutPairs(:)%H == h .and. cutPairs(:)%G == g)
  end function owns_block


  !> The distance along the unit direction dir from x to the nearest plane of a piece of the cut cell of CELLS line
  !  c that dir crosses into the owner block (a piece's area vector points out of H, so dir . S < 0); -1 when dir
  !  crosses none ahead of x.
  pure real(R8) function piece_distance(c, x, dir) result(s)
    implicit none
    integer,  intent(in) :: c
    real(R8), intent(in) :: x(3), dir(3)
    real(R8) :: n(3), a, dn, t
    integer  :: p
    s = -1._R8
    do p = pcFirst(c), pcFirst(c) + pcCount(c) - 1
      a = norm2(pcS(:, p))
      if (.not. (a > 0._R8)) cycle
      n  = pcS(:, p)/a
      dn = dot_product(dir, n)
      if (.not. (dn < 0._R8)) cycle
      t = dot_product(x - pcX(:, p), n)/(-dn)
      if (t < 0._R8) t = 0._R8
      if (s < 0._R8 .or. t < s) s = t
    enddo
  end function piece_distance


  !> The faces of block b the smoothing keeps closed, every face of a retired cell (the block's own faces included),
  !  unless they are known already.
  subroutine build_mask(b)
    implicit none
    integer, intent(in) :: b
    integer :: nx, ny, nz
    logical, allocatable :: r(:,:,:)
    if (allocated(cutBlk(b)%shut%x)) return
    nx = size(cutBlk(b)%cls, 1); ny = size(cutBlk(b)%cls, 2); nz = size(cutBlk(b)%cls, 3)
    allocate(r(0:nx+1, 0:ny+1, 0:nz+1), source=.false.)
    r(1:nx, 1:ny, 1:nz) = cutBlk(b)%cls == 2
    allocate(cutBlk(b)%shut%x(0:nx, ny, nz), cutBlk(b)%shut%y(nx, 0:ny, nz), cutBlk(b)%shut%z(nx, ny, 0:nz))
    cutBlk(b)%shut%x = r(0:nx, 1:ny, 1:nz) .or. r(1:nx+1, 1:ny, 1:nz)
    cutBlk(b)%shut%y = r(1:nx, 0:ny, 1:nz) .or. r(1:nx, 1:ny+1, 1:nz)
    cutBlk(b)%shut%z = r(1:nx, 1:ny, 0:nz) .or. r(1:nx, 1:ny, 1:nz+1)
  end subroutine build_mask


  !> One field of every block of a cut-overlap mesh through the mollifier's npass passes (mollifyBlocks, its links
  !  and 102 donors), on the cells' own volumes, no flux across a face with a retired cell on either side (a linked
  !  face included). extensive: q holds the cells' totals (a source), else their values per volume (an Eulerian
  !  density, per the group's volume on a group's members). During the passes both members of a group carry the
  !  group's value per volume (its members' totals over the group's volume, or the sum of its members' values); after
  !  them the group's total goes back to its holder, the other member 0 (extensive), or both members take the group's
  !  mean per volume. A retired cell keeps its value (none is deposited there). Without passes only the groups are
  !  gathered. exchanged: mollifyBlocks's.
  subroutine cut_smooth(q, links, npass, ndim, extensive, donors, exchanged)
    implicit none
    type(blockField), intent(inout)         :: q(:)
    type(cellLink),   intent(in)            :: links(:)
    integer,          intent(in)            :: npass, ndim
    logical,          intent(in)            :: extensive
    type(linkDonors), intent(in),  optional :: donors
    real(R8),         intent(out), optional :: exchanged(:)
    type(blockField), allocatable :: vol(:)
    type(faceMask),   allocatable :: shut(:)
    integer  :: b, g, l, h(4), o(4)
    real(R8) :: vh, vo, qg

    if (present(exchanged)) exchanged = 0._R8
    if (npass <= 0) then
      do g = 1, nGroups
        h = grpHold(:, g); o = grpOther(:, g)
        qg = q(h(1))%q(h(2), h(3), h(4)) + q(o(1))%q(o(2), o(3), o(4))
        q(h(1))%q(h(2), h(3), h(4)) = qg
        q(o(1))%q(o(2), o(3), o(4)) = merge(0._R8, qg, extensive)
      enddo
      return
    endif

    allocate(vol(size(q)), shut(size(q)))
    do b = 1, size(q)
      call build_mask(b)
      vol(b)%q = cutBlk(b)%vsm
      shut(b) = cutBlk(b)%shut
    enddo
    do l = 1, size(links)
      if (links(l)%dir <= 0) cycle
      if (cutBlk(links(l)%pb)%cls(links(l)%pi, links(l)%pj, links(l)%pk) /= 2) cycle
      associate (c => links(l))
        select case (c%f)
        case (1); shut(c%b)%x(c%i - 1, c%j, c%k) = .true.
        case (2); shut(c%b)%x(c%i,     c%j, c%k) = .true.
        case (3); shut(c%b)%y(c%i, c%j - 1, c%k) = .true.
        case (4); shut(c%b)%y(c%i, c%j,     c%k) = .true.
        case (5); shut(c%b)%z(c%i, c%j, c%k - 1) = .true.
        case (6); shut(c%b)%z(c%i, c%j, c%k)     = .true.
        end select
      end associate
    enddo
    do g = 1, nGroups
      h = grpHold(:, g); o = grpOther(:, g)
      vh = cutBlk(h(1))%vsm(h(2), h(3), h(4)); vo = cutBlk(o(1))%vsm(o(2), o(3), o(4))
      qg = q(h(1))%q(h(2), h(3), h(4)) + q(o(1))%q(o(2), o(3), o(4))
      if (extensive) qg = qg/(vh + vo)
      q(h(1))%q(h(2), h(3), h(4)) = qg
      q(o(1))%q(o(2), o(3), o(4)) = qg
    enddo
    if (extensive) then
      do b = 1, size(q)
        where (cutBlk(b)%grp == 0) q(b)%q = q(b)%q/vol(b)%q
      enddo
    endif

    call mollifyBlocks(q, vol, links, npass, ndim, donors, exchanged, closed=shut)

    if (extensive) then
      do b = 1, size(q)
        q(b)%q = q(b)%q*vol(b)%q
      enddo
    endif
    do g = 1, nGroups
      h = grpHold(:, g); o = grpOther(:, g)
      vh = cutBlk(h(1))%vsm(h(2), h(3), h(4)); vo = cutBlk(o(1))%vsm(o(2), o(3), o(4))
      if (extensive) then
        q(h(1))%q(h(2), h(3), h(4)) = q(h(1))%q(h(2), h(3), h(4)) + q(o(1))%q(o(2), o(3), o(4))
        q(o(1))%q(o(2), o(3), o(4)) = 0._R8
      else
        qg = (q(h(1))%q(h(2), h(3), h(4))*vh + q(o(1))%q(o(2), o(3), o(4))*vo)/(vh + vo)
        q(h(1))%q(h(2), h(3), h(4)) = qg
        q(o(1))%q(o(2), o(3), o(4)) = qg
      endif
    enddo
  end subroutine cut_smooth


  !> The source totals (mass of each row, momentum, energy) of every block through cut_smooth, field by field;
  !  exchanged(iv, b) as mollifySourceBlocks's.
  subroutine cut_mollify_sources(src, links, donors, exchanged)
    use IGLOO_data_block, only: obj_sourceblock
    use IGLOO_variables,  only: mesh2D, mollifyPasses, nsm
    implicit none
    type(obj_sourceblock), intent(inout) :: src(:)
    type(cellLink),        intent(in)    :: links(:)
    type(linkDonors),      intent(in)    :: donors
    real(R8),              intent(out)   :: exchanged(:,:)
    type(blockField), allocatable :: fld(:)
    integer :: b, iv

    allocate(fld(size(src)))
    do iv = 1, nsm() + 4
      do b = 1, size(src)
        if (iv <= nsm()) then
          fld(b)%q = src(b)%sourceMass(iv,:,:,:)
        elseif (iv <= nsm() + 3) then
          fld(b)%q = src(b)%sourceMom(iv-nsm(),:,:,:)
        else
          fld(b)%q = src(b)%sourceEn
        endif
      enddo
      call cut_smooth(fld, links, mollifyPasses, merge(2, 3, mesh2D), .true., donors, exchanged(iv,:))
      do b = 1, size(src)
        if (iv <= nsm()) then
          src(b)%sourceMass(iv,:,:,:) = fld(b)%q
        elseif (iv <= nsm() + 3) then
          src(b)%sourceMom(iv-nsm(),:,:,:) = fld(b)%q
        else
          src(b)%sourceEn = fld(b)%q
        endif
      enddo
    enddo
  end subroutine cut_mollify_sources


  !> One family's Eulerian densities (rho, rho*u, rho*e, n) of every block through cut_smooth, field by field.
  subroutine cut_mollify_euler(eul, links, donors)
    use IGLOO_data_block, only: obj_eulerblock
    use IGLOO_variables,  only: mesh2D, mollifyPasses
    implicit none
    type(obj_eulerblock), intent(inout) :: eul(:)
    type(cellLink),       intent(in)    :: links(:)
    type(linkDonors),     intent(in)    :: donors
    type(blockField), allocatable :: fld(:)
    integer :: b, iv

    allocate(fld(size(eul)))
    do iv = 1, 6
      do b = 1, size(eul)
        select case (iv)
        case (1);    fld(b)%q = eul(b)%density
        case (2:4);  fld(b)%q = eul(b)%velocity(iv-1,:,:,:)
        case (5);    fld(b)%q = eul(b)%temperature
        case (6);    fld(b)%q = eul(b)%np
        end select
      enddo
      call cut_smooth(fld, links, mollifyPasses, merge(2, 3, mesh2D), .false., donors)
      do b = 1, size(eul)
        select case (iv)
        case (1);    eul(b)%density = fld(b)%q
        case (2:4);  eul(b)%velocity(iv-1,:,:,:) = fld(b)%q
        case (5);    eul(b)%temperature = fld(b)%q
        case (6);    eul(b)%np = fld(b)%q
        end select
      enddo
    enddo
  end subroutine cut_mollify_euler


  !> The composite of the sources: [mass (the materials' rows), momentum (3), energy] summed over every cell holding
  !  data (the cells of the owner block, the untouched and cut cells, the groups' holders), block by block.
  function cut_composite(src) result(c)
    use IGLOO_data_block, only: obj_sourceblock
    use IGLOO_variables,  only: nm
    implicit none
    type(obj_sourceblock), intent(in) :: src(:)
    real(R8) :: c(5)
    integer :: b, i, j, k
    c = 0._R8
    do b = 1, size(src)
      do k = 1, size(cutBlk(b)%cls, 3); do j = 1, size(cutBlk(b)%cls, 2); do i = 1, size(cutBlk(b)%cls, 1)
        if (any(cutBlk(b)%hold(:, i, j, k) /= [b, i, j, k])) cycle
        c(1)   = c(1)   + sum(src(b)%sourceMass(1:nm, i, j, k))
        c(2:4) = c(2:4) + src(b)%sourceMom(:, i, j, k)
        c(5)   = c(5)   + src(b)%sourceEn(i, j, k)
      enddo; enddo; enddo
    enddo
  end function cut_composite


  !> Forget a cut read before.
  subroutine reset()
    implicit none
    cutMesh = .false.
    if (allocated(cutBlk))    deallocate(cutBlk)
    if (allocated(cutPairs))  deallocate(cutPairs)
    if (allocated(pcFirst))   deallocate(pcFirst, pcCount, pcH, pcS, pcX)
    if (allocated(seedFirst)) deallocate(seedFirst, seedCount, seedCell)
    if (allocated(grpHold))   deallocate(grpHold, grpOther, grpVol, grpFileId)
    n105 = 0; n106 = 0; nCutCells = 0; nGroups = 0; nRetired = 0
  end subroutine reset


  !> Append cell s to the seed list of one cell (first .. first + cnt - 1 of list, the last ones written; nused columns
  !  of list are in use), unless it is there already.
  subroutine add_seed(list, nused, first, cnt, s)
    implicit none
    integer, allocatable, intent(inout) :: list(:,:)
    integer,              intent(inout) :: nused
    integer,              intent(in)    :: first
    integer,              intent(inout) :: cnt
    integer,              intent(in)    :: s(4)
    integer, allocatable :: t(:,:)
    integer :: q
    do q = first, first + cnt - 1
      if (all(list(:, q) == s)) return
    enddo
    if (nused == size(list, 2)) then
      allocate(t(4, 2*size(list, 2)))
      t(:, 1:nused) = list(:, 1:nused)
      call move_alloc(t, list)
    endif
    nused = nused + 1
    cnt = cnt + 1
    list(:, nused) = s
  end subroutine add_seed


  subroutine alloc_covered(a, nm, nn)
    implicit none
    logical, allocatable, intent(inout) :: a(:,:)
    integer,              intent(in)    :: nm, nn
    allocate(a(nm, nn), source=.false.)
  end subroutine alloc_covered


  !> Mark facelet (m, n) of face f covered in part by H.
  subroutine set_covered(bf, f, m, n)
    implicit none
    type(blockFaces), intent(inout) :: bf
    integer,          intent(in)    :: f, m, n
    select case (f)
    case (1); bf%covered1(m, n) = .true.
    case (2); bf%covered2(m, n) = .true.
    case (3); bf%covered3(m, n) = .true.
    case (4); bf%covered4(m, n) = .true.
    case (5); bf%covered5(m, n) = .true.
    case (6); bf%covered6(m, n) = .true.
    end select
  end subroutine set_covered


  logical function is_covered(bf, f, m, n)
    implicit none
    type(blockFaces), intent(in) :: bf
    integer,          intent(in) :: f, m, n
    select case (f)
    case (1); is_covered = bf%covered1(m, n)
    case (2); is_covered = bf%covered2(m, n)
    case (3); is_covered = bf%covered3(m, n)
    case (4); is_covered = bf%covered4(m, n)
    case (5); is_covered = bf%covered5(m, n)
    case default; is_covered = bf%covered6(m, n)
    end select
  end function is_covered


  !> Sort idx by key(idx), entries of one key in increasing idx (a heap sort on the pair).
  subroutine sort_by_key(key, idx)
    implicit none
    integer, intent(in)    :: key(:)
    integer, intent(inout) :: idx(:)
    integer :: nn, i, last, t
    nn = size(idx)
    do i = nn/2, 1, -1
      call sift(i, nn)
    enddo
    do last = nn, 2, -1
      t = idx(1)
      idx(1) = idx(last)
      idx(last) = t
      call sift(1, last - 1)
    enddo
  contains
    logical function before(a, b)
      integer, intent(in) :: a, b
      before = key(a) < key(b) .or. (key(a) == key(b) .and. a < b)
    end function before
    subroutine sift(first, last)
      integer, intent(in) :: first, last
      integer :: root, child, tt
      root = first
      do while (2*root <= last)
        child = 2*root
        if (child < last) then
          if (before(idx(child), idx(child + 1))) child = child + 1
        endif
        if (.not. before(idx(root), idx(child))) return
        tt = idx(root)
        idx(root) = idx(child)
        idx(child) = tt
        root = child
      enddo
    end subroutine sift
  end subroutine sort_by_key


  !> Refuse with the reason: the [ERROR] line, then the error stop (every rank) with the same text.
  subroutine refuse(text)
    implicit none
    character(len=*), intent(in) :: text
    write(*,'(A)') '[ERROR] IGLOO: '//text
    stopText = 'IGLOO: '//text
    error stop stopText(1:len_trim(stopText))
  end subroutine refuse


  pure function itoa(i) result(s)
    implicit none
    integer, intent(in) :: i
    character(len=:), allocatable :: s
    character(len=16) :: buf
    write(buf, '(I0)') i
    s = trim(buf)
  end function itoa


  function rtoa(x) result(s)
    implicit none
    real(R8), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=24) :: buf
    write(buf, '(ES13.6)') x
    s = trim(adjustl(buf))
  end function rtoa


  !> x to three significant digits.
  function rtoa3(x) result(s)
    implicit none
    real(R8), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=24) :: buf
    write(buf, '(ES10.2)') x
    s = trim(adjustl(buf))
  end function rtoa3


  function ftoa(x) result(s)
    implicit none
    real(R8), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=24) :: buf
    write(buf, '(F12.10)') x
    s = trim(adjustl(buf))
  end function ftoa


  !> "block b cell i j k"
  function cell_txt(c4) result(s)
    implicit none
    integer, intent(in) :: c4(4)
    character(len=:), allocatable :: s
    s = 'block '//itoa(c4(1))//' cell '//itoa(c4(2))//' '//itoa(c4(3))//' '//itoa(c4(4))
  end function cell_txt

end module IGLOO_cut
