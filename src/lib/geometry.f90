!> Point-in-cell tests and ray/face intersection for hexahedral and 2D quadrilateral cells.
module IGLOO_RayFaceIntersection3D
    use, intrinsic :: iso_fortran_env, only : R8 => real64
    use IGLOO_VectorModule, only: cross, chooseVector
    use IGLOO_variables,    only: axisym, sectorNorm, sectorTol
    implicit none

    integer, dimension(6,4), parameter :: guide = reshape([1,2,3,4, &
                                                           7,6,5,8, &
                                                           6,2,1,5, &
                                                           4,3,7,8, &
                                                           5,1,4,8, &
                                                           3,2,6,7], [6,4], order=[2,1])

    integer, dimension(3,3), parameter :: im = reshape([1,0,0, &
                                                        0,1,0, &
                                                        0,0,1], [3,3], order=[2,1])
    !> quad-edge order {-j,+i,+j,-i} -> 3D face convention {-i,+i,-j,+j}
    integer, dimension(4),   parameter :: faceMap2D(4) = [3, 2, 4, 1]

    type :: Ray_t
        real(R8) :: origin(3)
        real(R8) :: direction(3)
    end type Ray_t

    type :: Triangle_t
        real(R8) :: vertices(3,3)
    end type Triangle_t

    type :: Quadrilateral
        real(R8) :: vertices(3,4)
    end type Quadrilateral

contains

    !> Unit normal and centroid of a 4-point face: faceplane(:,1) = normal, (:,2) = centroid.
    function computeFacePlane(vertices) result(faceplane)
        implicit none
        real(R8), intent(in) :: vertices(3,4)
        real(R8) :: faceplane(3,2)
        real(R8) :: v1(3), v2(3), n(3), nmag

        v1 = vertices(:,3) - vertices(:,1)
        v2 = vertices(:,4) - vertices(:,2)
        n = cross(v1, v2)
        nmag = norm2(n)
        faceplane(:,1) = n / nmag
        faceplane(:,2) = 0.25_R8*(vertices(:,1)+vertices(:,2)+vertices(:,3)+vertices(:,4))

    end function computeFacePlane

    !> Point-in-quadrilateral test (2D cell in a 3D frame); reports the crossed edge on a miss.
    logical function isPointInsideQuadrilateral(pt, vertices, face)
      use IGLOO_VectorModule, only: normal2D
      implicit none
      real(R8), intent(in) :: pt(3)
      real(R8), intent(in) :: vertices(3,4)  !> (3,4)
      integer, optional, intent(out) :: face  !> crossed face in 3D convention (1..4 = -i,+i,-j,+j), 0 if inside
      real(R8) :: edge(3), normal(3), diff(3)
      integer  :: f
      real(R8) :: distance

      do f = 1, 4
        edge     = vertices(:,mod(f,4)+1) - vertices(:,f)
        normal   = normal2D(edge)
        diff     = pt - vertices(:,f)
        distance = dot_product(diff, normal)
        if (distance < 0._R8) then
            isPointInsideQuadrilateral = .false.
            if (present(face)) face = faceMap2D(f)
          return
        endif
      end do
      isPointInsideQuadrilateral = .true.
      if (present(face)) face = 0

    end function isPointInsideQuadrilateral

    !> The first edge of a 2D dual cell c (quad vertices, getVertices order) that pt lies beyond by more than tol --
    !  the edges of isPointInsideQuadrilateral, in its order -- with a dual cell beyond, hi the last cell index along
    !  each direction; in the 3D face convention. 0 when pt lies beyond outer edges only (no cell beyond) or inside
    !  within tol (quadTol): a point on an edge stays in its cell, as the 12-plane test keeps it in 3D.
    pure integer function quadExitWithCell(pt, vertices, c, hi, tol) result(face)
      use IGLOO_VectorModule, only: normal2D
      implicit none
      real(R8), intent(in) :: pt(3), vertices(3,4), tol
      integer,  intent(in) :: c(3), hi(3)
      real(R8) :: edge(3), normal(3), diff(3)
      integer  :: e, f, q

      face = 0
      do e = 1, 4
        edge   = vertices(:,mod(e,4)+1) - vertices(:,e)
        normal = normal2D(edge)
        diff   = pt - vertices(:,e)
        if (.not. dot_product(diff, normal) < -tol*norm2(normal)) cycle
        f = faceMap2D(e); q = (f + 1)/2
        if (mod(f,2) == 1 .and. c(q) <= 1) cycle
        if (mod(f,2) == 0 .and. c(q) >= hi(q)) cycle
        face = f
        return
      end do

    end function quadExitWithCell

    !> Containment band of a 2D cell [m]: hexTol's rule on the quad's diagonal |v3 - v1|.
    pure real(R8) function quadTol(vertices)
      implicit none
      real(R8), intent(in) :: vertices(3,4)
      quadTol = reachTol(norm2(vertices(:,3) - vertices(:,1)), maxval(abs(vertices)))
    end function quadTol

    !> Point-in-quadrilateral test within the band tol: an edge rejects pt only when pt lies beyond it by more than tol.
    pure logical function isInsideQuadBand(pt, vertices, tol)
      use IGLOO_VectorModule, only: normal2D
      implicit none
      real(R8), intent(in) :: pt(3), vertices(3,4), tol
      real(R8) :: normal(3)
      integer  :: e

      isInsideQuadBand = .false.
      do e = 1, 4
        normal = normal2D(vertices(:,mod(e,4)+1) - vertices(:,e))
        if (dot_product(pt - vertices(:,e), normal) < -tol*norm2(normal)) return
      end do
      isInsideQuadBand = .true.
    end function isInsideQuadBand

    !> pt moved inside the quadrilateral to tol from every edge it lies beyond or within tol of.
    pure function intoQuad(pt, vertices, tol) result(q)
      use IGLOO_VectorModule, only: normal2D
      implicit none
      real(R8), intent(in) :: pt(3), vertices(3,4), tol
      real(R8) :: q(3), normal(3), d
      integer  :: e

      q = pt
      do e = 1, 4
        normal = normal2D(vertices(:,mod(e,4)+1) - vertices(:,e)); normal = normal/norm2(normal)
        d = dot_product(q - vertices(:,e), normal)
        if (d < tol) q = q + (tol - d)*normal
      end do
    end function intoQuad

    !> The point the gas interpolation samples for pt: pt in 3D; in 2D its meridian point on an axisymmetric wedge
    !  (sampleGas2D), with z = 0 (interp2ndOrder2D reads x and y only).
    pure function tieSample(pt, is2D) result(ps)
      use IGLOO_variables, only: axisDir, refDir
      implicit none
      real(R8), intent(in) :: pt(3)
      logical,  intent(in) :: is2D
      real(R8) :: ps(3), s
      ps = pt
      if (.not. is2D) return
      if (axisym) then
        s = dot_product(pt, cross(axisDir, refDir))
        if (s /= 0._R8) ps = dot_product(pt, axisDir)*axisDir + hypot(dot_product(pt, refDir), s)*refDir
      endif
      ps(3) = 0._R8
    end function tieSample

    !> Gas dual cell c (its vertices; hi the last dual index along each direction) against pt moving with v, for the
    !  face rule: held -- pt inside within the containment band tol (2D quadTol; 3D the 12-plane test, hexTol) --;
    !  near -- pt within 1024 tol of a face with a dual cell of the block beyond (another cell may hold pt) --;
    !  notOut -- v leaves through none of the faces with a cell beyond that pt lies on within tol (v.n > tauV |v||n|,
    !  n the outward normal, tauV = tol / |diagonal|: the band's relative size, above the rounding of a normal built
    !  from the nodes) --; dist -- from the cell's centre, the mean of its nodes (local coordinates 1/2 of the
    !  interpolation), to the point the interpolation samples (tieSample); tang -- one of those faces has v with no
    !  normal component (|v.n| <= tauV |v||n|) --; notOutG -- the gas velocity vg leaves through none of those faces;
    !  nearF -- per face (1-6: -x, +x, -y, +y, -z, +z) whether pt is near it; tauOut, nTan(:,1:mTan) -- tauV and the
    !  normals of the faces pt lies on that v has no component across (those notOutG tests).
    subroutine dualTieState(pt, v, c, hi, vertices, is2D, held, near, notOut, dist, tol, vg, tang, notOutG, nearF, &
                            tauOut, nTan, mTan)
      use IGLOO_VectorModule, only: normal2D
      implicit none
      real(R8), intent(in)  :: pt(3), v(3), vertices(:,:)
      integer,  intent(in)  :: c(3), hi(3)
      logical,  intent(in)  :: is2D
      logical,  intent(out) :: held, near, notOut
      real(R8), intent(out) :: dist, tol
      real(R8), optional, intent(in)  :: vg(3)
      logical,  optional, intent(out) :: tang, notOutG, nearF(6)
      real(R8), optional, intent(out) :: tauOut, nTan(3,6)
      integer,  optional, intent(out) :: mTan
      real(R8), parameter :: nearBand = 1024._R8
      real(R8) :: norms(3,2,6), cents(3,2,6), n(3), d, centre(3), tauV, vn
      logical  :: degen(2,6)
      integer  :: e, f, q, t, nv

      nv = merge(4, 8, is2D)
      if (is2D) then
        tol  = quadTol(vertices(:,1:4))
        held = isInsideQuadBand(pt, vertices(:,1:4), tol)
      else
        held = isPointInsideHexahedron12(pt, vertices(:,1:8))
        if (held) call precomputeHex12(vertices(:,1:8), norms, cents, degen, tol)
        if (.not. held) tol = hexTol(vertices(:,1:8))
      endif
      centre = sum(vertices(:,1:nv), dim=2)/real(nv, R8)
      if (is2D) centre(3) = 0._R8
      dist = norm2(centre - tieSample(pt, is2D))
      near = .false.; notOut = .true.
      if (present(tang)) tang = .false.
      if (present(notOutG)) notOutG = .true.
      if (present(nearF)) nearF = .false.
      if (present(mTan)) mTan = 0
      if (.not. held) return
      tauV = tol/max(norm2(vertices(:,merge(3, 7, is2D)) - vertices(:,1)), tiny(1._R8))
      if (present(tauOut)) tauOut = tauV
      do e = 1, merge(4, 6, is2D)
        if (is2D) then
          f = faceMap2D(e)
          n = -normal2D(vertices(:,mod(e,4)+1) - vertices(:,e))
          if (norm2(n) == 0._R8) cycle
          d = abs(dot_product(pt - vertices(:,e), n))/norm2(n)
        else
          f = e; n = 0._R8; d = huge(1._R8)
          do t = 1, 2
            if (degen(t,f)) cycle
            d = min(d, abs(dot_product(norms(:,t,f), pt - cents(:,t,f))))
            n = n + norms(:,t,f)
          end do
        endif
        q = (f + 1)/2
        if (mod(f,2) == 1 .and. c(q) <= 1) cycle
        if (mod(f,2) == 0 .and. c(q) >= hi(q)) cycle
        if (d > nearBand*tol) cycle
        near = .true.
        if (present(nearF)) nearF(f) = .true.
        if (d > tol) cycle
        vn = dot_product(v, n)
        if (vn > tauV*norm2(v)*norm2(n)) then
          notOut = .false.
        elseif (vn >= -tauV*norm2(v)*norm2(n)) then
          if (present(tang)) tang = .true.
          if (present(mTan)) then
            mTan = mTan + 1; nTan(:,mTan) = n
          endif
          if (present(vg) .and. present(notOutG)) then
            if (dot_product(vg, n) > tauV*norm2(vg)*norm2(n)) notOutG = .false.
          endif
        endif
      end do
    end subroutine dualTieState

    !> The face rule's choice among the n dual cells cand that hold a point: those its velocity leaves through none of
    !  the faces it lies on (notOut; all n when none), then those the gas velocity leaves through none of the faces
    !  the velocity has no component across (notOutG, when given; unchanged when none), then those whose centre is
    !  nearest (dist) to within tol (all of them when none is), then the lowest index, k before j before i (the storage
    !  order): always one of cand.
    pure function pickTie(n, cand, notOut, dist, tol, notOutG) result(c)
      implicit none
      integer,  intent(in) :: n, cand(3,n)
      logical,  intent(in) :: notOut(n)
      real(R8), intent(in) :: dist(n), tol
      logical,  optional, intent(in) :: notOutG(n)
      integer  :: c(3), m
      logical  :: sel(n)
      real(R8) :: dmin

      sel = notOut
      if (.not. any(sel)) sel = .true.
      if (present(notOutG)) then
        if (any(sel .and. notOutG)) sel = sel .and. notOutG
      endif
      dmin = minval(dist, mask=sel)
      !> none within tol of the nearest (distances not finite): the set as the velocity levels left it
      if (any(sel .and. dist <= dmin + tol)) sel = sel .and. dist <= dmin + tol
      c = huge(1)
      do m = 1, n
        if (.not. sel(m)) cycle
        if (cand(3,m) < c(3) .or. (cand(3,m) == c(3) .and. (cand(2,m) < c(2) .or. &
            (cand(2,m) == c(2) .and. cand(1,m) < c(1))))) c = cand(:,m)
      end do
    end function pickTie

    !> Point-in-hexahedron test with one plane per face (planar faces).
    logical function isPointInsideHexahedron(pt, vertices)
      implicit none
      real(R8), intent(in) :: pt(3)
      real(R8), intent(in) :: vertices(:,:)  !> (3,N)
      real(R8) :: facePlane(3,2), vert(3,4)
      integer  :: f
      real(R8) :: distance

      do f = 1, 6
        vert(:,1) = vertices(:,guide(f,1))
        vert(:,2) = vertices(:,guide(f,2))
        vert(:,3) = vertices(:,guide(f,3))
        vert(:,4) = vertices(:,guide(f,4))
        facePlane = computeFacePlane(vert)
        distance  = dot_product(facePlane(:,1), pt - facePlane(:,2))
        if (distance > 0._R8) then
          isPointInsideHexahedron = .false.
          return
        endif
      end do
      isPointInsideHexahedron = .true.

    end function isPointInsideHexahedron

    !> Point-in-hexahedron test with each face split into two triangles (12 planes); a face rejects the
    !  point when it lies beyond both triangle planes by more than hexTol(vertices).
    logical function isPointInsideHexahedron12(pt, vertices, face)
      implicit none
      real(R8), intent(in) :: pt(3)
      real(R8), intent(in) :: vertices(3,8)
      integer, optional, intent(out) :: face  !> crossed guide face 1..6 on miss, 0 if inside
      real(R8) :: v(3,3), facePlane(3,2), vert(3,4)
      real(R8), parameter :: toll=1e-20
      integer :: f, t, vertstart
      logical :: isDegenerate
      real(R8) :: distance(2), eps

      eps = hexTol(vertices)
      do f = 1, 6
        vert(:,1) = vertices(:,guide(f,1))
        vert(:,2) = vertices(:,guide(f,2))
        vert(:,3) = vertices(:,guide(f,3))
        vert(:,4) = vertices(:,guide(f,4))
        vertstart = chooseVector(vert)
        isDegenerate = .false.
        do t = 1, 2
          v(:,1) = vertices(:,guide(f,vertstart))
          v(:,2) = vertices(:,guide(f,1+mod(vertstart+t-1,4)))
          v(:,3) = vertices(:,guide(f,1+mod(vertstart+t,4)))
          facePlane = computeTrianglePlanes(v)
          if (norm2(facePlane(:,1))<toll) then
            distance(t) = 1.0_R8
            if (t==1) then
                isDegenerate = .true.
            else
                if (isDegenerate) distance(t) = -1.0_R8
            endif
          else
            distance(t) = dot_product(facePlane(:,1), pt - facePlane(:,2))
          endif
        enddo
        if (distance(1) > eps .and. distance(2) > eps) then
          isPointInsideHexahedron12 = .false.
          if (present(face)) face = f
          return
        endif
      end do
      isPointInsideHexahedron12 = .true.
      if (present(face)) face = 0

    end function isPointInsideHexahedron12

    !> How far pt lies outside a cell by its containment test [m]: in 3D the largest, over the six faces, of the
    !  smaller of the two triangle distances of isPointInsideHexahedron12 (which rejects through a face when both
    !  exceed hexTol); in 2D the largest distance beyond an edge of isPointInsideQuadrilateral. Not positive (3D:
    !  not above hexTol) for a point the test accepts. Ranks the candidates of a search that no cell accepts.
    real(R8) function cellOutDistance(pt, vertices, is2D)
      use IGLOO_VectorModule, only: normal2D
      implicit none
      real(R8), intent(in) :: pt(3)
      real(R8), intent(in) :: vertices(:,:)  !> (3,4) or (3,8)
      logical,  intent(in) :: is2D
      real(R8) :: v(3,3), facePlane(3,2), vert(3,4), edge(3), normal(3), distance(2), len
      real(R8), parameter :: toll=1e-20
      integer :: f, t, vertstart
      logical :: isDegenerate

      cellOutDistance = -huge(1._R8)
      if (is2D) then
        do f = 1, 4
          edge   = vertices(:,mod(f,4)+1) - vertices(:,f)
          normal = normal2D(edge)
          len    = norm2(normal)
          if (len < toll) cycle
          cellOutDistance = max(cellOutDistance, -dot_product(pt - vertices(:,f), normal)/len)
        end do
        return
      endif
      do f = 1, 6
        vert(:,1) = vertices(:,guide(f,1))
        vert(:,2) = vertices(:,guide(f,2))
        vert(:,3) = vertices(:,guide(f,3))
        vert(:,4) = vertices(:,guide(f,4))
        vertstart = chooseVector(vert)
        isDegenerate = .false.
        do t = 1, 2
          v(:,1) = vertices(:,guide(f,vertstart))
          v(:,2) = vertices(:,guide(f,1+mod(vertstart+t-1,4)))
          v(:,3) = vertices(:,guide(f,1+mod(vertstart+t,4)))
          facePlane = computeTrianglePlanes(v)
          if (norm2(facePlane(:,1))<toll) then
            distance(t) = 1.0_R8
            if (t==1) then
                isDegenerate = .true.
            else
                if (isDegenerate) distance(t) = -1.0_R8
            endif
          else
            distance(t) = dot_product(facePlane(:,1), pt - facePlane(:,2))
          endif
        enddo
        cellOutDistance = max(cellOutDistance, min(distance(1), distance(2)))
      end do

    end function cellOutDistance

    !> Point-in-cell dispatcher: 2D quadrilateral or 3D hexahedron (precomputed planes when given, with
    !  their tolerance tol); on a wedge also reports whether the azimuth left the sector.
    logical function isPointInsideCell(pt, vertices, is2D, norms, centroids, is_degen, crossedFace, sectorOut, tol)
      implicit none
      real(R8), intent(in) :: pt(3)
      real(R8), intent(in) :: vertices(:,:)  !> (3,4) or (3,8)
      logical,  optional, intent(in)  :: is2D
      real(R8), optional, intent(in)  :: norms(3,2,6)
      real(R8), optional, intent(in)  :: centroids(3,2,6)
      logical,  optional, intent(in)  :: is_degen(2,6)
      integer,  optional, intent(out) :: crossedFace  !> exit face on miss (3D guide 1..6 / 2D edge 1..4), 0 if inside
      logical,  optional, intent(out) :: sectorOut    !> wedge only: azimuth outside the k-plane band
      real(R8), optional, intent(in)  :: tol          !> precomputeHex12's tolerance of the cached planes
      real(R8) :: quadVert(3,4)

      !> Wedge: flag an azimuth outside the k-plane band.
      if (present(sectorOut)) then
        sectorOut = .false.
        if (axisym) sectorOut = dot_product(pt, sectorNorm(:,1)) > sectorTol .or. dot_product(pt, sectorNorm(:,2)) > sectorTol
      endif

      if (present(is2D)) then
        if (is2D) then
          if (size(vertices,2) == 8) then
            quadVert(:,1) = [vertices(1:2,2), 0._R8]  ! guide(6,1)
            quadVert(:,2) = [vertices(1:2,6), 0._R8]  ! guide(6,2)
            quadVert(:,3) = [vertices(1:2,7), 0._R8]  ! guide(6,3)
            quadVert(:,4) = [vertices(1:2,3), 0._R8]  ! guide(6,4)
            isPointInsideCell = isPointInsideQuadrilateral(pt, quadVert, crossedFace)
          else
            isPointInsideCell = isPointInsideQuadrilateral(pt, vertices, crossedFace)
          end if
          return
        end if
      end if
      ! 3D path
      if (present(norms)) then
        isPointInsideCell = isInsideHex12Fast(pt, norms, centroids, is_degen, crossedFace, tol)
      else
        isPointInsideCell = isPointInsideHexahedron12(pt, vertices, crossedFace)
      end if

    end function isPointInsideCell


    !> Whether a 4-point face is concave, seen from outside the cell.
    pure logical function isConcave(vertices)
        implicit none
        real(R8), intent(in) :: vertices(3,4)
        real(R8) :: v(3,3), v1(3), n1(3), n(3)
        real(R8), parameter :: toll=1e-20
        integer             :: t

        isConcave = .true.
        do t = 1, 2
            v(:,1+mod(4-2*t,3)) = vertices(:,1)
            v(:,1+mod(5-2*t,3)) = vertices(:,1+t)
            v(:,1+mod(6-2*t,3)) = vertices(:,2+t)
            v1 = v(:,2) - v(:,1)
            n  = cross(v1, v(:,3) - v(:,2))
            if (norm2(n)<toll) then
                isConcave = .false.
                return
            endif
            if (t==1) n1 = n/norm2(n)
        enddo
        n = cross(n/norm2(n), n1)
        if (dot_product(n, v1/norm2(v1))>=0._R8) then
            isConcave = .false.
            return
        endif

    end function isConcave

    !> Index of the cell face p lies beyond: the nearest face the containment test rejects p through (both triangle
    !  distances above hexTol), else the face of the smallest non-negative triangle distance, else the face of the
    !  nearest triangle plane; 0 for a non-finite point.
    function closestFace(p,vertices) result(face)
        implicit none
        real(R8), intent(in) :: vertices(3,8)
        real(R8), intent(in) :: p(3)
        integer              :: face
        real(R8) :: v(3,3), facePlane(3,2), vert(3,4)
        real(R8), parameter :: toll=1e-20
        integer  :: f, t, vertstart, faceOut, bestFace
        logical  :: isDegenerate
        real(R8) :: minDist, oldminDist, distance(2), raw(2), eps, minOut, bestRaw

        face = 0
        eps = hexTol(vertices)
        minOut = 1.e3_R8
        faceOut = 0
        oldminDist = 1.e3_R8
        bestRaw = -huge(1._R8)
        bestFace = 0
        do f = 1, 6
            vert(:,1) = vertices(:,guide(f,1))
            vert(:,2) = vertices(:,guide(f,2))
            vert(:,3) = vertices(:,guide(f,3))
            vert(:,4) = vertices(:,guide(f,4))
            vertstart = chooseVector(vert)
            isDegenerate = .false.
            do t = 1, 2
                v(:,1) = vertices(:,guide(f,vertstart))
                v(:,2) = vertices(:,guide(f,1+mod(vertstart+t-1,4)))
                v(:,3) = vertices(:,guide(f,1+mod(vertstart+t,4)))
                facePlane = computeTrianglePlanes(v)
                if (norm2(facePlane(:,1))<toll) then
                    distance(t) = 1.e3_R8
                    if (t==1) then
                        isDegenerate = .true.
                    else
                        if (isDegenerate) distance(t) = 1.e3_R8
                    endif
                else
                    distance(t) = dot_product(facePlane(:,1), p - facePlane(:,2))
                    if (distance(t) > bestRaw) then
                        bestRaw = distance(t)
                        bestFace = f
                    endif
                endif
                raw(t) = distance(t)
                if (distance(t) < 0._R8) distance(t) = 1.e3_R8
            enddo
            if (all(raw > eps) .and. minval(raw) < minOut) then
                faceOut = f
                minOut = minval(raw)
            endif
            minDist = minval(distance)
            if (minDist<oldminDist) then
                face = f
                oldminDist = minDist
            endif
        enddo
        if (faceOut > 0) then
            face = faceOut
        elseif (oldminDist >= 1.e3_R8) then
            face = bestFace
        endif

    end function closestFace

    !> Area of face f of a hexahedron.
    pure function computeArea(f,vertices) result(area)
        implicit none
        integer, intent(in)  :: f
        real(R8), intent(in) :: vertices(3,8)
        real(R8) :: area
        real(R8) :: v1(3), v2(3)
        integer  :: i

        area = 0.0
        do i = 2, 4, 2
            v1 = vertices(:,guide(f, i)) - vertices(:,guide(f, 1))
            v2 = vertices(:,guide(f, 3)) - vertices(:,guide(f, i))
            area = norm2(cross(v1,v2)) + area
        enddo
        area = area/2

    end function computeArea

    !> Unit normal (zero if degenerate) and centroid of a triangle: faceplane(:,1), (:,2).
     function computeTrianglePlanes(vertices) result(faceplane)
        implicit none
        real(R8), intent(in) :: vertices(3,3)
        real(R8) :: faceplane(3,2)
        real(R8) :: v1(3), v2(3), n(3)
        real(R8), parameter :: toll=1e-20

        v1 = vertices(:,2) - vertices(:,1)
        v2 = vertices(:,3) - vertices(:,2)
        n = cross(v1, v2)
        if (norm2(n)<toll) then
            faceplane(:,1) = 0.0_R8
        else
            faceplane(:,1) = n / norm2(n)
        endif
        faceplane(:,2) = (vertices(:,1)+vertices(:,2)+vertices(:,3))/3._R8

    end function computeTrianglePlanes


    !> Precomputes the 12 triangle planes (unit normals, centroids, degenerate flags) for isInsideHex12Fast,
    !  and the cell's containment tolerance hexTol.
    pure subroutine precomputeHex12(vertices, norms, centroids, is_degen, tol)
        implicit none
        real(R8), intent(in)  :: vertices(3,8)
        real(R8), intent(out) :: norms(3,2,6)
        real(R8), intent(out) :: centroids(3,2,6)
        logical,  intent(out) :: is_degen(2,6)
        real(R8), optional, intent(out) :: tol
        real(R8), parameter :: toll=1e-20
        real(R8) :: vert(3,4), v1(3), v2(3), v3(3), e1(3), e2(3), n(3), nmag
        integer  :: f, t, vs

        do f = 1, 6
            vert(:,1) = vertices(:,guide(f,1)); vert(:,2) = vertices(:,guide(f,2))
            vert(:,3) = vertices(:,guide(f,3)); vert(:,4) = vertices(:,guide(f,4))
            vs = chooseVector(vert)
            do t = 1, 2
                v1 = vertices(:,guide(f,vs))
                v2 = vertices(:,guide(f,1+mod(vs+t-1,4)))
                v3 = vertices(:,guide(f,1+mod(vs+t,4)))
                e1 = v2 - v1;  e2 = v3 - v2
                n = cross(e1, e2)
                nmag = norm2(n)
                if (nmag < toll) then
                    is_degen(t,f) = .true.
                    norms(:,t,f)  = 0._R8
                    centroids(:,t,f) = 0._R8
                else
                    is_degen(t,f) = .false.
                    norms(:,t,f)  = n / nmag
                    centroids(:,t,f) = (v1+v2+v3)/3._R8
                end if
            end do
        end do
        if (present(tol)) tol = hexTol(vertices)
    end subroutine precomputeHex12


    !> Containment tolerance of a hexahedron [m]: 1e-12 of its diagonal |v7 - v1|, at least 64 eps times
    !  the largest coordinate magnitude of its nodes (a triangle distance's rounding far from the origin).
    pure real(R8) function hexTol(vertices)
        implicit none
        real(R8), intent(in) :: vertices(3,8)
        hexTol = reachTol(norm2(vertices(:,7) - vertices(:,1)), maxval(abs(vertices)))
    end function hexTol

    !> max(1e-12 h, 64 eps L) [m]: relative to the length h, floored at the rounding of coordinates of magnitude L.
    pure real(R8) function reachTol(h, L)
        implicit none
        real(R8), intent(in) :: h, L
        reachTol = max(1.e-12_R8*h, 64._R8*epsilon(1._R8)*L)
    end function reachTol


    !> Fast point-in-hexahedron test using precomputed planes; tol: precomputeHex12's (absent: 1e-15 m).
    logical function isInsideHex12Fast(pt, norms, centroids, is_degen, face, tol)
        implicit none
        real(R8), intent(in) :: pt(3), norms(3,2,6), centroids(3,2,6)
        logical,  intent(in) :: is_degen(2,6)
        integer, optional, intent(out) :: face  !> crossed guide face 1..6 on miss, 0 if inside
        real(R8), optional, intent(in) :: tol
        real(R8) :: d1, d2, eps
        integer  :: f

        eps = 1.e-15_R8
        if (present(tol)) eps = tol
        isInsideHex12Fast = .true.
        do f = 1, 6
            if (is_degen(1,f)) then
                d1 = 1._R8
                if (is_degen(2,f)) then; d2 = -1._R8
                else; d2 = dot_product(norms(:,2,f), pt - centroids(:,2,f)); end if
            else
                d1 = dot_product(norms(:,1,f), pt - centroids(:,1,f))
                if (is_degen(2,f)) then; d2 = 1._R8
                else; d2 = dot_product(norms(:,2,f), pt - centroids(:,2,f)); end if
            end if
            if (d1 > eps .and. d2 > eps) then
                isInsideHex12Fast = .false.
                if (present(face)) face = f
                return
            end if
        end do
        if (present(face)) face = 0
    end function isInsideHex12Fast


    !> Ray/quadrilateral intersection through the two triangles of the convex split.
    logical function intersectRayQuadrilateral(ray, quad, intersectionPoint, distance)
        implicit none
        type(Ray_t),         intent(in)  :: ray
        type(Quadrilateral), intent(in)  :: quad
        real(R8),            intent(out) :: intersectionPoint(3)
        real(R8),            intent(out) :: distance
        type(Triangle_t)    :: tri1, tri2
        real(R8), parameter :: toll=1e-20, scale=1e15

        if (isConcave(quad%vertices)) then
            tri1%vertices(:,1:3) = quad%vertices(:,2:4)
            tri2%vertices(:,1:2) = quad%vertices(:,1:2)
            tri2%vertices(:,3)   = quad%vertices(:,4)
        else
            tri1%vertices(:,1:3) = quad%vertices(:,1:3)
            tri2%vertices(:,1)   = quad%vertices(:,1)
            tri2%vertices(:,2:3) = quad%vertices(:,3:4)
        endif

        intersectRayQuadrilateral = .true.
        if (.not.intersectRayTriangle(ray, tri1, intersectionPoint, distance)) then
            if (.not.intersectRayTriangle(ray, tri2, intersectionPoint, distance)) then
                !> Retry with relaxed barycentric bounds for hits on the split diagonal.
                if (.not.intersectRayTriangle(ray, tri1, intersectionPoint, distance, relax=1.0e-9_R8)) then
                    if (.not.intersectRayTriangle(ray, tri2, intersectionPoint, distance, relax=1.0e-9_R8)) then
                        intersectRayQuadrilateral = .false.  ! No intersection
                    endif
                endif
            endif
        endif

    end function intersectRayQuadrilateral


    !> Ray/segment intersection in the xy plane; returns the distance along the ray on a hit.
    logical function intersectRaySegment2D(origin, dir, A, B, distance)
        implicit none
        real(R8), intent(in)  :: origin(3), dir(3), A(3), B(3)
        real(R8), intent(out) :: distance
        real(R8) :: dx, dy, ex, ey, fx, fy, det, t, s
        real(R8), parameter :: tol = 1e-20_R8

        dx = dir(1);    dy = dir(2)
        ex = B(1)-A(1); ey = B(2)-A(2)
        fx = A(1)-origin(1); fy = A(2)-origin(2)
        det = dx*ey - dy*ex
        intersectRaySegment2D = .false.
        if (abs(det) < tol) return
        t = (fx*ey - fy*ex) / det
        s = (fx*dy - fy*dx) / det
        if (t > 0._R8 .and. s >= 0._R8 .and. s <= 1._R8) then
          distance = t
          intersectRaySegment2D = .true.
        endif
    end function intersectRaySegment2D


    !> Ray/triangle intersection (Möller–Trumbore); `relax` widens the barycentric bounds.
    logical function intersectRayTriangle(ray, triangle, intersectionPoint, distance, relax)
        implicit none
        type(Ray_t),      intent(in)  :: ray
        type(Triangle_t), intent(in)  :: triangle
        real(R8),         intent(out) :: intersectionPoint(3)
        real(R8),         intent(out) :: distance
        real(R8), optional, intent(in) :: relax   !> widens the barycentric bounds (on-edge hits)
        real(R8), parameter :: toll = 1.0e-20
        real(R8) :: u, v, a, verso, e
        real(R8) :: edge1(3), edge2(3), edge3(3), h(3), s(3), q(3)

        e = 0._R8; if (present(relax)) e = relax

        distance = -1._R8
        edge1 = triangle%vertices(:,2) - triangle%vertices(:,1)
        edge2 = triangle%vertices(:,3) - triangle%vertices(:,1)
        edge3 = triangle%vertices(:,3) - triangle%vertices(:,2)
        if ((norm2(edge1)<toll).or.(norm2(edge2)<toll).or.(norm2(edge3)<toll)) then
            intersectRayTriangle = .false.
            return
        endif

        h = cross(ray%direction, edge2)
        a = dot_product(edge1, h)
        !> multiplied out: a ray along edge2 (h = 0) is parallel too
        if (abs(a) <= toll*norm2(edge1)*norm2(h)) then
            intersectRayTriangle = .false.  ! Ray is parallel to the triangle
            return
        end if

        s = ray%origin - triangle%vertices(:,1)
        u = dot_product(s, h) / a
        if (u <= -e .or. u >= 1.0+e) then
            intersectRayTriangle = .false.  ! Intersection point is outside the triangle
            return
        end if

        q = cross(s, edge1)
        v = dot_product(ray%direction, q) / a
        if (v <= -e .or. u + v >= 1.0+e) then
            intersectRayTriangle = .false.  ! Intersection point is outside the triangle
            return
        end if

        distance = dot_product(edge2, q) / a
        intersectionPoint = ray%origin + distance * ray%direction
        intersectRayTriangle = .true.  ! Intersection occurred
        verso = dot_product(ray%direction, intersectionPoint - ray%origin)
        if (verso == 0._R8 .or. distance < 0._R8) then
          intersectRayTriangle = .false.
          return
        elseif (verso/(norm2(ray%direction)*norm2(intersectionPoint-ray%origin)) &
            < (1.0_R8-1e-10_R8)) then
          intersectRayTriangle = .false.
        endif

    end function intersectRayTriangle

    !> Ray/cell intersection: exit (or entry) face and point of a ray through a hexahedron,
    !  or through a 2D quadrilateral when `planar` is set.
    subroutine intersectPolyhedron(ray,vertices,intersectionPoint,face,intersecting,planar)
        implicit none
        type(Ray_t),  intent(in)    :: ray
        real(R8),     intent(in)    :: vertices(3,8)
        real(R8),     intent(out)   :: intersectionPoint(3)
        integer,      intent(inout) :: face
        logical,      intent(out)   :: intersecting
        logical, optional, intent(in) :: planar   !> 2D: vertices(:,1:4) quad, exit-edge search
        type(Quadrilateral) :: quad
        type(Triangle_t)    :: triangle
        integer             :: f, ff, t, n, vertstart, attempt
        logical             :: keepTry, check, is2D
        real(R8)            :: dist, insertionDist, dseg, dbest
        real(R8)            :: insertion(3), vert(3,4)

        f = 0; attempt = 0   !> no declaration initializer: it would imply SAVE
        intersecting = .false.

        !> 2D cell: nearest exit edge.
        is2D = .false.; if (present(planar)) is2D = planar
        if (is2D) then
            dbest = huge(1._R8)
            do f = 1, 4
                if (intersectRaySegment2D(ray%origin, ray%direction, &
                                          vertices(:,f), vertices(:,mod(f,4)+1), dseg)) then
                    if (dseg < dbest) then
                        dbest = dseg
                        intersectionPoint = ray%origin + dseg*ray%direction
                        face = faceMap2D(f)
                        intersecting = .true.
                    endif
                endif
            enddo
            return
        endif

        if (isPointInsideHexahedron12(ray%origin,vertices)) then
            do while (.not.intersecting .and. attempt<6)
                attempt = attempt+1
                f = merge(1+mod(face+attempt,6),attempt,face>0)
                vert(:,1) = vertices(:,guide(f,1))
                vert(:,2) = vertices(:,guide(f,2))
                vert(:,3) = vertices(:,guide(f,3))
                vert(:,4) = vertices(:,guide(f,4))
                vertstart = chooseVector(vert)
                quad%vertices(:,1) = vertices(:,guide(f,vertstart))
                quad%vertices(:,2) = vertices(:,guide(f,1+mod(vertstart,4)))
                quad%vertices(:,3) = vertices(:,guide(f,1+mod(vertstart+1,4)))
                quad%vertices(:,4) = vertices(:,guide(f,1+mod(vertstart+2,4)))
                if (intersectRayQuadrilateral(ray, quad, intersectionPoint, insertionDist)) then
                    face = f
                    intersecting = .true.
                endif
                if (f==face) f = 0
            enddo
        else
            do while (attempt<2)
                dist = -1.e3_R8
                keepTry = .true.
                do while (f<6 .and. keepTry)
                    f = f+1
                    vert(:,1) = vertices(:,guide(f,1))
                    vert(:,2) = vertices(:,guide(f,2))
                    vert(:,3) = vertices(:,guide(f,3))
                    vert(:,4) = vertices(:,guide(f,4))
                    vertstart = chooseVector(vert)
                    quad%vertices(:,1) = vertices(:,guide(f,vertstart))
                    quad%vertices(:,2) = vertices(:,guide(f,1+mod(vertstart,4)))
                    quad%vertices(:,3) = vertices(:,guide(f,1+mod(vertstart+1,4)))
                    quad%vertices(:,4) = vertices(:,guide(f,1+mod(vertstart+2,4)))
                    if (attempt==0) then
                        check = intersectRayQuadrilateral(ray, quad, insertion, insertionDist)
                    else
                        check = .false.
                        do t = 1, 3, 2
                            n = merge(t, t+1, isConcave(quad%vertices))
                            triangle%vertices(:,1) = quad%vertices(:,n)
                            triangle%vertices(:,2) = quad%vertices(:,1+mod(n  ,4))
                            triangle%vertices(:,3) = quad%vertices(:,1+mod(n+1,4))
                            if (intersectRayTriangle(ray, triangle, insertion, insertionDist)) then
                                check = .true.
                                exit
                            endif
                        enddo
                    endif
                    if (check) then
                        if (dist>=0.0) keepTry = .false.
                        if ((insertionDist<dist).or.(dist<0.0)) then
                            intersectionPoint = insertion
                            intersecting      = .true.
                            dist              = insertionDist
                            face              = f
                        endif
                    endif
                enddo
                attempt = attempt + 1
            enddo
        endif

    end subroutine intersectPolyhedron

end module IGLOO_RayFaceIntersection3D
