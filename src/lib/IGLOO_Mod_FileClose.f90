!> The close of an output file that tells a cut file from a whole one. A run-time library may lose the failure of
!  the last write of its buffer: gfortran returns iostat 0 on a small or formatted write, on FLUSH and on CLOSE when
!  the disk is full or the file reaches the size limit, and the file is cut with no error. The size the unit holds
!  just before the close (the bytes written, its buffer included) is compared with the file's size on the disk just
!  after it. The files checked here are written by stream access, unformatted, and opened anew (status 'replace') or
!  appended to: gfortran's loss of a formatted record longer than half its buffer, after which the unit takes nothing
!  more, and a file opened without truncation over a longer one do not occur.
module IGLOO_Mod_FileClose
  use, intrinsic :: iso_fortran_env, only: I8 => int64
  implicit none
  private
  public :: close_output, CLOSE_CUT

  !> The status of a file whose size after the close is not the size its unit held: a write the run-time library lost
  integer, parameter :: CLOSE_CUT = 9001

contains

  !> Close unit u, connected to the file path for writing: 0 when the close succeeds and the file on the disk holds
  !  every byte the unit held, the close's iostat when it fails, else CLOSE_CUT. The sizes are 64-bit (a file over
  !  2 GiB); a unit whose size is not known is closed unchecked.
  integer function close_output(u, path) result(stat)
    integer,          intent(in) :: u
    character(len=*), intent(in) :: path
    integer(I8) :: before, after
    integer :: ios
    before = -1_I8
    after = -1_I8
    inquire(unit=u, size=before, iostat=ios)
    if (ios /= 0) before = -1_I8
    close(u, iostat=stat)
    if (stat /= 0 .or. before < 0_I8) return
    inquire(file=path, size=after)
#ifdef __GFORTRAN__
    !> gfortran counts its buffer in the unit's size: a file of another size lost data
    if (after /= before) stat = CLOSE_CUT
#else
    !> another run-time library may leave its buffer out of the unit's size, and gives the errors of its writes
    if (after < before) stat = CLOSE_CUT
#endif
  end function close_output

end module IGLOO_Mod_FileClose
