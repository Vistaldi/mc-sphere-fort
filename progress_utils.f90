module ProgressUtils
  use iso_fortran_env, only: output_unit
  implicit none
  private
  public :: show_progress
contains

  subroutine show_progress(current, total)
    implicit none
    integer, intent(in) :: current, total
    integer :: percent, bars
    character(len=50) :: bar

    if (total <= 0) return
    percent = int(100.0d0 * dble(current) / dble(total))
    if (percent < 0) percent = 0
    if (percent > 100) percent = 100

    bars = percent / 2
    if (bars < 0) bars = 0
    if (bars > len(bar)) bars = len(bar)

    bar = repeat('#', bars) // repeat('.', len(bar) - bars)

    write(output_unit,'(A,I3,A,1X,A)', advance='no') achar(13), percent, '%', '['//trim(bar)//']'
    call flush(output_unit)   ! force console update
    if (current == total) then
      write(output_unit,*)    ! newline at the end
      call flush(output_unit)
    end if
  end subroutine show_progress

end module ProgressUtils
