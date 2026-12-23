module m_wtime
   real start,finish,cpu0,cpu1
contains

subroutine cputimeA(desc)
   character(len=*) desc
   print '(a)',trim(desc)
   cpu0=wtime()
   call cpu_time(start)
end

subroutine cputimeB(desc)
   character(len=*) desc
   cpu1=wtime()
   call cpu_time(finish)
   print '(a,2(a,f6.2))',trim(desc),': cpu time=',finish-start,', wall-clock time=',cpu1-cpu0
end

function wtime ( )

!*****************************************************************************80
!
!! WTIME returns a reading of the wall clock time.
!
!  Discussion:
!
!    To get the elapsed wall clock time, call WTIME before and after a given
!    operation, and subtract the first reading from the second.
!
!    This function is meant to suggest the similar routines:
!
!      "omp_get_wtime ( )" in OpenMP,
!      "MPI_Wtime ( )" in MPI,
!      and "tic" and "toc" in MATLAB.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    27 April 2009
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Output, real ( kind = rk ) WTIME, the wall clock reading, in seconds.
!
  implicit none

  integer, parameter :: rk = kind ( 1.0 )

  integer(kind=8) clock_max
  integer(kind=8) clock_rate
  integer(kind=8) clock_reading
  real ( kind = rk ) wtime

  call system_clock ( clock_reading, clock_rate, clock_max )

  wtime = real ( clock_reading, kind = rk ) &
        / real ( clock_rate, kind = rk )

  return
end function
end module
