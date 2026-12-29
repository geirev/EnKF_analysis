module m_analysis_status
   implicit none
   private
   integer, parameter, public :: analysis_ok=0, analysis_invalid=1, analysis_covariance=2, analysis_failure=3
   public :: analysis_status
contains
subroutine analysis_status(code,message,info)
   integer, intent(in) :: code
   character(len=*), intent(in) :: message
   integer, optional, intent(out) :: info
   if (present(info)) then
      info=code
   elseif (code/=analysis_ok) then
      print '(a)',trim(message)
      error stop 1
   endif
end subroutine
end module
