module m_costfunction
   implicit none
   private
   public :: costfunction
contains
! The whitened residual H=D-Y uses the same observation-error metric
! throughout an IES sequence. Return twice the summed quadratic objective.
real function costfunction(W,H,nrens,nrobs)
   integer, intent(in) :: nrens,nrobs
   real, intent(in) :: W(nrens,nrens),H(nrobs,nrens)
   costfunction=sum(W**2)+sum(H**2)
end function
end module
