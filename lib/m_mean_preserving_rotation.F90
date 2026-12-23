module m_mean_preserving_rotation
   implicit none
contains
subroutine mean_preserving_rotation(Up,nrens)
! A deterministic orthonormal Helmert basis B fixes its first column
! at 1/sqrt(N). Rotate the N-1 dimensional centered subspace uniformly:
! Up = B diag(1,U) B^T, with Up*1=1 and Up*Up^T=I.
   use m_randrot
   integer, intent(in) :: nrens
   real, intent(out) :: Up(nrens,nrens)
   real, allocatable :: B(:,:),U(:,:),Q(:,:)
   real scale
   integer k

   if (nrens < 1) error stop 'mean_preserving_rotation: invalid ensemble size'
   if (nrens == 1) then
      Up(1,1)=1.0
      return
   endif
   allocate(B(nrens,nrens),U(nrens-1,nrens-1),Q(nrens,nrens))
   B=0.0
   B(:,1)=1.0/sqrt(real(nrens))
   do k=2,nrens
      scale=1.0/sqrt(real(k)*real(k-1))
      B(1:k-1,k)=scale
      B(k,k)=-real(k-1)*scale
   enddo
   call randrot(U,nrens-1)
   Q(:,1)=B(:,1)
   call dgemm('N','N',nrens,nrens-1,nrens-1,1.0,B(:,2:nrens),nrens,U,nrens-1,0.0,Q(:,2:nrens),nrens)
   call dgemm('N','T',nrens,nrens,nrens,1.0,Q,nrens,B,nrens,0.0,Up,nrens)
end subroutine mean_preserving_rotation
end module m_mean_preserving_rotation
