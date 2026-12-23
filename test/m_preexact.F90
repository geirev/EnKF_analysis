module m_preexact
   implicit none
contains
subroutine preexact(E,S,D,nrobs,nrens,nre,nrank)
! Whiten S and D using the numerically significant singular values of
! E/sqrt(nre-1). If R is rank deficient, this is a projected whitening.
! The first nrank rows of S and D contain the whitened system.
   use mod_anafunc, only: svdS
   integer, intent(in) :: nrobs,nrens,nre
   integer, intent(out), optional :: nrank
   real, intent(in) :: E(nrobs,nre)
   real, intent(inout) :: S(nrobs,nrens),D(nrobs,nrens)
   real, allocatable :: U(:,:),sigma(:),S0(:,:),D0(:,:)
   integer r,m,k

   if (nre < 2) error stop 'preexact: need at least two perturbations'
   r=min(nrobs,nre)
   allocate(U(nrobs,r),sigma(r),S0(r,nrens),D0(r,nrens))
   call svdS(E/sqrt(real(nre-1)),nrobs,nre,r,U,sigma,1.0)
   k=count(sigma > 0.0)
   if (present(nrank)) nrank=k
   if (k == 0) then
      S=0.0
      D=0.0
      return
   endif
   call dgemm('T','N',r,nrens,nrobs,1.0,U,nrobs,S,nrobs,0.0,S0,r)
   call dgemm('T','N',r,nrens,nrobs,1.0,U,nrobs,D,nrobs,0.0,D0,r)
   S=0.0
   D=0.0
   do m=1,k
      S(m,:)=sigma(m)*S0(m,:)
      D(m,:)=sigma(m)*D0(m,:)
   enddo
end subroutine
end module m_preexact
