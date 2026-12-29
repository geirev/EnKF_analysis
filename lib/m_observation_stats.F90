module m_observation_stats
   ! D is the ensemble of perturbed observations, Y is predicted observations.
   use m_ensmean, only: ensmean
   implicit none
   private
   public :: observation_statistics, sample_covariance
contains
subroutine observation_statistics(D,Y,dmean,E,S,innov,R)
   real, intent(in) :: D(:,:),Y(:,:)
   real, intent(out) :: dmean(size(D,1)),E(size(D,1),size(D,2))
   real, intent(out) :: S(size(D,1),size(D,2)),innov(size(D,1))
   real, optional, contiguous, intent(out) :: R(:,:)
   real :: ymean(size(D,1))
   integer m,n,j
   m=size(D,1)
   n=size(D,2)
   if (n<2 .or. any(shape(Y)/=shape(D))) error stop 'observation_statistics: invalid dimensions'
   call ensmean(D,dmean,m,n)
   call ensmean(Y,ymean,m,n)
   innov=dmean-ymean
   do j=1,n
      E(:,j)=D(:,j)-dmean
      S(:,j)=Y(:,j)-ymean
   enddo
   if (present(R)) call sample_covariance(E,R)
end subroutine

! E must have zero row means. Do not allocate a dense covariance in sampled
! subspace modes: lowrankE uses the error ensemble directly.
subroutine sample_covariance(E,R)
   real, contiguous, intent(in) :: E(:,:)
   real, contiguous, intent(out) :: R(:,:)
   integer m,n
   m=size(E,1)
   n=size(E,2)
   if (n<2 .or. size(R,1)/=m .or. size(R,2)/=m) error stop 'sample_covariance: invalid dimensions'
   if (m==0) return
   call dgemm('N','T',m,m,n,1.0/real(n-1),E,m,E,m,0.0,R,m)
end subroutine
end module
