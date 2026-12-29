module m_scaling
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use m_analysis_status
   use m_observation_stats, only: sample_covariance
   implicit none
   private
   public :: covariance_factor, whiten, normalize_rows, observation_factor, observation_covariance
contains
subroutine covariance_factor(R,info)
   real, contiguous, intent(inout) :: R(:,:)
   integer, optional, intent(out) :: info
   integer n,lapack_info
   real scale
   n=size(R,1)
   if (size(R,2)/=n) then
      call analysis_status(analysis_invalid,'covariance_factor: invalid dimensions',info)
      return
   endif
   if (n==0) then
      call analysis_status(analysis_ok,'',info)
      return
   endif
   if (.not.all(ieee_is_finite(R))) then
      call analysis_status(analysis_covariance,'covariance_factor: nonfinite covariance',info)
      return
   endif
   scale=maxval(abs(R))
   if (maxval(abs(R-transpose(R)))>100*epsilon(1.0)*scale) then
      call analysis_status(analysis_covariance,'covariance_factor: covariance must be symmetric',info)
      return
   endif
   call dpotrf('L',n,R,n,lapack_info)
   if (lapack_info/=0) then
      call analysis_status(analysis_covariance,'covariance_factor: covariance is not positive definite',info)
      return
   endif
   call analysis_status(analysis_ok,'',info)
end subroutine

! Apply L^{-1} (R=L L^T), or divide rows by observation standard deviations.
! L, if supplied, must already contain a Cholesky factor.
subroutine whiten(X,sigma,L)
   real, contiguous, intent(inout) :: X(:,:)
   real, optional, intent(in) :: sigma(:)
   real, optional, contiguous, intent(in) :: L(:,:)
   integer i,m,n
   m=size(X,1)
   n=size(X,2)
   if (m==0 .or. n==0) return
   if (present(L)) then
      if (any(shape(L)/=[m,m])) error stop 'whiten: invalid factor dimensions'
      call dtrsm('L','L','N','N',m,n,1.0,L,m,X,m)
   elseif (present(sigma)) then
      if (size(sigma)/=m) error stop 'whiten: invalid standard deviation dimensions'
      if (.not.all(ieee_is_finite(sigma))) error stop 'whiten: nonfinite standard deviations'
      if (any(sigma<=0.0)) error stop 'whiten: nonpositive standard deviation'
      do i=1,m
         X(i,:)=X(i,:)/sigma(i)
      enddo
   else
      error stop 'whiten: supply a covariance factor or standard deviations'
   endif
end subroutine

! Optional known covariance or diagonal standard deviations override the
! sample covariance. Allocate only when the selected method needs dense R.
subroutine observation_covariance(E,R,info,R_known,sigma)
   real, contiguous, intent(in) :: E(:,:)
   real, allocatable, intent(out) :: R(:,:)
   integer, intent(out) :: info
   real, optional, intent(in) :: R_known(:,:),sigma(:)
   integer m,i
   m=size(E,1)
   info=analysis_invalid
   if (present(R_known) .and. present(sigma)) return
   if (present(R_known)) then
      if (any(shape(R_known)/=[m,m])) return
      if (.not.all(ieee_is_finite(R_known))) return
      allocate(R(m,m))
      R=R_known
      if (m>0) then
         if (maxval(abs(R-transpose(R)))>100*epsilon(1.0)*maxval(abs(R))) then
            info=analysis_covariance
            return
         endif
      endif
   elseif (present(sigma)) then
      if (size(sigma)/=m) return
      if (.not.all(ieee_is_finite(sigma))) return
      if (any(sigma<=0.0)) return
      allocate(R(m,m))
      R=0.0
      do i=1,m
         R(i,i)=sigma(i)**2
      enddo
   else
      allocate(R(m,m))
      call sample_covariance(E,R)
   endif
   info=analysis_ok
end subroutine

! If no covariance was specified, exact whitening uses the full sample R.
! When m>=N its rank is at most N-1: report failure without allocating it.
! A known diagonal covariance takes the vector path (no dense allocation).
subroutine observation_factor(E,L,info,R_known,sigma)
   real, contiguous, intent(in) :: E(:,:)
   real, allocatable, intent(out) :: L(:,:)
   integer, intent(out) :: info
   real, optional, intent(in) :: R_known(:,:),sigma(:)
   integer m
   m=size(E,1)
   info=analysis_invalid
   if (present(R_known) .and. present(sigma)) return
   if (present(sigma)) then
      if (size(sigma)/=m) return
      if (.not.all(ieee_is_finite(sigma))) return
      if (any(sigma<=0.0)) return
      info=analysis_ok
      return
   endif
   if (.not.present(R_known) .and. m>=size(E,2)) then
      info=analysis_covariance
      return
   endif
   call observation_covariance(E,L,info,R_known)
   if (info/=analysis_ok) return
   call covariance_factor(L,info)
end subroutine

subroutine normalize_rows(R,S,E,D,innov)
   real, intent(inout) :: R(:,:),S(:,:),E(:,:),D(:,:),innov(:)
   real :: sigma(size(R,1))
   integer i
   do i=1,size(R,1)
      if (R(i,i)<=0.0) error stop 'normalize_rows: nonpositive variance'
      sigma(i)=sqrt(R(i,i))
   enddo
   do i=1,size(R,1)
      R(i,:)=R(i,:)/sigma(i)
      R(:,i)=R(:,i)/sigma(i)
      S(i,:)=S(i,:)/sigma(i)
      E(i,:)=E(i,:)/sigma(i)
      D(i,:)=D(i,:)/sigma(i)
      innov(i)=innov(i)/sigma(i)
   enddo
end subroutine
end module
