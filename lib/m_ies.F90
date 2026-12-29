module m_ies
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use m_analysis_status
   use mod_anafunc, only: exact_diag_inversion,lowrankE,genX3
   use m_multa, only: multa
   implicit none
   private
   public :: ies, proj, ensemble_transform, apply_coefficients
contains
! Low-level update: D and Y use the same observation-error scaling.
! X = I + W/sqrt(N-1); W is persistent for IES, zero for an ES-MDA step.
! This signature also accepts the original EnKF_MS call (no optional INFO).
subroutine ies(Y,D,W,nrens,nrobs,steplength,mode_analysis,truncation,info)
   integer, intent(in) :: nrens,nrobs,mode_analysis
   real, intent(in) :: Y(nrobs,nrens),D(nrobs,nrens),steplength,truncation
   real, intent(inout) :: W(nrens,nrens)
   integer, optional, intent(out) :: info
   real, allocatable :: S(:,:),H(:,:),OmegaT(:,:),ST(:,:),X5(:,:),E(:,:),Z(:,:),X3(:,:),eig(:)
   integer, allocatable :: ipiv(:)
   integer i,nrmin,lapack_info
   logical initial
   if (.not.ieee_is_finite(steplength) .or. .not.ieee_is_finite(truncation)) then
      call analysis_status(analysis_invalid,'ies: nonfinite options',info)
      return
   endif
   if (storage_size(1.0)/=64 .or. nrens<2 .or. nrobs<0 .or. &
       (mode_analysis/=10 .and. mode_analysis/=13) .or. &
       .not.(steplength>0.0 .and. steplength<=1.0) .or. .not.(truncation>0.0 .and. truncation<=1.0)) then
      call analysis_status(analysis_invalid,'ies: invalid dimensions, precision or options',info)
      return
   endif
   if (.not.all(ieee_is_finite(Y)) .or. .not.all(ieee_is_finite(D)) .or. .not.all(ieee_is_finite(W))) then
      call analysis_status(analysis_invalid,'ies: nonfinite inputs',info)
      return
   endif
   if (nrobs==0) then
      call analysis_status(analysis_ok,'',info)
      return
   endif
   allocate(S(nrobs,nrens),H(nrobs,nrens),X5(nrens,nrens))
   S=proj(Y,nrobs,nrens)
   H=D-Y
   initial=all(W==0.0)
   if (.not.initial) then
      allocate(OmegaT(nrens,nrens),ST(nrens,nrobs),ipiv(nrens))
      OmegaT=transpose(proj(W,nrens,nrens))
      do i=1,nrens
         OmegaT(i,i)=OmegaT(i,i)+1.0
      enddo
      ST=transpose(S)
      call dgesv(nrens,nrobs,OmegaT,nrens,ipiv,ST,nrens,lapack_info)
      if (lapack_info/=0) then
         call analysis_status(analysis_failure,'ies: DGESV failed',info)
         return
      endif
      S=transpose(ST)
      deallocate(OmegaT,ST,ipiv)
      ! H = D-Y+S*W.
      call dgemm('N','N',nrobs,nrens,nrens,1.0,S,nrobs,W,nrens,1.0,H,nrobs)
   endif

   select case(mode_analysis)
   case(10)
      ! Exact inversion requires whitened observations and unnormalized S.
      S=sqrt(real(nrens-1))*S
      call exact_diag_inversion(S,H,X5,nrens,nrobs)
      do i=1,nrens
         X5(i,i)=X5(i,i)-1.0
      enddo
      X5=sqrt(real(nrens-1))*X5
   case(13)
      nrmin=min(nrobs,nrens)
      allocate(E(nrobs,nrens),eig(nrmin),Z(nrobs,nrmin),X3(nrobs,nrens))
      E=proj(D,nrobs,nrens)
      call lowrankE(S,E,nrobs,nrens,nrmin,Z,eig,truncation,1)
      call genX3(nrens,nrobs,nrmin,eig,Z,H,X3)
      call dgemm('T','N',nrens,nrens,nrobs,1.0,S,nrobs,X3,nrobs,0.0,X5,nrens)
   end select
   W=W-steplength*(W-X5)
   call analysis_status(analysis_ok,'',info)
end subroutine

! Normalized anomalies, i.e. X*Pi/sqrt(N-1).
function proj(X,n,nrens) result(P)
   integer, intent(in) :: n,nrens
   real, intent(in) :: X(n,nrens)
   real :: P(n,nrens),mean(n)
   integer j
   if (nrens<2) error stop 'proj: need at least two ensemble members'
   mean=sum(X,dim=2)/real(nrens)
   do j=1,nrens
      P(:,j)=(X(:,j)-mean)/sqrt(real(nrens-1))
   enddo
end function

subroutine ensemble_transform(W,X,nrens)
   integer, intent(in) :: nrens
   real, intent(in) :: W(nrens,nrens)
   real, intent(out) :: X(nrens,nrens)
   integer i
   if (nrens<2) error stop 'ensemble_transform: need at least two ensemble members'
   X=W/sqrt(real(nrens-1))
   do i=1,nrens
      X(i,i)=X(i,i)+1.0
   enddo
end subroutine

! In-place, blocked transformation (also supports sequence association).
! In IES, A must contain the original prior on entry, not the current trial.
subroutine apply_coefficients(A,W,ndim,nrens)
   integer, intent(in) :: ndim,nrens
   real, intent(inout) :: A(ndim,nrens)
   real, intent(in) :: W(nrens,nrens)
   real, allocatable :: X(:,:)
   if (ndim==0 .or. all(W==0.0)) return
   allocate(X(nrens,nrens))
   call ensemble_transform(W,X,nrens)
   call multa(A,X,ndim,nrens,min(ndim,2000))
end subroutine
end module
