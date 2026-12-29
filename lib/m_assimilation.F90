module m_assimilation
   ! Model-independent high-level interface. The legacy m_analysis::analysis
   ! interface (S, E, R, perturbed innovations) remains exactly as before.
   ! Here D=perturbed observations, Y=predicted observations, A=model ensemble.
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use m_analysis, only: analysis
   use m_analysis_status
   use m_observation_stats, only: observation_statistics
   use m_scaling, only: observation_factor,observation_covariance,whiten
   use m_ies, only: ies,apply_coefficients
   use m_costfunction, only: costfunction
   use m_ies_steplength, only: accept_trial
   implicit none
   private
   public :: assimilation, ies_step, esmda_step, ies_solve, esmda_solve, ies_cost, predict_ensemble
   public :: analysis_ok, analysis_invalid, analysis_covariance, analysis_failure
   abstract interface
      subroutine predict_ensemble(A,Y,ndim,nrens,nrobs)
         integer, intent(in) :: ndim,nrens,nrobs
         real, intent(in) :: A(ndim,nrens)
         real, intent(out) :: Y(nrobs,nrens)
      end subroutine
   end interface
contains
! Ordinary one-step EnKF/ES, stochastic or square root, with A,D,Y.
! Optional R_known replaces the sample covariance in R-based modes.
! Optional sigma specifies a diagonal known covariance instead. In modes
! 13/23 these options only precondition the sample-error inversion.
subroutine assimilation(A,D,Y,ndim,nrens,nrobs,mode,truncation,R_known,sigma, &
                        verbose,lrandrot,lupdate_randrot,lsymsqrt,inflate,infmult,info)
   integer, intent(in) :: ndim,nrens,nrobs,mode
   real, intent(inout) :: A(ndim,nrens)
   real, intent(in) :: D(nrobs,nrens),Y(nrobs,nrens),truncation
   real, optional, intent(in) :: R_known(:,:),sigma(:),infmult
   integer, optional, intent(in) :: inflate
   logical, optional, intent(in) :: verbose,lrandrot,lupdate_randrot,lsymsqrt
   integer, optional, intent(out) :: info
   real, allocatable :: E(:,:),S(:,:),H(:,:),R(:,:),L(:,:),dmean(:),innov(:,:)
   integer ierr,iinflate
   real finf
   logical lv,lr,lu,ls
   if (.not.valid_inputs(ndim,nrens,nrobs,D,Y,truncation)) then
      call analysis_status(analysis_invalid,'assimilation: invalid inputs',info)
      return
   endif
   select case(mode)
   case(10,11,12,13,21,22,23)
   case default
      call analysis_status(analysis_invalid,'assimilation: invalid mode',info)
      return
   end select
   lv=.false.; lr=.false.; lu=.true.; ls=.true.; iinflate=0; finf=1.0
   if (present(verbose)) lv=verbose
   if (present(lrandrot)) lr=lrandrot
   if (present(lupdate_randrot)) lu=lupdate_randrot
   if (present(lsymsqrt)) ls=lsymsqrt
   if (present(inflate)) iinflate=inflate
   if (present(infmult)) finf=infmult
   if (.not.ieee_is_finite(finf)) then
      call analysis_status(analysis_invalid,'assimilation: nonfinite inflation multiplier',info)
      return
   endif
   if (iinflate<0 .or. iinflate>3 .or. finf<0.0 .or. &
       (present(R_known) .and. present(sigma))) then
      call analysis_status(analysis_invalid,'assimilation: invalid options',info)
      return
   endif
   if (nrobs==0 .or. ndim==0) then
      call analysis_status(analysis_ok,'',info)
      return
   endif
   allocate(E(nrobs,nrens),S(nrobs,nrens),H(nrobs,nrens),dmean(nrobs),innov(nrobs,1))
   call observation_statistics(D,Y,dmean,E,S,innov(:,1))
   H=D-Y
   ierr=analysis_ok
   select case(mode)
   case(11,12,21,22)
      call observation_covariance(E,R,ierr,R_known,sigma)
   case(10,13,23)
      ! R is never read by the legacy core for these modes.
      allocate(R(nrobs,1))
      R=0.0
      if (mode==10 .or. present(R_known) .or. present(sigma)) then
         call observation_factor(E,L,ierr,R_known,sigma)
         if (ierr==analysis_ok) then
            call whiten(S,sigma,L)
            call whiten(H,sigma,L)
            call whiten(E,sigma,L)
            call whiten(innov,sigma,L)
         endif
      endif
   end select
   if (ierr/=analysis_ok) then
      call analysis_status(ierr,'assimilation: invalid covariance or sample R is not positive definite',info)
      return
   endif
   call analysis(A,R,E,S,H,innov(:,1),ndim,nrens,nrobs,lv,truncation,mode,lr,lu,ls,iinflate,finf,1)
   call analysis_status(analysis_ok,'',info)
end subroutine

! Single IES trial with the caller-owned coefficient matrix. Y is predicted
! from the current/accepted ensemble. On entry, A contains the original prior
! A0, or provide the original prior separately as A0. On success, A contains
! A0*X(W_new). Caller decides whether to accept the trial (and its W).
subroutine ies_step(A,D,Y,W,ndim,nrens,nrobs,steplength,mode,truncation,R_known,sigma,A0,info)
   integer, intent(in) :: ndim,nrens,nrobs,mode
   real, intent(inout) :: A(ndim,nrens),W(nrens,nrens)
   real, intent(in) :: D(nrobs,nrens),Y(nrobs,nrens),steplength,truncation
   real, optional, intent(in) :: R_known(:,:),sigma(:),A0(ndim,nrens)
   integer, optional, intent(out) :: info
   real, allocatable :: Dw(:,:),Yw(:,:)
   integer ierr
   if (.not.valid_ies(ndim,nrens,nrobs,D,Y,mode,truncation,steplength)) then
      call analysis_status(analysis_invalid,'ies_step: invalid inputs',info)
      return
   endif
   call scaled_observations(D,Y,mode,1.0,Dw,Yw,ierr,R_known,sigma)
   if (ierr==analysis_ok) call ies(Yw,Dw,W,nrens,nrobs,steplength,mode,truncation,ierr)
   if (ierr/=analysis_ok) then
      call analysis_status(ierr,'ies_step: covariance or numerical failure',info)
      return
   endif
   if (present(A0)) A=A0
   call apply_coefficients(A,W,ndim,nrens)
   call analysis_status(analysis_ok,'',info)
end subroutine

! ES-MDA: D contains fresh, UNINFLATED perturbations around mean(D).
! D_alpha=mean(D)+sqrt(alpha)*(D-mean(D)). W starts at zero at every step.
! A and Y refer to the current prior, not the prior before all MDA steps.
subroutine esmda_step(A,D,Y,ndim,nrens,nrobs,alpha,mode,truncation,R_known,sigma,info)
   integer, intent(in) :: ndim,nrens,nrobs,mode
   real, intent(inout) :: A(ndim,nrens)
   real, intent(in) :: D(nrobs,nrens),Y(nrobs,nrens),alpha,truncation
   real, optional, intent(in) :: R_known(:,:),sigma(:)
   integer, optional, intent(out) :: info
   real, allocatable :: W(:,:),Dw(:,:),Yw(:,:)
   integer ierr
   if (.not.valid_ies(ndim,nrens,nrobs,D,Y,mode,truncation,1.0) .or. &
       .not.ieee_is_finite(alpha)) then
      call analysis_status(analysis_invalid,'esmda_step: invalid inputs',info)
      return
   endif
   if (alpha<=0.0) then
      call analysis_status(analysis_invalid,'esmda_step: alpha must be positive',info)
      return
   endif
   if (nrobs==0 .or. ndim==0) then
      call analysis_status(analysis_ok,'',info)
      return
   endif
   call scaled_observations(D,Y,mode,alpha,Dw,Yw,ierr,R_known,sigma)
   if (ierr==analysis_ok) then
      allocate(W(nrens,nrens))
      W=0.0
      call ies(Yw,Dw,W,nrens,nrobs,1.0,mode,truncation,ierr)
   endif
   if (ierr/=analysis_ok) then
      call analysis_status(ierr,'esmda_step: covariance or numerical failure',info)
      return
   endif
   call apply_coefficients(A,W,ndim,nrens)
   call analysis_status(analysis_ok,'',info)
end subroutine

! Cost for client-managed IES trials. R_known/sigma or sample R must
! define the same SPD observation-error metric on every call.
subroutine ies_cost(D,Y,W,nrens,nrobs,cost,R_known,sigma,info)
   integer, intent(in) :: nrens,nrobs
   real, intent(in) :: D(nrobs,nrens),Y(nrobs,nrens),W(nrens,nrens)
   real, intent(out) :: cost
   real, optional, intent(in) :: R_known(:,:),sigma(:)
   integer, optional, intent(out) :: info
   real, allocatable :: E(:,:),H(:,:),L(:,:)
   integer ierr
   cost=huge(1.0)
   if (.not.valid_inputs(0,nrens,nrobs,D,Y,1.0) .or. .not.all(ieee_is_finite(W))) then
      call analysis_status(analysis_invalid,'ies_cost: invalid inputs',info)
      return
   endif
   if (nrobs==0) then
      cost=sum(W**2)
      call analysis_status(analysis_ok,'',info)
      return
   endif
   E=D-spread(sum(D,dim=2)/real(nrens),2,nrens)
   call observation_factor(E,L,ierr,R_known,sigma)
   if (ierr/=analysis_ok) then
      call analysis_status(ierr,'ies_cost: covariance must be positive definite',info)
      return
   endif
   H=D-Y
   call whiten(H,sigma,L)
   cost=costfunction(W,H,nrens,nrobs)
   call analysis_status(analysis_ok,'',info)
end subroutine

! Optional forward-model driver for IES. A,Y on entry describe the prior;
! on return they (and W) describe the last ACCEPTED trial. D and whitening
! are fixed throughout. The caller can instead manage trials via ies_step.
! Exact SPD whitening is required for a well-defined cost, even in mode 13.
subroutine ies_solve(A,D,Y,W,ndim,nrens,nrobs,predict,max_trials,steplength,mode,truncation, &
                     R_known,sigma,min_steplength,cost_history,ntrials,verbose,info)
   integer, intent(in) :: ndim,nrens,nrobs,max_trials,mode
   real, intent(inout) :: A(ndim,nrens),Y(nrobs,nrens)
   real, intent(in) :: D(nrobs,nrens),steplength,truncation
   real, intent(out) :: W(nrens,nrens)
   procedure(predict_ensemble) :: predict
   real, optional, intent(in) :: R_known(:,:),sigma(:),min_steplength
   real, optional, intent(out) :: cost_history(:)
   integer, optional, intent(out) :: ntrials,info
   logical, optional, intent(in) :: verbose
   real, allocatable :: A0(:,:),At(:,:),Yt(:,:),Dw(:,:),Yw(:,:),Ytw(:,:),Wt(:,:),E(:,:),L(:,:)
   real :: step,small,accepted_cost,trial_cost
   integer ierr,k
   logical lv,accepted

   W=0.0
   if (present(ntrials)) ntrials=0
   if (.not.valid_ies(ndim,nrens,nrobs,D,Y,mode,truncation,steplength) .or. max_trials<0) then
      call analysis_status(analysis_invalid,'ies_solve: invalid inputs',info)
      return
   endif
   if (present(cost_history)) then
      if (size(cost_history)<max_trials) then
         call analysis_status(analysis_invalid,'ies_solve: cost_history too short',info)
         return
      endif
   endif
   small=0.01
   if (present(min_steplength)) small=min_steplength
   if (.not.ieee_is_finite(small)) then
      call analysis_status(analysis_invalid,'ies_solve: nonfinite minimum step',info)
      return
   endif
   if (.not.(small>0.0 .and. small<=1.0)) then
      call analysis_status(analysis_invalid,'ies_solve: invalid minimum step',info)
      return
   endif
   lv=.false.
   if (present(verbose)) lv=verbose
   if (nrobs==0 .or. ndim==0) then
      if (present(cost_history)) cost_history=0.0
      call analysis_status(analysis_ok,'',info)
      return
   endif
   allocate(E(nrobs,nrens),Dw(nrobs,nrens),Yw(nrobs,nrens))
   E=D-spread(sum(D,dim=2)/real(nrens),2,nrens)
   call observation_factor(E,L,ierr,R_known,sigma)
   if (ierr/=analysis_ok) then
      call analysis_status(ierr,'ies_solve: cost requires positive definite covariance; provide R_known or sigma',info)
      return
   endif
   deallocate(E)
   Dw=D
   Yw=Y
   call whiten(Dw,sigma,L)
   call whiten(Yw,sigma,L)
   accepted_cost=costfunction(W,Dw-Yw,nrens,nrobs)
   if (.not.ieee_is_finite(accepted_cost)) then
      call analysis_status(analysis_failure,'ies_solve: nonfinite initial cost',info)
      return
   endif
   if (present(cost_history)) cost_history=accepted_cost
   allocate(A0(ndim,nrens),At(ndim,nrens),Yt(nrobs,nrens),Ytw(nrobs,nrens),Wt(nrens,nrens))
   A0=A
   step=steplength
   do k=1,max_trials
      if (present(ntrials)) ntrials=k
      Wt=W
      call ies(Yw,Dw,Wt,nrens,nrobs,step,mode,truncation,ierr)
      if (ierr/=analysis_ok) then
         call analysis_status(ierr,'ies_solve: numerical failure in trial',info)
         return
      endif
      At=A0
      call apply_coefficients(At,Wt,ndim,nrens)
      call predict(At,Yt,ndim,nrens,nrobs)
      accepted=.false.
      if (all(ieee_is_finite(Yt))) then
         Ytw=Yt
         call whiten(Ytw,sigma,L)
         trial_cost=costfunction(Wt,Dw-Ytw,nrens,nrobs)
         accepted=accept_trial(trial_cost,accepted_cost,step,lv)
      else
         step=0.5*step
         if (lv) print '(a,f10.4)','IES: nonfinite prediction; new steplength=',step
      endif
      if (accepted) then
         A=At
         Y=Yt
         Yw=Ytw
         W=Wt
         accepted_cost=trial_cost
      endif
      if (present(cost_history)) cost_history(k:)=accepted_cost
      if (step<small) exit
   enddo
   call analysis_status(analysis_ok,'',info)
end subroutine

! Optional ES-MDA driver. Supply an independently perturbed D(:,:,i) for
! every step; the library inflates each internally. Y is initially the
! prediction from A. The callback supplies new Y after every update.
subroutine esmda_solve(A,D,Y,ndim,nrens,nrobs,nsteps,predict,mode,truncation,alpha,R_known,sigma,info)
   integer, intent(in) :: ndim,nrens,nrobs,nsteps,mode
   real, intent(inout) :: A(ndim,nrens),Y(nrobs,nrens)
   real, intent(in) :: D(nrobs,nrens,nsteps),truncation
   procedure(predict_ensemble) :: predict
   real, optional, intent(in) :: alpha(:),R_known(:,:),sigma(:)
   integer, optional, intent(out) :: info
   real, allocatable :: aseq(:),At(:,:),Yt(:,:)
   integer k,ierr
   if (nsteps<1 .or. nrens<2 .or. ndim<0 .or. nrobs<0) then
      call analysis_status(analysis_invalid,'esmda_solve: invalid dimensions',info)
      return
   endif
   if (.not.all(ieee_is_finite(D))) then
      call analysis_status(analysis_invalid,'esmda_solve: nonfinite observation ensemble',info)
      return
   endif
   allocate(aseq(nsteps))
   aseq=real(nsteps)
   if (present(alpha)) then
      if (size(alpha)/=nsteps) then
         call analysis_status(analysis_invalid,'esmda_solve: wrong alpha size',info)
         return
      endif
      aseq=alpha
   endif
   if (.not.all(ieee_is_finite(aseq))) then
      call analysis_status(analysis_invalid,'esmda_solve: nonfinite alpha',info)
      return
   endif
   if (any(aseq<=0.0)) then
      call analysis_status(analysis_invalid,'esmda_solve: alpha must be positive',info)
      return
   endif
   if (abs(sum(1.0/aseq)-1.0)>1.e-10) then
      call analysis_status(analysis_invalid,'esmda_solve: sum(1/alpha) must equal one',info)
      return
   endif
   allocate(At(ndim,nrens),Yt(nrobs,nrens))
   do k=1,nsteps
      At=A
      call esmda_step(At,D(:,:,k),Y,ndim,nrens,nrobs,aseq(k),mode,truncation,R_known,sigma,ierr)
      if (ierr/=analysis_ok) then
         call analysis_status(ierr,'esmda_solve: step failed',info)
         return
      endif
      Yt=Y
      if (nrobs>0 .and. ndim>0) call predict(At,Yt,ndim,nrens,nrobs)
      if (.not.all(ieee_is_finite(Yt))) then
         call analysis_status(analysis_failure,'esmda_solve: nonfinite prediction',info)
         return
      endif
      A=At
      Y=Yt
   enddo
   call analysis_status(analysis_ok,'',info)
end subroutine

! Build D_alpha and Y in a common coordinate system. Normalizing both by
! sqrt(alpha) gives observation covariance alpha*R for mode 10. For mode 13
! the sample-error inversion uses E_alpha directly (with the same scaling).
subroutine scaled_observations(D,Y,mode,alpha,Dw,Yw,info,R_known,sigma)
   real, intent(in) :: D(:,:),Y(:,:),alpha
   integer, intent(in) :: mode
   real, allocatable, intent(out) :: Dw(:,:),Yw(:,:)
   integer, intent(out) :: info
   real, optional, intent(in) :: R_known(:,:),sigma(:)
   real, allocatable :: E(:,:),L(:,:),dmean(:)
   integer m,n,j
   m=size(D,1); n=size(D,2)
   allocate(Dw(m,n),Yw(m,n),E(m,n),dmean(m))
   info=analysis_ok
   if (present(R_known) .and. present(sigma)) then
      info=analysis_invalid
      return
   endif
   if (m==0) return
   dmean=sum(D,dim=2)/real(n)
   do j=1,n
      E(:,j)=D(:,j)-dmean
      Dw(:,j)=dmean+sqrt(alpha)*E(:,j)
   enddo
   Yw=Y
   if (mode==10 .or. present(R_known) .or. present(sigma)) then
      call observation_factor(E,L,info,R_known,sigma)
      if (info/=analysis_ok) return
      call whiten(Dw,sigma,L)
      call whiten(Yw,sigma,L)
   endif
   Dw=Dw/sqrt(alpha)
   Yw=Yw/sqrt(alpha)
end subroutine

logical function valid_inputs(ndim,nrens,nrobs,D,Y,truncation)
   integer, intent(in) :: ndim,nrens,nrobs
   real, intent(in) :: D(nrobs,nrens),Y(nrobs,nrens),truncation
   valid_inputs=.false.
   if (.not.ieee_is_finite(truncation)) return
   valid_inputs=storage_size(1.0)==64 .and. ndim>=0 .and. nrens>=2 .and. nrobs>=0 .and. &
                truncation>0.0 .and. truncation<=1.0
   if (valid_inputs) valid_inputs=all(ieee_is_finite(D)) .and. all(ieee_is_finite(Y))
end function
logical function valid_ies(ndim,nrens,nrobs,D,Y,mode,truncation,steplength)
   integer, intent(in) :: ndim,nrens,nrobs,mode
   real, intent(in) :: D(nrobs,nrens),Y(nrobs,nrens),truncation,steplength
   valid_ies=.false.
   if (.not.ieee_is_finite(steplength)) return
   valid_ies=valid_inputs(ndim,nrens,nrobs,D,Y,truncation) .and. (mode==10 .or. mode==13) .and. &
             steplength>0.0 .and. steplength<=1.0
end function
end module
