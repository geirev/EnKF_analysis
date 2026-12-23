module m_analysis
   implicit none
   private
   public :: analysis
contains

subroutine analysis(A, R, E, S, D, innov, ndim, nrens, nrobs, verbose, truncation, mode, &
                    lrandrot,lupdate_randrot,lsymsqrt,inflate,infmult,ne)
! Explicit-shape A permits sequence association with contiguous
! multidimensional state arrays laid out as (state dimensions, member).
! Callers import analysis via USE m_analysis, ONLY: analysis.
! Compile with the same real precision as the calling application and BLAS
! (the existing library build uses -fdefault-real-8).
!
! S = unnormalized, centered predicted observations; D = perturbed innovations.
! innov = observation minus mean predicted observation.
! E = centered measurement perturbations (N*ne columns).
! R = observation covariance (not modified). Modes 10,13,23 do not access R:
! in those modes a dummy R(nrobs,1) can be supplied to avoid dense storage.
! E is read only in modes 13,23; otherwise a dummy E(nrobs,1) is sufficient.
! Mode 10 requires S and D already whitened by the observation errors.

   use mod_anafunc
   use m_multa
   use m_ensmean
   implicit none

   integer, intent(in) :: ndim,nrens,nrobs,ne,mode,inflate
   real, intent(inout) :: A(ndim,nrens)
   real, intent(in) :: R(nrobs,*), E(nrobs,*)
   real, intent(in) :: S(nrobs,nrens), D(nrobs,nrens), innov(nrobs)
   real, intent(in) :: truncation,infmult
   logical, intent(in) :: verbose,lrandrot,lupdate_randrot,lsymsqrt

   real, allocatable :: X5(:,:),X2(:,:),X3(:,:),Reps(:,:),C(:,:),Z(:,:),eig(:),ave(:)
   real inffac
   integer i,j,nrmin,iblkmax
   logical lreps

   if (storage_size(1.0) /= 64) error stop 'analysis: double precision required by BLAS'
   if (nrens < 2 .or. ne < 1 .or. ndim < 0 .or. nrobs < 0) error stop 'analysis: invalid dimensions'
   if (.not.(truncation > 0.0 .and. truncation <= 1.0)) error stop 'analysis: invalid truncation'
   if (inflate < 0 .or. inflate > 3) error stop 'analysis: invalid inflation mode'
   if (inflate > 0) then
      if (.not.(infmult >= 0.0)) error stop 'analysis: invalid inflation multiplier'
   endif
   select case(mode)
   case(10,11,12,13,21,22,23)
   case default
      error stop 'analysis: invalid analysis mode'
   end select
   if (nrobs == 0 .or. ndim == 0) return

   lreps=.false.
   if (mode == 10) then
      allocate(X5(nrens,nrens))
      call exact_diag_inversion(S,D,X5,nrens,nrobs)
   else
      select case(mode)
      case(11,21)
         nrmin=nrobs
         allocate(C(nrobs,nrobs),Z(nrobs,nrmin),eig(nrmin))
         C=R(:,1:nrobs)
         call dgemm('N','T',nrobs,nrobs,nrens,1.0,S,nrobs,S,nrobs,real(nrens-1),C,nrobs)
         call eigC(C,nrobs,Z,eig)
         call eigsign(eig,nrobs,truncation)
         deallocate(C)

      case(12,22)
         nrmin=min(nrobs,nrens)
         allocate(Z(nrobs,nrmin),eig(nrmin))
         call lowrankCinv(S,R(:,1:nrobs),nrobs,nrens,nrmin,Z,eig,truncation)

      case(13,23)
         nrmin=min(nrobs,nrens)
         allocate(Z(nrobs,nrmin),eig(nrmin))
         call lowrankE(S,E(:,1:nrens*ne),nrobs,nrens,nrmin,Z,eig,truncation,ne)
      end select

      select case(mode)
      case(11,12,13)
         allocate(X3(nrobs,nrens))
         call genX3(nrens,nrobs,nrmin,eig,Z,D,X3)
         if (2_8*int(ndim,8)*nrobs < 1_8*nrens*(int(nrobs,8)+ndim) .and. inflate<2) then
            if (verbose) print '(a)','   analysis: Representer approach is used'
            lreps=.true.
            allocate(Reps(ndim,nrobs))
            call dgemm('N','T',ndim,nrobs,nrens,1.0,A,ndim,S,nrobs,0.0,Reps,ndim)
         else
            if (verbose) print '(a)','   analysis: X5 approach is used'
            allocate(X5(nrens,nrens))
            call dgemm('T','N',nrens,nrens,nrobs,1.0,S,nrobs,X3,nrobs,0.0,X5,nrens)
            do i=1,nrens
               X5(i,i)=X5(i,i)+1.0
            enddo
         endif
      case(21,22,23)
         allocate(X5(nrens,nrens),X2(nrmin,nrens))
         call meanX5(nrens,nrobs,nrmin,S,Z,eig,innov,X5)
         call genX2(nrens,nrobs,nrmin,S,Z,eig,X2)
         if (verbose .and. .not.lsymsqrt) print "(a)","analysis: one-sided square root disabled"
         call X5sqrt(X2,nrobs,nrens,nrmin,X5,lrandrot,lupdate_randrot,mode,.true.)
      end select
   endif

   if (lreps) then
      call dgemm('N','N',ndim,nrens,nrobs,1.0,Reps,ndim,X3,nrobs,1.0,A,ndim)
   else
      iblkmax=min(ndim,2000)
      call multa(A,X5,ndim,nrens,iblkmax)
   endif

   select case(inflate)
   case(1)
      inffac=infmult
   case(2)
      call inflationfactor(X5,nrens,inffac)
      inffac=1.0+(inffac-1.0)*infmult
      if (.not.(inffac > 0.0)) error stop 'analysis: nonpositive adaptive inflation factor'
   case(3)
      call inflationfactor_variance(X5,nrens,inffac)
      inffac=1.0+(inffac-1.0)*infmult
      if (.not.(inffac > 0.0)) error stop 'analysis: nonpositive deterministic inflation factor'
   case default
      return
   end select

   if (verbose) print '(a,f10.4)','   analysis: inflation factor = ',inffac
   allocate(ave(ndim))
   call ensmean(A,ave,ndim,nrens)
   do j=1,nrens
      A(:,j)=ave+(A(:,j)-ave)*inffac
   enddo
end subroutine analysis

end module m_analysis
