module m_enkf
   implicit none
contains

subroutine enkf(mem,nx,nrens,obs,obsvar,obspos,nrobs,mode_analysis,truncation,covmodel,dx,rh,rd, &
                lrandrot,lsymsqrt,inflate,infmult,local,robs,obstreshold,E,ne)
! Example wrapper: scalar observations taken directly from the state.
! E and mode_analysis are never changed. robs is measured in grid cells.
! Modes 10,11,21 use the prescribed variance for diagonal R.
! For Gaussian errors the common E ensemble estimates the covariance;
! mode 10 uses its diagonal only (mode 0 whitens correlated errors).
   use m_analysis, only: analysis
   use m_preexact
   use m_wtime
   integer, intent(in) :: nx,nrens,ne,nrobs,mode_analysis,local,inflate
   real, intent(inout) :: mem(nx,nrens)
   real, intent(in) :: obs(nrobs),obsvar,E(nrobs,nrens*ne)
   integer, intent(in) :: obspos(nrobs)
   logical, intent(in) :: lrandrot,lsymsqrt
   real, intent(in) :: robs,obstreshold,infmult,truncation,dx,rh,rd
   character(len=8), intent(in) :: covmodel

   real, allocatable :: S(:,:),Eu(:,:),Ep(:,:),innovation(:),meanS(:),scaling(:)
   real, allocatable :: submem(:,:),subS(:,:),subE(:,:),subEp(:,:),subinnov(:),errinf(:),centered(:)
   real stdA,stdS,corr
   integer i,m,j,nobs,icall,nre
   integer, allocatable :: idx(:)
   logical prescribed_diag

   if (nrens < 2 .or. ne < 1 .or. nrobs < 0 .or. nx < 0) error stop 'enkf: invalid dimensions'
   if (.not.(obsvar > 0.0)) error stop 'enkf: invalid observation variance'
   if (local < 0 .or. local > 2) error stop 'enkf: invalid localization mode'
   if (local == 1 .and. robs < 0.0) error stop 'enkf: invalid localization radius'
   if (local == 2 .and. .not.(obstreshold >= 0.0 .and. obstreshold < 1.0)) &
      error stop 'enkf: invalid correlation cutoff'
   if (dx <= 0.0 .or. rh < 0.0 .or. rd < 0.0) error stop 'enkf: invalid spatial parameters'
   if (covmodel /= 'diagonal' .and. covmodel /= 'gaussian') error stop 'enkf: invalid covariance model'
   select case(mode_analysis)
   case(0,10,11,12,13,21,22,23)
   case default
      error stop 'enkf: invalid analysis mode'
   end select
   if (nrobs == 0 .or. nx == 0) return
   if (any(obspos < 1) .or. any(obspos > nx)) error stop 'enkf: observation index out of bounds'

   nre=nrens*ne
   prescribed_diag=covmodel=='diagonal' .and. &
                   (mode_analysis==10 .or. mode_analysis==11 .or. mode_analysis==21)
   if (covmodel=='gaussian' .and. mode_analysis==10) &
      print '(a)','enkf: mode 10 uses only the diagonal of the Gaussian covariance; use mode 0 for whitening'

   allocate(S(nrobs,nrens),Eu(nrobs,nre),Ep(nrobs,nrens),innovation(nrobs),meanS(nrobs),scaling(nrobs))
   do j=1,nrens
      S(:,j)=mem(obspos,j)
   enddo
   meanS=sum(S,dim=2)/real(nrens)
   innovation=obs-meanS
   do m=1,nrobs
      S(m,:)=S(m,:)-meanS(m)
      Eu(m,:)=E(m,:)-sum(E(m,:))/real(nre)
      if (prescribed_diag) then
         scaling(m)=1.0/sqrt(obsvar)
      else
         scaling(m)=norm2(Eu(m,:))/sqrt(real(nre-1))
         if (.not.(scaling(m) > sqrt(tiny(1.0)))) error stop 'enkf: zero sampled observation variance'
         scaling(m)=1.0/scaling(m)
      endif
      Eu(m,:)=scaling(m)*Eu(m,:)
      S(m,:)=scaling(m)*S(m,:)
      innovation(m)=scaling(m)*innovation(m)

! The first N of M centered samples need not themselves have zero mean.
! Recenter this subset for stochastic innovations, without changing Eu or E.
! sqrt((N)/(N-1)) is NOT applied here: these are ordinary error samples.
      Ep(m,:)=Eu(m,1:nrens)-sum(Eu(m,1:nrens))/real(nrens)
   enddo

   if (local == 0) then
      call cputimeA('       CPU start global analysis')
      allocate(errinf(nrobs))
      errinf=1.0
      call apply_update(mem,S,Eu,Ep,innovation,errinf,.true.)
      call cputimeB('       CPU finish global analysis')
   else
      allocate(idx(nrobs),errinf(nrobs),centered(nrens))
      icall=0
      do i=1,nx
         nobs=0
         errinf=1.0
         if (local == 1) then
            do m=1,nrobs
               if (real(abs(obspos(m)-i)) < robs) then
                  nobs=nobs+1
                  idx(nobs)=m
               endif
            enddo
         else
            centered=mem(i,:)-sum(mem(i,:))/real(nrens)
            stdA=norm2(centered)
            if (stdA <= sqrt(tiny(1.0))) cycle
            do m=1,nrobs
               stdS=norm2(S(m,:))
               if (stdS <= sqrt(tiny(1.0))) cycle
               corr=dot_product(centered/stdA,S(m,:)/stdS)
               corr=max(-1.0,min(1.0,corr))
               if (abs(corr) > obstreshold) then
                  nobs=nobs+1
                  idx(nobs)=m
                  ! Retain the original hard-threshold localization (inf=0).
                  errinf(nobs)=measerrinf(obstreshold,corr,0,10.0)
               endif
            enddo
         endif
         if (nobs==0) cycle

         allocate(submem(1,nrens),subS(nobs,nrens),subE(nobs,nre),subEp(nobs,nrens),subinnov(nobs))
         submem(1,:)=mem(i,:)
         subS=S(idx(1:nobs),:)
         subE=Eu(idx(1:nobs),:)
         subEp=Ep(idx(1:nobs),:)
         subinnov=innovation(idx(1:nobs))
         call apply_update(submem,subS,subE,subEp,subinnov,errinf(1:nobs),icall==0)
         mem(i,:)=submem(1,:)
         icall=icall+1
         deallocate(submem,subS,subE,subEp,subinnov)
      enddo
   endif

contains

subroutine apply_update(A,Sl,El,Epl,innovl,factors,update_rotation)
! One common path for global and local analysis. Covariance construction is
! deferred until this point, so perturbation-based modes need no dense R.
   real, contiguous, intent(inout) :: A(:,:),Sl(:,:),El(:,:)
   real, intent(in) :: Epl(:,:),innovl(:),factors(:)
   logical, intent(in) :: update_rotation
   real, allocatable :: Rl(:,:),Dl(:,:),S0(:,:),D0(:,:),Rdummy(:,:),Edummy(:,:)
   integer k,j,m,nd,rank,mode

   m=size(Sl,1)
   nd=size(A,1)
   mode=mode_analysis
   allocate(Dl(m,nrens))
   ! For the global call Sl and El are already scaled. Error inflation
   ! multiplies the error standard deviation, not the model anomalies.
   do k=1,m
      if (.not.(factors(k)>0.0)) error stop 'enkf: invalid local error scale'
      El(k,:)=factors(k)*El(k,:)
      Dl(k,:)=innovl(k)+factors(k)*Epl(k,:)-Sl(k,:)
   enddo

   select case(mode)
   case(0)
      call preexact(El,Sl,Dl,m,nrens,nre,rank)
      if (rank==0) return
      allocate(S0(rank,nrens),D0(rank,nrens),Rdummy(rank,1),Edummy(rank,1))
      S0=Sl(1:rank,:)
      D0=Dl(1:rank,:)
      Rdummy=0.0
      ! E and innovation are not read by mode 10.
      Edummy=0.0
      call analysis(A,Rdummy,Edummy,S0,D0,innovl(1:rank),nd,nrens,rank,.false.,truncation,10, &
                    lrandrot,update_rotation,lsymsqrt,inflate,infmult,ne)
      return
   case(10)
      ! S and D must be whitened for the local diagonal covariance.
      do k=1,m
         Sl(k,:)=Sl(k,:)/factors(k)
         Dl(k,:)=Dl(k,:)/factors(k)
      enddo
      allocate(Rl(m,1))
      Rl=0.0
   case(13,23)
      allocate(Rl(m,1))
      Rl=0.0
   case(11,12,21,22)
      allocate(Rl(m,m))
      if (prescribed_diag) then
         Rl=0.0
         do j=1,m
            Rl(j,j)=factors(j)**2
         enddo
      else
         call dgemm('N','T',m,m,nre,1.0/real(nre-1),El,m,El,m,0.0,Rl,m)
      endif
   end select

   call analysis(A,Rl,El,Sl,Dl,innovl,nd,nrens,m,.false.,truncation,mode, &
                 lrandrot,update_rotation,lsymsqrt,inflate,infmult,ne)
end subroutine apply_update

end subroutine enkf

integer function printlocal(lobs,nrobs,nobs)
   integer, intent(in) :: nrobs
   integer, intent(in) :: nobs
   logical, intent(in) :: lobs(nrobs)
   integer m
   write(*,'(a,i4)',advance='no')'localization:',nobs
   do m=1,nrobs
      if (lobs(m)) write(*,'(tr1,i4)',advance='no')m
   enddo
   write(*,*)
   printlocal=1
end function

real function measerrinf(cutoff,corr,inf,mininf)
   real, intent(in) :: cutoff
   real, intent(in) :: corr
   real, intent(in) :: mininf
   integer, intent(in) :: inf
   real, parameter :: pi=3.1415927
   real a,b,c,fx
   if (.not.(cutoff >= 0.0 .and. cutoff < 1.0)) error stop "measerrinf: invalid cutoff"
   if (abs(corr) .le. cutoff) then
      fx=0.0
      measerrinf=0.0
   else
      select case (inf)
      case(0)
         measerrinf=1.0
      case(1)
         c=cutoff
         a=-c/(1.0-c)
         b=1.0/(1.0-c)
         fx=0.5-0.5*cos((a+b*abs(corr))*pi)
         measerrinf=1.0/(fx+0.001)
      case(2)
         c=sqrt(cutoff)
         a=-c/(1.0-c)
         b=1.0/(1.0-c)
         fx=0.5-0.5*cos((a+b*sqrt(abs(corr)))*pi)
         measerrinf=1.0/(fx+0.001)
      case(3)
         c=sqrt(sqrt(cutoff))
         a=-c/(1.0-c)
         b=1.0/(1.0-c)
         fx=0.5-0.5*cos((a+b*sqrt(sqrt(abs(corr))))*pi)
         measerrinf=1.0/(fx+0.001)
      case default
         error stop 'measerrinf: invalid inflation function'
      end select
      measerrinf=min(mininf,measerrinf)
   endif
end function
end module
