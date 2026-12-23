program regression
   use m_analysis, only: analysis
   use mod_anafunc, only: eigsign,inflationfactor_variance
   use m_enkf, only: enkf
   use m_preexact, only: preexact
   use m_mean_preserving_rotation, only: mean_preserving_rotation
   implicit none

   integer, parameter :: n=5,m=2,ne=3,me=n*ne,nx=2
   real, parameter :: tol=2.0e-10
   real :: A(nx,n),Af(nx,n),S(m,n),D(m,n),E(m,me),R(m,m),R0(m,m),innov(m),mu(nx),ep(m,n)
   real :: SR(1,n),DR(1,n),Er(1,me),Rr(1,1),ir(1),A3(1,nx,n)
   real :: C(m,m),Z(m,n),K(nx,m),Cov(nx,nx),P(nx,nx),expected(nx,n),meanref(nx),aa(nx,n),priorA(nx,n)
   real :: tmp(n),rot(n,n),Id(n,n),factor,obs(m),Esave(m,me),localA(nx,n),globalA(nx,n)
   real :: scalarS(1,n),scalarD(1,n),scalarE(1,me),scalarA(nx,n),scalarRef(nx,n),scaler
   real :: w(3),strongA(1,3),strongS(2,3),strongD(2,3),strongR(2,1),strongE(2,1),strongI(2),psi(nx)
   real :: Szero(m,n),Dzero(m,n),emptyS(0,n),emptyD(0,n),emptyR(0,1),emptyE(0,1),emptyI(0)
   integer :: i,j,icase,info,mode,rank,seedsize,tests
   integer, allocatable :: seed(:)

   tests=0
   call random_seed(size=seedsize)
   allocate(seed(seedsize))
   seed=12345
   call random_seed(put=seed)
   Af(1,:)=[-2.0,-0.5,0.0,1.0,3.0]
   Af(2,:)=[1.0,4.0,-1.0,0.5,2.0]
   mu=sum(Af,dim=2)/real(n)
   do j=1,n
      S(:,j)=Af(:,j)-mu
   enddo
   do j=1,me
      E(1,j)=sin(real(j))*0.9+cos(real(2*j))*0.4
      E(2,j)=sin(real(j))*0.4+cos(real(j))*0.8
   enddo
   do i=1,m
      E(i,:)=E(i,:)-sum(E(i,:))/real(me)
      ep(i,:)=E(i,1:n)-sum(E(i,1:n))/real(n)
   enddo
   R=matmul(E,transpose(E))/real(me-1)
   R0=R
   innov=[1.1,-0.7]
   do j=1,n
      D(:,j)=innov+ep(:,j)-S(:,j)
   enddo
   C=matmul(S,transpose(S))+real(n-1)*R
   Z=D
   ! Direct observation-space reference, independent of the ensemble solver.
   call dposv('U',m,n,C,m,Z,m,info)
   if(info/=0) error stop 'reference solve failed'
   expected=Af+matmul(matmul(Af,transpose(S)),Z)
   do mode=11,13
      A=Af
      call analysis(A,R,E,S,D,innov,nx,n,m,.false.,1.0,mode,.false.,.true.,.true.,0,1.0,ne)
      call check('correlated stochastic mode',maxval(abs(A-expected)),tol)
      call check('R preserved',maxval(abs(R-R0)),tol)
   enddo

   P=matmul(S,transpose(S))/real(n-1)
   C=P+R
   K=P
   call dposv('U',m,m,C,m,K,m,info)
   if(info/=0) error stop 'reference gain failed'
   K=transpose(K)
   meanref=mu+matmul(K,innov)
   Cov=P-matmul(K,P)
   do mode=21,23
      A=Af
      call analysis(A,R,E,S,D,innov,nx,n,m,.false.,1.0,mode,.false.,.true.,.true.,0,1.0,ne)
      call moments('correlated SQRT',A,meanref,Cov)
   enddo
   A=Af
   call analysis(A,R,E,S,D,innov,nx,n,m,.false.,1.0,23,.true.,.true.,.false.,0,1.0,ne)
   call moments('SQRT with mean-preserving rotation',A,meanref,Cov)
   aa=A
   A=Af
   call analysis(A,R,E,S,D,innov,nx,n,m,.false.,1.0,23,.true.,.false.,.true.,0,1.0,ne)
   call check('saved rotation reused',maxval(abs(aa-A)),tol)
   call mean_preserving_rotation(rot,n)
   Id=0.0
   do i=1,n
      Id(i,i)=1.0
   enddo
   call check('rotation orthogonality',maxval(abs(matmul(rot,transpose(rot))-Id)),tol)
   tmp=sum(rot,dim=2)
   call check('rotation mean preservation',maxval(abs(tmp-1.0)),tol)

! Single observation and exact diagonal (whitened) inversion.
   SR=S(1:1,:)
   DR=D(1:1,:)
   Er=E(1:1,:)
   Rr(1,1)=R(1,1)
   ir=innov(1)
   scalarRef=Af+matmul(matmul(Af,transpose(SR)),DR)/(sum(SR**2)+real(n-1)*Rr(1,1))
   do mode=11,13
      scalarA=Af
      call analysis(scalarA,Rr,Er,SR,DR,ir,nx,n,1,.false.,1.0,mode,.false.,.true.,.true.,0,1.0,ne)
      call check('single observation stochastic',maxval(abs(scalarA-scalarRef)),tol)
   enddo
   scaler=1.0/sqrt(Rr(1,1))
   scalarS=SR*scaler
   scalarD=DR*scaler
   scalarE=Er*scaler
   scalarA=Af
   call analysis(scalarA,Rr,scalarE,scalarS,scalarD,ir,nx,n,1,.false.,1.0,10,.false.,.true.,.true.,0,1.0,ne)
   call check('single observation exact mode 10',maxval(abs(scalarA-scalarRef)),tol)
   K(:,1)=matmul(Af,SR(1,:))/(sum(SR**2)+real(n-1)*Rr(1,1))
   meanref=mu+K(:,1)*ir(1)
   Cov=P-spread(K(:,1),2,nx)*spread(P(1,:),1,nx)
   do mode=21,23
      A=Af
      call analysis(A,Rr,Er,SR,DR,ir,nx,n,1,.false.,1.0,mode,.false.,.true.,.true.,0,1.0,ne)
      call moments('single observation SQRT',A,meanref,Cov)
   enddo

! Rank-three, contiguous actual argument associated without any reshape.
   A3(1,:,:)=Af
   call analysis(A3,Rr,scalarE,scalarS,scalarD,ir,nx,n,1,.false.,1.0,10,.false.,.true.,.true.,0,1.0,ne)
   call check('rank-3 actual argument',maxval(abs(A3(1,:,:)-scalarRef)),tol)

! Whitening, zero rank, and dominant eigenvalue crossing the retention limit.
   scalarS=SR
   scalarD=DR
   call preexact(Er,scalarS,scalarD,1,n,me,rank)
   if(rank/=1) error stop 'single measurement whitening discarded'
   scalarA=Af
   call analysis(scalarA,Rr,scalarE,scalarS,scalarD,ir,nx,n,1,.false.,1.0,10,.false.,.true.,.true.,0,1.0,ne)
   call check('single observation whitening',maxval(abs(scalarA-scalarRef)),tol)
   w=[0.0,1.0,1.0e8]
   call eigsign(w,3,0.99)
   call check('dominant eigenvalue retained',abs(w(3)-1.e-8),1.e-15)
   strongA(1,:)=[-1.0,0.0,1.0]
   strongS(1,:)=[-1.e4,0.0,1.e4]
   strongS(2,:)=0.0
   strongD(1,:)=1.e4
   strongD(2,:)=0.0
   strongI=0.0
   strongR=0.0
   strongE=0.0
   call analysis(strongA,strongR,strongE,strongS,strongD,strongI,1,3,2,.false.,1.0,10, &
                 .false.,.true.,.true.,0,1.0,1)
   call check('strongly observed exact solve',maxval(abs(strongA(1,:)-[-1.e-8,1.0-1.e-8,2.0-1.e-8])),1.e-7)
   Szero=0.0
   Dzero=D
   do mode=11,13
      A=Af
      call analysis(A,R,E,Szero,Dzero,innov,nx,n,m,.false.,1.0,mode,.false.,.true.,.true.,0,1.0,ne)
      call check('collapsed observed ensemble: stochastic',maxval(abs(A-Af)),tol)
   enddo
   do mode=21,23
      A=Af
      call analysis(A,R,E,Szero,Dzero,innov,nx,n,m,.false.,1.0,mode,.false.,.true.,.true.,0,1.0,ne)
      call check('collapsed observed ensemble: SQRT',maxval(abs(A-Af)),tol)
   enddo
   A=Af
   call analysis(A,emptyR,emptyE,emptyS,emptyD,emptyI,nx,n,0,.false.,1.0,10,.false.,.true.,.true.,0,1.0,ne)
   call check('zero observations',maxval(abs(A-Af)),tol)

! Legacy EnOI scalar analysis.
   psi=mu
   call analysis2_EnOI(Af,psi,ir,Rr,SR,nx,n,1,.false.)
   call check('EnOI scalar update',maxval(abs(psi-meanref)),tol)

! Wrapper: common E, no input mutation, localized update equals global
! when each state sees every observation. Correlated mode 0 uses whitening.
   priorA=Af
   Esave=E
   obs=mu+innov
   do icase=1,8
      select case(icase)
      case(1:4)
         mode=9+icase
      case(5:7)
         mode=16+icase
      case(8)
         mode=0
      end select
      globalA=Af
      localA=Af
      call enkf(globalA,nx,n,obs,0.5,[1,2],m,mode,1.0,'gaussian',1.0,1.0,1.0, &
                .false.,.true.,0,1.0,0,10.0,0.0,E,ne)
      call enkf(localA,nx,n,obs,0.5,[1,2],m,mode,1.0,'gaussian',1.0,1.0,1.0, &
                .false.,.true.,0,1.0,1,10.0,0.0,E,ne)
      call check('global-local all observations',maxval(abs(globalA-localA)),tol)
      call check('E preserved',maxval(abs(E-Esave)),tol)
      if(mode==11 .or. mode==12 .or. mode==13 .or. mode==0) &
         call check('wrapper correlated reference',maxval(abs(globalA-expected)),tol)
      if(icase==8) then
         if(mode/=0) error stop 'mode argument changed'
      endif
   enddo
   ! adaptive selection with zero-spread state should be safe.
   localA=priorA
   localA(1,:)=mu(1)
   call enkf(localA,nx,n,obs,0.5,[1,2],m,23,1.0,'gaussian',1.0,1.0,1.0, &
             .false.,.true.,0,1.0,2,10.0,0.0,E,ne)
   call check('adaptive zero-spread state',maxval(abs(localA(1,:)-mu(1))),tol)

   A=Af
   call analysis(A,R,E,S,D,innov,nx,n,m,.false.,1.0,23,.false.,.true.,.true.,3,0.0,ne)
   localA=Af
   call analysis(localA,R,E,S,D,innov,nx,n,m,.false.,1.0,23,.false.,.true.,.true.,0,1.0,ne)
   call check('deterministic inflation multiplier zero',maxval(abs(A-localA)),tol)
   call inflationfactor_variance(Id,n,factor)
   call check('identity deterministic inflation',abs(factor-1.0),tol)
   call inflationfactor_variance(0.5*Id+0.5/real(n),n,factor)
   call check('halved-spread deterministic inflation',abs(factor-2.0),tol)
   call large_subspace
   print '(a,i0,a)','PASS: ',tests,' numerical assertions'

contains
subroutine large_subspace
! m>N: rank of centered S is <= N-1; projected modes must agree for
! a shared R even though they need not agree with the full correlated solve.
   integer, parameter :: nl=4,ml=7,nd=12,nel=3,merr=nl*nel
   real state0(nd,nl),state(nd,nl),pred(ml,nl),err(ml,merr),covr(ml,ml),pert(ml,nl)
   real delta(ml),DL(ml,nl),ref(nd,nl),Eonly(ml,1),mean1(nd),mean2(nd),an1(nd,nl),an2(nd,nl)
   real state3(2,6,nl)
   real, allocatable :: state4(:,:,:,:)
   integer i,j
   do j=1,nl
      do i=1,nd
         state0(i,j)=sin(real(i*j))*0.2+cos(real(i+j))
      enddo
   enddo
   pred=state0(1:ml,:)
   do i=1,ml
      pred(i,:)=pred(i,:)-sum(pred(i,:))/real(nl)
      do j=1,merr
         err(i,j)=sin(real(i*j))+cos(real(i+j))
      enddo
      err(i,:)=err(i,:)-sum(err(i,:))/real(merr)
      pert(i,:)=err(i,1:nl)-sum(err(i,1:nl))/real(nl)
      delta(i)=0.25*cos(real(i))
      DL(i,:)=delta(i)+pert(i,:)-pred(i,:)
   enddo
   covr=matmul(err,transpose(err))/real(merr-1)
   Eonly=0.0
   ref=state0
   state=state0
   call analysis(ref,covr,Eonly,pred,DL,delta,nd,nl,ml,.false.,1.0,12,.false.,.true.,.true.,0,1.0,nel)
   call analysis(state,Eonly,err,pred,DL,delta,nd,nl,ml,.false.,1.0,13,.false.,.true.,.true.,0,1.0,nel)
   call check('m>N stochastic subspace equivalence, X5 branch',maxval(abs(ref-state)),tol)

   ! Nontrivial spatial dimensions, member last. The module procedure must
   ! interpret the same storage as A(nd,nl). RESHAPE is used here solely
   ! to prepare and compare the test arrays, not at the analysis call.
   state3=reshape(state0,shape(state3))
   allocate(state4(2,2,3,nl))
   state4=reshape(state0,shape(state4))
   ! Use the same mode as the 2D reference to isolate array association.
   call analysis(state3,Eonly,err,pred,DL,delta,nd,nl,ml,.false.,1.0,13,.false.,.true.,.true.,0,1.0,nel)
   call check('rank-3 nontrivial state via module',maxval(abs(reshape(state3,shape(state))-state)),tol)
   call analysis(state4,Eonly,err,pred,DL,delta,nd,nl,ml,.false.,1.0,13,.false.,.true.,.true.,0,1.0,nel)
   call check('rank-4 allocatable state via module',maxval(abs(reshape(state4,shape(state))-state)),tol)
   state4=reshape(state0,shape(state4))
   call assumed_shape_caller(state4,err,pred,DL,delta,nl,ml,nel)
   call check('rank-4 contiguous assumed-shape caller',maxval(abs(reshape(state4,shape(state))-state)),tol)
   ref=state0
   state=state0
   call analysis(ref,covr,Eonly,pred,DL,delta,nd,nl,ml,.false.,1.0,22,.false.,.true.,.true.,0,1.0,nel)
   call analysis(state,Eonly,err,pred,DL,delta,nd,nl,ml,.false.,1.0,23,.false.,.true.,.true.,0,1.0,nel)
   mean1=sum(ref,dim=2)/real(nl)
   mean2=sum(state,dim=2)/real(nl)
   do j=1,nl
      an1(:,j)=ref(:,j)-mean1
      an2(:,j)=state(:,j)-mean2
   enddo
   call check('m>N SQRT projected mean',maxval(abs(mean1-mean2)),tol)
   call check('m>N SQRT projected covariance',maxval(abs(matmul(an1,transpose(an1))-matmul(an2,transpose(an2)))),tol)
end subroutine large_subspace

subroutine assumed_shape_caller(ensemble,err,pred,DL,delta,nl,ml,nel)
! Model-style routine receiving a contiguous multidimensional ensemble.
   integer, intent(in) :: nl,ml,nel
   real, contiguous, intent(inout) :: ensemble(:,:,:,:)
   real, intent(in) :: err(ml,nl*nel),pred(ml,nl),DL(ml,nl),delta(ml)
   real Rdummy(ml,1)
   integer nd
   nd=size(ensemble,1)*size(ensemble,2)*size(ensemble,3)
   if (size(ensemble,4)/=nl) error stop 'ensemble size mismatch'
   Rdummy=0.0
   call analysis(ensemble,Rdummy,err,pred,DL,delta,nd,nl,ml,.false.,1.0,13, &
                 .false.,.true.,.true.,0,1.0,nel)
end subroutine assumed_shape_caller

subroutine check(label,err,tolerance)
   character(len=*), intent(in) :: label
   real, intent(in) :: err,tolerance
   if (.not.(err<=tolerance)) then
      print '(a,a,a,es14.6,a,es14.6)','FAIL: ',label,' error ',err,' versus ',tolerance
      error stop 1
   endif
   tests=tests+1
end subroutine

subroutine moments(label,ens,mref,cref)
   character(len=*), intent(in) :: label
   real, intent(in) :: ens(nx,n),mref(nx),cref(nx,nx)
   real mean(nx),an(nx,n)
   integer j
   mean=sum(ens,dim=2)/real(n)
   do j=1,n
      an(:,j)=ens(:,j)-mean
   enddo
   call check(label//' mean',maxval(abs(mean-mref)),tol)
   call check(label//' covariance',maxval(abs(matmul(an,transpose(an))/real(n-1)-cref)),tol)
end subroutine
end program regression
