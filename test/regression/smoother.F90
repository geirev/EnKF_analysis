module smoother_callbacks
   use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
   implicit none
   logical :: reject_called=.false.
contains
subroutine forward(A,Y,ndim,nrens,nrobs)
   integer, intent(in) :: ndim,nrens,nrobs
   real, intent(in) :: A(ndim,nrens)
   real, intent(out) :: Y(nrobs,nrens)
   Y(1,:)=A(1,:)+0.2*A(3,:)
   Y(2,:)=A(2,:)-0.3*A(1,:)
end subroutine
subroutine reject_forward(A,Y,ndim,nrens,nrobs)
   integer, intent(in) :: ndim,nrens,nrobs
   real, intent(in) :: A(ndim,nrens)
   real, intent(out) :: Y(nrobs,nrens)
   if (.not.reject_called) then
      Y=1.e5
      reject_called=.true.
   else
      Y=ieee_value(1.0,ieee_quiet_nan)
   endif
end subroutine
end module smoother_callbacks

program smoother
   use m_assimilation
   use smoother_callbacks, only: forward,reject_forward,reject_called
   use m_observation_stats, only: observation_statistics
   use m_ies, only: ensemble_transform,ies
   use m_costfunction, only: costfunction
   use m_scaling, only: covariance_factor,whiten
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
   implicit none
   integer, parameter :: n=6,m=2,nx=3,many=8
   real, parameter :: tol=3.e-10
   real A0(nx,n),A(nx,n),Aref(nx,n),Y0(m,n),Y(m,n),D(m,n),E(m,n),S(m,n),dmean(m),innov(m),R(m,m)
   real W(n,n),W0(n,n),Wref(n,n),X(n,n),Rknown(m,m),sigma(m),costs(4),Dseq(m,n,2),alpha(2),Yref(m,n)
   real dm(m,n),Ybig(many,n),Dbig(many,n),sigbig(many),Dempty(0,n),Yempty(0,n),A3(1,nx,n)
   real Pxy(nx,m),Pyy(m,m),Pxx(nx,nx),gain(nx,m),cpost(nx,nx),meanpost(nx),mu(nx),Acenter(nx,n)
   real L(m,m),Yw(m,n),Dw(m,n),cost
   integer i,j,k,mode,info,tests,ntrials,lapack_info
   tests=0
   do j=1,n
      A0(:,j)=[real(j)-2.5,sin(real(j)),cos(real(2*j))]
      D(:,j)=[0.5+0.3*cos(real(j))+0.6*sin(real(3*j)), -0.2+0.7*cos(real(2*j))]
   enddo
   call forward(A0,Y0,nx,n,m)
   call observation_statistics(D,Y0,dmean,E,S,innov,R)
   call check('perturbed observation mean',maxval(abs(dmean-sum(D,dim=2)/real(n))),tol)
   call check('perturbations centered',maxval(abs(sum(E,dim=2))),tol)
   call check('sample covariance',maxval(abs(R-matmul(E,transpose(E))/real(n-1))),tol)

   ! Independent observation-space linear update.
   call reference(A0,D,Y0,R,Aref)
   do mode=10,13
      A=A0
      call assimilation(A,D,Y0,nx,n,m,mode,1.0,info=info)
      call ok('common assimilation mode',info)
      call check('common stochastic update',maxval(abs(A-Aref)),tol)
   enddo
   A3(1,:,:)=A0
   call assimilation(A3,D,Y0,nx,n,m,10,1.0,info=info)
   call ok('rank-three caller',info)
   call check('rank-three common interface',maxval(abs(A3(1,:,:)-Aref)),tol)

   ! Deterministic modes: analytic posterior first and second moments.
   mu=sum(A0,dim=2)/real(n)
   Acenter=A0-spread(mu,2,n)
   Pxy=matmul(Acenter,transpose(S))/real(n-1)
   Pyy=matmul(S,transpose(S))/real(n-1)+R
   Pxx=matmul(Acenter,transpose(Acenter))/real(n-1)
   block
      real gt(m,nx)
      gt=transpose(Pxy)
      call dposv('U',m,nx,Pyy,m,gt,m,lapack_info)
      if (lapack_info/=0) error stop 'square-root reference solve'
      gain=transpose(gt)
   end block
   meanpost=mu+matmul(gain,innov)
   cpost=Pxx-matmul(gain,transpose(Pxy))
   do mode=21,23
      A=A0
      call assimilation(A,D,Y0,nx,n,m,mode,1.0,info=info)
      call ok('common square-root mode',info)
      call check('SQRT mean',maxval(abs(sum(A,dim=2)/real(n)-meanpost)),tol)
      Acenter=A-spread(sum(A,dim=2)/real(n),2,n)
      call check('SQRT covariance',maxval(abs(matmul(Acenter,transpose(Acenter))/real(n-1)-cpost)),tol)
   enddo

   ! A zero-W full IES step equals the ordinary stochastic ES.
   do mode=10,13,3
      W=0.0
      A=A0
      call ies_step(A,D,Y0,W,nx,n,m,1.0,mode,1.0,info=info)
      call ok('IES first step',info)
      call check('one IES step equals ES',maxval(abs(A-Aref)),tol)
      W0=W
      call ensemble_transform(W,X,n)
      call check('ensemble coefficient transform',maxval(abs(matmul(A0,X)-A)),tol)
      ! Linear predictions: the next IES step has the same fixed point.
      call forward(A,Y,nx,n,m)
      call ies_step(A,D,Y,W,nx,n,m,1.0,mode,1.0,A0=A0,info=info)
      call ok('IES next trial',info)
      call check('linear IES fixed point',maxval(abs(A-Aref)),tol)
      call check('linear IES fixed coefficients',maxval(abs(W-W0)),tol)
      W=0.0
      A=A0
      call ies_step(A,D,Y0,W,nx,n,m,0.5,mode,1.0,info=info)
      call ok('IES half step',info)
      call check('half step',maxval(abs(A-0.5*(A0+Aref))),tol)
      A=A0
      call esmda_step(A,D,Y0,nx,n,m,1.0,mode,1.0,info=info)
      call ok('ES-MDA alpha=1',info)
      call check('one ES-MDA step equals ES',maxval(abs(A-Aref)),tol)

      dm=spread(dmean,2,n)+sqrt(3.0)*E
      call reference(A0,dm,Y0,3.0*R,Aref)
      A=A0
      call esmda_step(A,D,Y0,nx,n,m,3.0,mode,1.0,info=info)
      call ok('ES-MDA alpha=3',info)
      call check('correct observation inflation',maxval(abs(A-Aref)),tol)
      call reference(A0,D,Y0,R,Aref)
   enddo

   ! Known covariance and diagonal vector supply different metrics when
   ! desired. The mode-13 inversion still uses the supplied perturbations.
   sigma=[0.3,0.8]
   Rknown=0.0
   do i=1,m
      Rknown(i,i)=sigma(i)**2
   enddo
   call reference(A0,D,Y0,Rknown,Aref)
   A=A0
   call assimilation(A,D,Y0,nx,n,m,10,1.0,sigma=sigma,info=info)
   call ok('known diagonal exact',info)
   call check('known diagonal result',maxval(abs(A-Aref)),tol)
   A=A0
   W=0.0
   call ies_step(A,D,Y0,W,nx,n,m,1.0,10,1.0,R_known=Rknown,info=info)
   call ok('full known covariance',info)
   call check('known matrix vs diagonal vector',maxval(abs(A-Aref)),tol)
   Rknown(1,2)=0.1
   Rknown(2,1)=0.1
   call reference(A0,D,Y0,Rknown,Aref)
   A=A0
   call assimilation(A,D,Y0,nx,n,m,10,1.0,R_known=Rknown,info=info)
   call ok('known correlated exact',info)
   call check('correlated exact result',maxval(abs(A-Aref)),tol)
   A=A0
   call esmda_step(A,D,Y0,nx,n,m,1.0,10,1.0,R_known=Rknown,info=info)
   call ok('known correlated MDA',info)
   call check('correlated exact MDA result',maxval(abs(A-Aref)),tol)

   ! Check the migrated low-level IES interface directly (caller whitening).
   L=Rknown
   call covariance_factor(L,info)
   call ok('Cholesky factor',info)
   Yw=Y0
   Dw=D
   call whiten(Yw,L=L)
   call whiten(Dw,L=L)
   Wref=0.0
   call ies(Yw,Dw,Wref,n,m,1.0,10,1.0)
   call ensemble_transform(Wref,X,n)
   call check('low-level migrated IES',maxval(abs(matmul(A0,X)-Aref)),tol)

   ! Model-independent IES driver, fixed prior and cost.
   A=A0
   Y=Y0
   call ies_solve(A,D,Y,W,nx,n,m,forward,4,1.0,10,1.0,R_known=Rknown, &
                  cost_history=costs,ntrials=ntrials,info=info)
   call ok('IES driver',info)
   call check('linear IES solution',maxval(abs(A-Aref)),tol)
   call forward(A,Yref,nx,n,m)
   call check('driver retains accepted predictions',maxval(abs(Y-Yref)),tol)
   if (any(costs(2:)>costs(:3))) error stop 'cost increased'
   tests=tests+1
   call ensemble_transform(W,X,n)
   call check('driver retains accepted W',maxval(abs(A-matmul(A0,X))),tol)
   call ies_cost(D,Y,W,n,m,cost,R_known=Rknown,info=info)
   call ok('external cost',info)
   call check('external cost equals driver cost',abs(cost-costs(4)),tol)
   ! Both finite but worse cost and nonfinite predictions must reject.
   reject_called=.false.
   A=A0
   Y=Y0
   call ies_solve(A,D,Y,W,nx,n,m,reject_forward,4,1.0,13,1.0,R_known=Rknown, &
                  cost_history=costs,ntrials=ntrials,info=info)
   call ok('IES rejected trials',info)
   if (.not.reject_called .or. ntrials/=4) error stop 'rejection not exercised'
   call check('rejected A',maxval(abs(A-A0)),0.0)
   call check('rejected Y',maxval(abs(Y-Y0)),0.0)
   call check('rejected W',maxval(abs(W)),0.0)
   call check('rejected cost',maxval(abs(costs-costs(1))),0.0)

   ! Sequential independently perturbed MDA versus explicit client loop.
   Dseq(:,:,1)=D
   Dseq(:,:,2)=D(:,n:1:-1)
   alpha=[1.5,3.0]
   do mode=10,13,3
      A=A0
      Y=Y0
      do k=1,2
         call esmda_step(A,Dseq(:,:,k),Y,nx,n,m,alpha(k),mode,1.0,sigma=sigma,info=info)
         call ok('externally driven MDA',info)
         call forward(A,Y,nx,n,m)
      enddo
      Aref=A
      Yref=Y
      A=A0
      Y=Y0
      call esmda_solve(A,Dseq,Y,nx,n,m,2,forward,mode,1.0,alpha=alpha,sigma=sigma,info=info)
      call ok('callback MDA',info)
      call check('MDA callback solution',maxval(abs(A-Aref)),tol)
      call check('MDA callback predictions',maxval(abs(Y-Yref)),tol)
   enddo
   A=A0
   Y=Y0
   call esmda_solve(A,Dseq,Y,nx,n,m,2,forward,10,1.0,alpha=[2.0,3.0],sigma=sigma,info=info)
   if (info/=analysis_invalid .or. any(A/=A0)) error stop 'invalid MDA schedule accepted'
   tests=tests+1
   reject_called=.true.
   A=A0
   Y=Y0
   call esmda_solve(A,Dseq,Y,nx,n,m,2,reject_forward,10,1.0,sigma=sigma,info=info)
   if (info/=analysis_failure) error stop 'invalid MDA prediction accepted'
   call check('MDA failed trial leaves A unchanged',maxval(abs(A-A0)),0.0)
   call check('MDA failed trial leaves Y unchanged',maxval(abs(Y-Y0)),0.0)

   ! More observations than members: sampled R is singular, but mode 13
   ! works without forming it; known diagonal covariance supports mode 10.
   do i=1,many
      Ybig(i,:)=real(i)*Y0(1,:)+sin(real(i))*Y0(2,:)
      Dbig(i,:)=real(i)*D(1,:)+cos(real(i))*D(2,:)
      sigbig(i)=0.1+0.05*real(i)
   enddo
   A=A0
   call assimilation(A,Dbig,Ybig,nx,n,many,10,1.0,info=info)
   if (info/=analysis_covariance .or. any(A/=A0)) error stop 'singular sample covariance not rejected'
   tests=tests+1
   call esmda_step(A,Dbig,Ybig,nx,n,many,2.0,13,1.0,info=info)
   call ok('rank-deficient sampled-error mode',info)
   if (.not.all(ieee_is_finite(A))) error stop 'nonfinite subspace result'
   A=A0
   call esmda_step(A,Dbig,Ybig,nx,n,many,2.0,10,1.0,sigma=sigbig,info=info)
   call ok('large-observation known diagonal mode',info)
   if (.not.all(ieee_is_finite(A))) error stop 'nonfinite known covariance result'

   A=A0
   W=0.0
   call ies_step(A,Dempty,Yempty,W,nx,n,0,1.0,10,1.0,info=info)
   call ok('empty observation step',info)
   call check('empty observations no update',maxval(abs(A-A0)),0.0)
   call assimilation(A,D,Y0,nx,n,m,10,1.0,sigma=[1.0,0.0],info=info)
   if (info/=analysis_invalid .or. any(A/=A0)) error stop 'nonpositive sigma accepted'
   tests=tests+1
   print '(a,i0,a)','Smoother regression: ',tests,' checks passed'
contains
subroutine reference(Aprior,Dobs,Yobs,Rcov,apost)
   real, intent(in) :: Aprior(nx,n),Dobs(m,n),Yobs(m,n),Rcov(m,m)
   real, intent(out) :: apost(nx,n)
   real So(m,n),C(m,m),H(m,n)
   integer ierr
   So=Yobs-spread(sum(Yobs,dim=2)/real(n),2,n)
   H=Dobs-Yobs
   C=matmul(So,transpose(So))+real(n-1)*Rcov
   call dposv('U',m,n,C,m,H,m,ierr)
   if (ierr/=0) error stop 'independent reference solve'
   apost=Aprior+matmul(matmul(Aprior,transpose(So)),H)
end subroutine
subroutine ok(label,info)
   character(len=*), intent(in) :: label
   integer, intent(in) :: info
   if (info/=analysis_ok) then
      print *,label,info
      error stop 'status not OK'
   endif
   tests=tests+1
end subroutine
subroutine check(label,error,tolerance)
   character(len=*), intent(in) :: label
   real, intent(in) :: error,tolerance
   if (.not.ieee_is_finite(error) .or. error>tolerance) then
      print *,label,error,tolerance
      error stop 'smoother numerical regression failed'
   endif
   tests=tests+1
end subroutine
end program
