module mod_anafunc
   implicit none
contains

subroutine lowrankE(S,E,nrobs,nrens,nrmin,W,eig,truncation,ne)
   implicit none
   integer, intent(in)  :: nrobs
   integer, intent(in)  :: nrens
   integer, intent(in)  :: nrmin
   integer, intent(in)  :: ne
   real,    intent(in)  :: S(nrobs,nrens)
   real,    intent(in)  :: E(nrobs,nrens*ne)
   real,    intent(out) :: W(nrobs,nrmin)
   real,    intent(out) :: eig(nrmin)
   real,    intent(in)  :: truncation

   real, allocatable :: U0(:,:),sig0(:),X0(:,:)
   integer i,j

   real, allocatable :: U1(:,:)
   real VT1(1,1),query(1)
   real, allocatable :: work(:)
   integer lwork
   integer ierr

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Compute SVD of S=HA`  ->  U0, sig0
   allocate(U0(nrobs,nrmin),sig0(nrmin),X0(nrmin,nrens*ne),U1(nrmin,nrmin))
   call  svdS(S,nrobs,nrens,nrmin,U0,sig0,truncation)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Compute X0=sig0^{*T} U0^T E

! X0= sqrt((N-1)/(M-1)) U0^T E
   call dgemm('t','n',nrmin,nrens*ne,nrobs, (sqrt(real(nrens-1)/real(nrens*ne-1))),U0,nrobs, E,nrobs, 0.0,X0,nrmin)


   do j=1,nrens*ne
   do i=1,nrmin
      X0(i,j)=sig0(i)*X0(i,j)
   enddo
   enddo


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Compute singular value decomposition  of X0(nrmin,nrens*ne)
   call dgesvd("S","N",nrmin,nrens*ne,X0,nrmin,eig,U1,nrmin,VT1,1,query,-1,ierr)
   if (ierr /= 0) error stop "lowrankE: SVD workspace query failed"
   lwork=max(1,ceiling(query(1)))
   allocate(work(lwork))
   eig=0.0

   call dgesvd('S', 'N', nrmin, nrens*ne, X0, nrmin, eig, U1, nrmin, VT1, 1, work, lwork, ierr)
   deallocate(work)
   if (ierr /= 0) then
      error stop 'lowrankE: SVD failed'
   endif

   do i=1,nrmin
      eig(i)=1.0/(1.0+eig(i)**2)
   enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! W = U0 * sig0^{-1} * U1
   do j=1,nrmin
   do i=1,nrmin
      U1(i,j)=sig0(i)*U1(i,j)
   enddo
   enddo

   call dgemm('n','n',nrobs,nrmin,nrmin, 1.0,U0,nrobs, U1,nrmin, 0.0,W,nrobs)


end subroutine


subroutine eigC(R,nrobs,Z,eig)
! Symmetric eigendecomposition; eigenvalues in ascending order.
   integer, intent(in) :: nrobs
   real, intent(in) :: R(nrobs,nrobs)
   real, intent(out) :: Z(nrobs,nrobs),eig(nrobs)
   real, allocatable :: work(:)
   real query(1)
   integer ierr,lwork

   Z=R
   call dsyev('V','U',nrobs,Z,nrobs,eig,query,-1,ierr)
   if (ierr /= 0) error stop 'eigC: workspace query failed'
   lwork=max(1,ceiling(query(1)))
   allocate(work(lwork))
   call dsyev('V','U',nrobs,Z,nrobs,eig,work,lwork,ierr)
   if (ierr /= 0) error stop 'eigC: eigendecomposition failed'
end subroutine



subroutine eigsign(eig,nrobs,truncation)
! Pseudoinverse of a PSD matrix; retain the component reaching the target.
   integer, intent(in) :: nrobs
   real, intent(inout) :: eig(nrobs)
   real, intent(in) :: truncation
   real tol,largest,total,accumulated
   integer i

   if (.not.(truncation > 0.0 .and. truncation <= 1.0)) error stop 'eigsign: invalid truncation'
   largest=maxval(abs(eig))
   if (largest == 0.0) return
   tol=epsilon(1.0)*real(nrobs)*largest
   if (minval(eig) < -tol) error stop 'eigsign: covariance has negative eigenvalues'
   where (eig <= tol) eig=0.0
   total=sum(eig/largest)
   accumulated=0.0
   do i=nrobs,1,-1
      if (eig(i) <= tol) then
         eig(i)=0.0
      elseif (truncation < 1.0 .and. accumulated >= truncation*total) then
         eig(i)=0.0
      else
         accumulated=accumulated+eig(i)/largest
         eig(i)=1.0/eig(i)
      endif
   enddo
end subroutine



subroutine genX2(nrens,nrobs,nrmin,S,W,eig,X2)
! Generate X2= diag(sqrt(eig)) * W^T * S
   implicit none
   integer, intent(in) :: nrens
   integer, intent(in) :: nrobs
   integer, intent(in) :: nrmin ! nrmin=nrobs for A4 and nrmin for A5
   real, intent(in)    :: W(nrobs,nrmin)
   real, intent(in)    :: S(nrobs,nrens)
   real, intent(in)    :: eig(nrmin)
   real, intent(out)   :: X2(nrmin,nrens)
   integer i,j

   call dgemm('t','n',nrmin,nrens,nrobs,1.0,W,nrobs, S,nrobs, 0.0,X2,nrmin)

   do j=1,nrens
   do i=1,nrmin
      X2(i,j)=sqrt(eig(i))*X2(i,j)
   enddo
   enddo

end subroutine



subroutine genX3(nrens,nrobs,nrmin,eig,W,D,X3)
   implicit none
   integer, intent(in) :: nrens
   integer, intent(in) :: nrobs
   integer, intent(in) :: nrmin
   real,    intent(in) :: eig(nrmin)
   real,    intent(in) :: W(nrobs,nrmin)
   real,    intent(in) :: D(nrobs,nrens)
   real,    intent(out) :: X3(nrobs,nrens)

   real X1(nrmin,nrobs)
   real X2(nrmin,nrens)
   integer i,j

   do i=1,nrmin
   do j=1,nrobs
      X1(i,j)=eig(i)*W(j,i)
   enddo
   enddo

!     X2=matmul(X1,D)
      call dgemm('n','n',nrmin,nrens,nrobs,1.0,X1,nrmin,D ,nrobs,0.0,X2,nrmin)

!     X3=matmul(W,X2)
      call dgemm('n','n',nrobs,nrens,nrmin,1.0,W ,nrobs,X2,nrmin,0.0,X3,nrobs)

end subroutine



subroutine meanX5(nrens,nrobs,nrmin,S,W,eig,innov,X5)
   implicit none
   integer, intent(in) :: nrens
   integer, intent(in) :: nrobs
   integer, intent(in) :: nrmin
!   real, intent(in)    :: W(nrmin,nrmin) !Bug reorted by Marco Bajo
   real, intent(in)    :: W(nrobs,nrmin)
   real, intent(in)    :: S(nrobs,nrens)
   real, intent(in)    :: eig(nrmin)
   real, intent(in)    :: innov(nrobs)
   real, intent(out)   :: X5(nrens,nrens)

   real y1(nrmin)
   real y2(nrmin)
   real y3(nrobs)
   real y4(nrens)
   integer i

   if (nrobs==1) then
      y1(1)=W(1,1)*innov(1)
      y2(1)=eig(1)*y1(1)
      y3(1)=W(1,1)*y2(1)
      y4(:)=y3(1)*S(1,:)
   else
      call dgemv('t',nrobs,nrmin,1.0,W,nrobs,innov,1,0.0,y1 ,1)
      y2=eig*y1
      call dgemv('n',nrobs,nrmin,1.0,W ,nrobs,y2,1,0.0,y3 ,1)
      call dgemv('t',nrobs,nrens,1.0,S ,nrobs,y3,1,0.0,y4 ,1)
   endif

   do i=1,nrens
      X5(:,i)=y4(:)
   enddo

! X5=enN + (I - enN) X5  = enN + X5
   X5=1.0/real(nrens) + X5

end subroutine



subroutine X5sqrt(X2,nrobs,nrens,nrmin,X5,lrandrot,lupdate_randrot,mode,lsymsqrt)
! Symmetric square root using only the thin right-singular-vector matrix.
! X2 is consumed by LAPACK. X5 already contains the analyzed mean weights.
! lsymsqrt is retained for compatibility: the invalid one-sided option is
! no longer used. The saved rotation is shared across serial local analyses.
   use m_mean_preserving_rotation
   integer, intent(in) :: nrobs,nrens,nrmin,mode
   real, intent(inout) :: X2(nrmin,nrens),X5(nrens,nrens)
   logical, intent(in) :: lrandrot,lupdate_randrot,lsymsqrt
   real, save, allocatable :: rot(:,:)
   real, allocatable :: sig(:),VT(:,:),scaledVT(:,:),T(:,:),Trot(:,:),work(:)
   real dummyU(1,1),query(1),tol
   integer i,r,ierr,lwork

   if (mode /= 21 .and. mode /= 22 .and. mode /= 23) error stop 'X5sqrt: invalid mode'
   if (nrobs < 1) error stop 'X5sqrt: no observations'
   if (.not.lsymsqrt) print "(a)","X5sqrt: one-sided square root disabled"
   if (lrandrot) then
      if (lupdate_randrot) then
         if (allocated(rot)) deallocate(rot)
         allocate(rot(nrens,nrens))
         call mean_preserving_rotation(rot,nrens)
      elseif (.not.allocated(rot)) then
         error stop 'X5sqrt: initialize the random rotation on the first call'
      elseif (size(rot,1) /= nrens) then
         error stop 'X5sqrt: ensemble size changed; regenerate the random rotation'
      endif
   endif

   r=min(nrmin,nrens)
   allocate(sig(r),VT(r,nrens),scaledVT(r,nrens),T(nrens,nrens))
   call dgesvd('N','S',nrmin,nrens,X2,nrmin,sig,dummyU,1,VT,r,query,-1,ierr)
   if (ierr /= 0) error stop 'X5sqrt: workspace query failed'
   lwork=max(1,ceiling(query(1)))
   allocate(work(lwork))
   call dgesvd('N','S',nrmin,nrens,X2,nrmin,sig,dummyU,1,VT,r,work,lwork,ierr)
   if (ierr /= 0) error stop 'X5sqrt: SVD failed'

   tol=100.0*epsilon(1.0)*real(max(nrmin,nrens))
   if (any(sig > 1.0+tol)) error stop 'X5sqrt: materially negative posterior covariance'
   do i=1,r
      scaledVT(i,:)=(sqrt(max(0.0,1.0-sig(i)**2))-1.0)*VT(i,:)
   enddo
   call dgemm('T','N',nrens,nrens,r,1.0,VT,r,scaledVT,r,0.0,T,nrens)
   do i=1,nrens
      T(i,i)=T(i,i)+1.0
   enddo

! Left centering is equivalent to application to centered state anomalies.
! The symmetric root and mean-preserving rotation also preserve row sums.
   if (lrandrot) then
      allocate(Trot(nrens,nrens))
      call dgemm('N','N',nrens,nrens,nrens,1.0,T,nrens,rot,nrens,0.0,Trot,nrens)
      call move_alloc(Trot,T)
   endif
   do i=1,nrens
      X5(:,i)=X5(:,i)+T(:,i)-sum(T(:,i))/real(nrens)
   enddo
end subroutine



subroutine dumpX3(X3,S,nrobs,nrens)
   implicit none
   integer, intent(in) :: nrens
   integer, intent(in) :: nrobs
   real,    intent(in) :: X3(nrens,nrens)
   real,    intent(in) :: S(nrobs,nrens)
   character(len=2) :: tag2

   tag2(1:2)='X3'
   open(10,file='X5.uf',form='unformatted')
      write(10)tag2,nrens,nrobs,X3,S
   close(10)

end subroutine



subroutine dumpX5(X5,nrens)
   implicit none
   integer, intent(in) :: nrens
   real,    intent(in) :: X5(nrens,nrens)
   integer j
   character(len=2) :: tag2

   tag2(1:2)='X5'
   open(10,file='X5.uf',form='unformatted')
      write(10)tag2,nrens,X5
   close(10)

   open(10,file='X5col.dat')
      do j=1,nrens
         write(10,'(i5,f10.4)')j,sum(X5(:,j))
      enddo
   close(10)

   open(10,file='X5row.dat')
      do j=1,nrens
         write(10,'(i5,f10.4)')j,sum(X5(j,:))/real(nrens)
       enddo
   close(10)
end subroutine



subroutine lowrankCinv(S,R,nrobs,nrens,nrmin,W,eig,truncation)
   implicit none
   integer, intent(in)  :: nrobs
   integer, intent(in)  :: nrens
   integer, intent(in)  :: nrmin
   real,    intent(in)  :: S(nrobs,nrens)
   real,    intent(in)  :: R(nrobs,nrobs)
   real,    intent(out) :: W(nrobs,nrmin)
   real,    intent(out) :: eig(nrmin)
   real,    intent(in)  :: truncation

   real U0(nrobs,nrmin),sig0(nrmin)
   real B(nrmin,nrmin),Z(nrmin,nrmin)
   integer i,j

! Compute SVD of S=HA`  ->  U0, sig0
   call  svdS(S,nrobs,nrens,nrmin,U0,sig0,truncation)

! Compute B=sig0^{-1} U0^T R U0 sig0^{-1}
   call lowrankCee(B,nrmin,nrobs,nrens,R,U0,sig0)

! Compute eigenvalue decomposition  of B(nrmin,nrmin)
   call eigC(B,nrmin,Z,eig)
   if (minval(eig) < -100.0*epsilon(1.0)*real(nrmin)*max(1.0,maxval(abs(eig)))) &
      error stop "lowrankCinv: non-positive-semidefinite covariance"
   eig=max(eig,0.0)

!   print *,'eig:',nrmin
!   print '(6g11.3)',eig

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Compute inverse diagonal of (I+Lamda)
   do i=1,nrmin
      eig(i)=1.0/(1.0+eig(i))
   enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! W = U0 * sig0^{-1} * Z
   do j=1,nrmin
   do i=1,nrmin
      Z(i,j)=sig0(i)*Z(i,j)
   enddo
   enddo

   call dgemm('n','n',nrobs,nrmin,nrmin, 1.0,U0,nrobs, Z,nrmin, 0.0,W,nrobs)

end subroutine




subroutine lowrankCee(B,nrmin,nrobs,nrens,R,U0,sig0)
implicit none
integer, intent(in) :: nrmin
integer, intent(in) :: nrobs
integer, intent(in) :: nrens
real, intent(inout) :: B(nrmin,nrmin)
real, intent(in)    :: R(nrobs,nrobs)
real, intent(in)    :: U0(nrobs,nrmin)
real, intent(in)    :: sig0(nrmin)
real X0(nrmin,nrobs)
integer  i,j

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Compute B=sig0^{-1} U0^T R U0 sig0^{-1}

! X0= U0^T R
   call dgemm('t','n',nrmin,nrobs,nrobs, 1.0,U0,nrobs, R,nrobs, 0.0,X0,nrmin)

! B= X0 U0
   call dgemm('n','n',nrmin,nrmin,nrobs, 1.0,X0,nrmin, U0,nrobs, 0.0,B,nrmin)

   do j=1,nrmin
   do i=1,nrmin
      B(i,j)=sig0(i)*B(i,j)
   enddo
   enddo

   do j=1,nrmin
   do i=1,nrmin
      B(i,j)=sig0(j)*B(i,j)
   enddo
   enddo

   B=real(nrens-1)*B

end subroutine


subroutine svdS(S,nrobs,nrens,nrmin,U0,sig0,truncation)
! Inverse singular values of the retained numerical rank of S.
   integer, intent(in) :: nrobs,nrens,nrmin
   real, intent(in) :: S(nrobs,nrens),truncation
   real, intent(out) :: U0(nrobs,nrmin),sig0(nrmin)

   real, allocatable :: S0(:,:),work(:)
   real VT0(1,1),query(1),largest,tol,total,accumulated
   integer ierr,lwork,i

   if (nrmin /= min(nrobs,nrens)) error stop 'svdS: inconsistent dimensions'
   if (.not.(truncation > 0.0 .and. truncation <= 1.0)) error stop 'svdS: invalid truncation'
   allocate(S0(nrobs,nrens))
   S0=S
   call dgesvd('S','N',nrobs,nrens,S0,nrobs,sig0,U0,nrobs,VT0,1,query,-1,ierr)
   if (ierr /= 0) error stop 'svdS: workspace query failed'
   lwork=max(1,ceiling(query(1)))
   allocate(work(lwork))
   call dgesvd('S','N',nrobs,nrens,S0,nrobs,sig0,U0,nrobs,VT0,1,work,lwork,ierr)
   if (ierr /= 0) error stop 'svdS: SVD failed'

   largest=maxval(sig0)
   if (largest == 0.0) return
   tol=epsilon(1.0)*real(max(nrobs,nrens))*largest
   where (sig0 <= tol) sig0=0.0
   total=sum((sig0/largest)**2)
   accumulated=0.0
   do i=1,nrmin
      if (sig0(i) <= tol) then
         sig0(i)=0.0
      elseif (truncation < 1.0 .and. accumulated >= truncation*total) then
         sig0(i)=0.0
      else
         accumulated=accumulated+(sig0(i)/largest)**2
         sig0(i)=1.0/sig0(i)
      endif
   enddo
end subroutine

subroutine exact_diag_inversion(S,D,X5,nrens,nrobs)
! Complete ensemble transformation for unnormalized, whitened S and D:
! X5 = I + (I+S^T*S/(N-1))^{-1} S^T*D/(N-1).
! G is positive definite, so no pseudoinverse or truncation is required.
   integer, intent(in) :: nrens,nrobs
   real, intent(in) :: S(nrobs,nrens),D(nrobs,nrens)
   real, intent(out) :: X5(nrens,nrens)
   real, allocatable :: G(:,:)
   real fac
   integer i,info

   if (nrens < 2) error stop 'exact_diag_inversion: need at least two members'
   allocate(G(nrens,nrens))
   fac=1.0/real(nrens-1)
   call dgemm('T','N',nrens,nrens,nrobs,fac,S,nrobs,S,nrobs,0.0,G,nrens)
   call dgemm('T','N',nrens,nrens,nrobs,fac,S,nrobs,D,nrobs,0.0,X5,nrens)
   do i=1,nrens
      G(i,i)=G(i,i)+1.0
   enddo
   call dposv('U',nrens,nrens,G,nrens,X5,nrens,info)
   if (info /= 0) error stop 'exact_diag_inversion: Cholesky solve failed'
   do i=1,nrens
      X5(i,i)=X5(i,i)+1.0
   enddo
end subroutine

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!1
!!! Inflation stuff

subroutine inflationfactor(X5,nrens,inffac)
   use m_multa
   use m_random2
   implicit none
   integer, intent(in) :: nrens
   real, intent(in) :: X5(nrens,nrens)
   real, intent(out) :: inffac

   integer, parameter :: ndim=300
   real aveverens
   real stdverens
   real :: verens(ndim,nrens)
   real :: std(ndim)
   integer i,j

   call random2(verens,ndim*nrens)


! subtract mean to get ensemble of mean=0.0
   do i=1,ndim
      aveverens=sum(verens(i,1:nrens))/real(nrens)
      do j=1,nrens
         verens(i,j)=verens(i,j)-aveverens
      enddo
   enddo

! compute std dev and scale ensemble so that it has variance=1.0
   do i=1,ndim
      stdverens=0.0
      do j=1,nrens
         stdverens=stdverens+verens(i,j)**2
      enddo
      stdverens=sqrt(stdverens/real(nrens))
      if (stdverens <= tiny(1.0)) error stop "inflationfactor: degenerate reference ensemble"
      do j=1,nrens
         verens(i,j)=verens(i,j)/stdverens
      enddo
   enddo

   call multa(verens, X5, ndim, nrens, ndim)

! subtract mean from verens
   do i=1,ndim
      aveverens=sum(verens(i,1:nrens))/real(nrens)
      do j=1,nrens
         verens(i,j)=verens(i,j)-aveverens
      enddo
   enddo

! compute average variance over all ndim states
   std(:)=0.0
   do j=1,nrens
      do i=1,ndim
         std(i)=std(i)+verens(i,j)**2
      enddo
   enddo
   do i=1,ndim
      std(i)=sqrt(std(i)/real(nrens))
   enddo
   stdverens=sum(std(1:ndim))/real(ndim)

   if (stdverens <= epsilon(1.0)) error stop "inflationfactor: collapsed reference ensemble"
   inffac=1.0/stdverens

end subroutine



subroutine inflationfactor_variance(X5,nrens,inffac)
! Deterministic unit-variance isotropic reference in the centered subspace.
! gamma=||P X5 P||_F^2/(N-1) is the mean variance ratio. Unlike
! inflationfactor(), this targets the mean variance, not the mean std. dev.
   integer, intent(in) :: nrens
   real, intent(in) :: X5(nrens,nrens)
   real, intent(out) :: inffac
   real, allocatable :: T(:,:)
   real gamma
   integer i
   if (nrens < 2) error stop 'inflationfactor_variance: invalid ensemble size'
   allocate(T(nrens,nrens))
   T=X5
   do i=1,nrens
      T(:,i)=T(:,i)-sum(T(:,i))/real(nrens)
   enddo
   do i=1,nrens
      T(i,:)=T(i,:)-sum(T(i,:))/real(nrens)
   enddo
   gamma=sum(T*T)/real(nrens-1)
   if (.not.(gamma > epsilon(1.0)**2)) error stop 'inflationfactor_variance: collapsed transformation'
   inffac=1.0/sqrt(gamma)
end subroutine inflationfactor_variance


subroutine inflateA(ndim,nrens,A,inflation)
   use m_ensmean
   integer, intent(in) :: ndim
   integer, intent(in) :: nrens
   real,    intent(inout) :: A(ndim,nrens)
   real,    intent(in) :: inflation(ndim)

   real ave(ndim)
   integer i,j

   call ensmean(A,ave,ndim,nrens)

   do j=1,nrens
   do i=1,ndim
      A(i,j)=ave(i) + (A(i,j)-ave(i))*inflation(i)
   enddo
   enddo

end subroutine



end module

