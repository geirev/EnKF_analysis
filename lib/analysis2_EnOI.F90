subroutine analysis2_EnOI(A,psi,D,R,S,ndim,nrens,nrobs,verbose)
! EnOI with a static ensemble and unnormalized, centered S.
! Use the same N-1 sample-covariance convention as analysis.
! R is preserved. The legacy 99.9% pseudoinverse truncation is retained.
   use mod_anafunc, only: eigC,eigsign
   implicit none
   integer, intent(in) :: ndim,nrens,nrobs
   real, intent(in) :: A(ndim,nrens),D(nrobs),R(nrobs,nrobs),S(nrobs,nrens)
   real, intent(inout) :: psi(ndim)
   logical, intent(in) :: verbose
   real, allocatable :: C(:,:),Z(:,:),eig(:),work(:),sol(:),weights(:)
   if (storage_size(1.0) /= 64) error stop 'analysis2_EnOI: double precision required by BLAS'
   if (nrens < 2 .or. ndim < 0 .or. nrobs < 0) error stop 'analysis2_EnOI: invalid dimensions'
   if (nrobs == 0 .or. ndim == 0) return
   allocate(C(nrobs,nrobs),Z(nrobs,nrobs),eig(nrobs),work(nrobs),sol(nrobs),weights(nrens))
   C=R
   call dgemm('N','T',nrobs,nrobs,nrens,1.0,S,nrobs,S,nrobs,real(nrens-1),C,nrobs)
   call eigC(C,nrobs,Z,eig)
   call eigsign(eig,nrobs,0.999)
   call dgemv('T',nrobs,nrobs,1.0,Z,nrobs,D,1,0.0,work,1)
   work=work*eig
   call dgemv('N',nrobs,nrobs,1.0,Z,nrobs,work,1,0.0,sol,1)
   call dgemv('T',nrobs,nrens,1.0,S,nrobs,sol,1,0.0,weights,1)
   weights=weights-sum(weights)/real(nrens)
   call dgemv('N',ndim,nrens,1.0,A,ndim,weights,1,1.0,psi,1)
   if (verbose) print '(a)','   analysis2_EnOI: analysis completed'
end subroutine analysis2_EnOI
