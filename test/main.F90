program main
! Test program for EnKF analysis
   use mod_dimensions
   use m_pseudo1D
   use m_fixsample1D
   use m_set_random_seed2
   use m_enkf
   use m_measurements
   use m_ensmean
   use m_ensvar
   use m_obspert
   use m_tecsol
   use m_dumpensemble
   use m_residuals
   implicit none
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Analysis scheme to use
   integer mode_analysis    ! 10: stochastic, exact diagonal/whitened R
                            ! 11: stochastic, full observation-space inversion
                            ! 12: stochastic, projected subspace using sampled R
                            ! 13: stochastic, projected subspace using E
                            ! 21: SQRT, full observation-space inversion
                            ! 22: SQRT, projected subspace using sampled R
                            ! 23: SQRT, projected subspace using E
                            ! 00: SVD whitening of sampled R, then mode 10

! Regression tests are in regression/regression.F90 (deterministic, no sampling dependency).
! With full row rank S and no truncation, modes 12/13 and 22/23 respectively
! give the same results for the common sampled R. Modes 10/11/21 have the
! same analyzed mean for diagonal R when the stochastic perturbations are centered.

! Model for measurements and errors
   integer, parameter :: nrobs=50                 ! Number of measurements
   real               :: obsvar=0.25               ! Measurement variance
   character(len=8  ) :: covmodel='diagonal'       ! diagonal or gaussian
   real               :: rd=40.0                   ! Horizontal correlation of observation errors in Gaussian case
   integer, parameter :: ne=50                     ! scaling size of E used in the analysis scheme R=EE'

! Model ensemble
   integer, parameter :: nrens=100                 ! ensemble size
   real               :: const=4.0                 ! mean of analytical solution
   real               :: rh=40.0                   ! Horizontal correlation of model fields
   real               :: dx=1.0                    ! horizontal grid spacing
   real               :: inivar=1.0                ! Variance of initial ensemble

! Options
   logical            :: lsymsqrt=.true.           ! Compatibility flag; symmetric root always used
   logical            :: lrandrot=.false.          ! Introduce a mean-preserving random rotation in SQRT schemes
   real               :: truncation=0.99           ! SVD truncation in inversion

! Inflation
   integer            :: inflate=0                 ! Inflation(0=off, 1=multiplicative, 2=adaptive, 3=deterministic variance)
   real               :: infmult=1.0               ! Factor for multiplicative inflation (also used to scale adaptive inflation if /=1.0)

! Localization
   integer            :: local=0                   ! Localization (0=off, 1=distance_based (robs), 2=adaptive(obstreshold))
   real               :: robs=110                   ! Influence radius for localization
   real               :: obstreshold=0.3           ! Correlation threshold when adaptive is used

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Cases run
   integer, parameter :: nc=11
   character(len=12) :: cc(1:nc)  =(/ 'truth       ','prior       ','prior       ',&
                                     &'10          ','11          ','12          ','13          ',&
                                     &'21          ','22          ','23          ','00          '/)
   integer :: experiments(1:nc-3)   =(/10,11,12,13,21,22,23,00/)


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   real mem(nx,nrens)      ! Work ensemble
   real mem0(nx,nrens)     ! Initial ensemble
   real E0(nrobs,nrens*ne) ! A common matrix of measurment perts
   real E(nrobs,nrens*ne)  ! measurement pert
   real ana(nx)            ! analytical solution
   real fg(nx)             ! first guess
   real ave(nx,nc)         ! ensemble average
   real var(nx,nc)         ! ensemble variance
   integer obspos(nrobs)   ! Position of data point
   real    obs(nrobs)      ! Observations
   integer i,j,m,ic        ! Counters etc.
   real dobs

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   call set_random_seed2   ! New random seed every time

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! The true solution is a perturbation around the value "const" where the
! perturbation is a smooth pseudo random field drawn from  N(0,1,rh).
   print '(a)','main: sampling random truth'
   call pseudo1D(ana,nx,1,rh,dx,nx)
   ana=ana+const
   ic=1 ! Truth
   ave(:,ic)=ana(:)
   var(:,ic)=0.0
   print '(a)','main: truth ok'
   print *

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! First guess solution is a random perturbation from N(0,1,rh) added to the analytical truth
   print '(a)','main: generating random first guess'
   call pseudo1D(fg,nx,1,rh,dx,nx)
   fg=(fg + ana-const)/sqrt(2.0) +  const
   ic=2 ! first guess
   ave(:,ic)=fg(:)
   var(:,ic)=inivar
   print '(a)','main: first guess ok'
   print *

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Generating the measurements uniformly throughout the domain
   print '(a)','main: generating measurements from truth'
   dobs=real(nx)/real(nrobs)
   do m=1,nrobs
      obspos(m)= nint(real(m-1)*dobs + 0.5*dobs)
   enddo
   call measurements(ana,nx,obs,obspos,nrobs,obsvar,covmodel,rd,dx)
   print '(a)','main: measurements ok'
   print *

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Construct observation perturbations E
   print '(a)','main: sampling measurement pert into E0'
   call obspert(E0,nrens*ne,nrobs,.true.,dx,rd,covmodel,obspos)
! Introduce correct variances
   E0(:,:)=sqrt(obsvar*real(nrens*ne-1)/real(nrens*ne))*E0(:,:)
   print '(a)','main: measurement pert ok'
   print *

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Initial ensemble is a random perturbation from N(0,inivar,rh) added to the analytical truth
   print '(a)','main: Generating initial ensemble'
   call pseudo1D(mem0,nx,nrens,rh,dx,nx)
   call fixsample1D(mem0,nx,nrens)
   do j=1,nrens
      mem0(:,j)=fg(:) + sqrt(inivar*real(nrens-1)/real(nrens))*mem0(:,j)
   enddo
   ic=3 ! Prior (should be equal to fg)
   call ensmean(mem0,ave(1,ic),nx,nrens)
   call ensvar(mem0,ave(1,ic),var(1,ic),nx,nrens)
   print '(a)','main: ensemble ok'
   print *

   do i=1,nc-3
      mode_analysis=experiments(i)
      ic=ic+1
      print '(a)','++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++'
      print '(a,i2,a,i2,tr2,a)','main: calling enkf with mode_analysis=',mode_analysis,' ic=',ic,cc(ic)
      mem=mem0
      E=E0
      call enkf(mem,nx,nrens,obs,obsvar,obspos,nrobs,mode_analysis,&
               &truncation,covmodel,dx,rh,rd,lrandrot,lsymsqrt,&
               &inflate,infmult,local,robs,obstreshold,E,ne)
      call ensmean(mem,ave(1,ic),nx,nrens)
      call ensvar(mem,ave(1,ic),var(1,ic),nx,nrens)
      call dumpensemble(mem,ave,var,nrens,nx,ic,cc,nc)
   enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Dumping the solutions in tecplot format
   call tecsol(ave,var,obs,obspos,nx,nrobs,nc)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Dumping a recidual matrix for the different cases
   call residuals(ave,var,cc,nx,nc)

end program main

