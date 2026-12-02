module fitting
contains

  function polyfit(vx, vy, d)
    implicit none
    integer, intent(in)                   :: d
    integer, parameter                    :: dp = selected_real_kind(15, 307)
    real(dp), dimension(d+1)              :: polyfit
    real(dp), dimension(:), intent(in)    :: vx, vy
   
    real(dp), dimension(:,:), allocatable :: X
    real(dp), dimension(:,:), allocatable :: XT
    real(dp), dimension(:,:), allocatable :: XTX
   
    integer :: i, j
   
    integer     :: n, lda, lwork
    integer :: info
    integer, dimension(:), allocatable :: ipiv
    real(dp), dimension(:), allocatable :: work
   
    n = d+1
    lda = n
    lwork = n
   
    allocate(ipiv(n))
    allocate(work(lwork))
    allocate(XT(n, size(vx)))
    allocate(X(size(vx), n))
    allocate(XTX(n, n))
   
    ! prepare the matrix
    do i = 0, d
       do j = 1, size(vx)
          X(j, i+1) = vx(j)**i
       end do
    end do
   
    XT  = transpose(X)
    XTX = matmul(XT, X)
   
    ! calls to LAPACK subs DGETRF and DGETRI
    call DGETRF(n, n, XTX, lda, ipiv, info)
    if ( info /= 0 ) then
       print *, "problem"
       return
    end if
    call DGETRI(n, XTX, lda, ipiv, work, lwork, info)
    if ( info /= 0 ) then
       print *, "problem"
       return
    end if
    
    polyfit = matmul( matmul(XTX, XT), vy)
    
    deallocate(ipiv)
    deallocate(work)
    deallocate(X)
    deallocate(XT)
    deallocate(XTX)
  
  end function
 
end module

!##################################################################
!##################################################################
!

SUBROUTINE Wavelet_analysis_function4_sonic_short4(nt,datax,Npointmax,Npoint,Fsonic,Nfreq,nv,T1min,T15min,&
           Nscale,N1min,N15min,wavname,&
	!OUTPUT
	wc_xy_1min,wc_xy_15min,variance_xy_wc_1min,variance_xy_wc_15min,variance_xy_15min,log2_scale,log2_periode,Freqxy,cospectre_xy)

	USE precision
	USE :: fitting

  	IMPLICIT NONE

  	INTEGER :: nt,Npointmax,Npoint,Fsonic,Nfreq,nv,Nscale,N1min,N15min
	REAL(stnd_double) :: T1min,T15min
	REAL(stnd_double) :: datax(nt),wc_xy_1min(Nscale,N1min),wc_xy_15min(Nscale,N15min)
	REAL(stnd_double) :: variance_xy_wc_1min(N1min),variance_xy_wc_15min(N15min),variance_xy_15min(N15min)
	REAL(stnd_double) :: log2_scale(Nscale),log2_periode(Nscale)
	REAL(stnd_double) :: Freqxy(Nfreq,N15min),cospectre_xy(Nfreq,N15min)
	CHARACTER (LEN=132) :: wavname
	INTEGER :: wavint

	REAL(stnd_double) :: cdelta,phi0,lambdaF,pi
	INTEGER :: deg,Norig,Pow2,n,ntt
	REAL(stnd_double) :: ds,a0
	REAL(stnd_double), ALLOCATABLE, DIMENSION(:) :: x,y,xnorm,ynorm,time

	REAL(stnd_double), DIMENSION(:), ALLOCATABLE :: log2a,PERIOD,wavscales,COI,wavescale,Inv
	REAL(stnd_double), DIMENSION(:), ALLOCATABLE :: variance_wc_xy_time
    	complex(stnd_double), dimension(:,:), allocatable :: cwtcfs_x,cwtcfs_y,Iwavscales
    	REAL(stnd_double), dimension(:,:), allocatable :: cwtcfs_xy_norm,wc_xy_time
	REAL(stnd_double), DIMENSION(:), ALLOCATABLE :: COI_1min,COI_15min
	REAL(stnd_double), DIMENSION(:), ALLOCATABLE :: nf,cospectrum,expo

	INTEGER :: i,s,it,block_1min,block_15min,nblock2
	REAL(stnd_double) :: dt,param,meanx,meany,stdx,stdy,sumw,ac_freq

	pi=3.141592654

	IF (wavname.eq.'DOG') THEN
    		cdelta=3.541 !dergauss2
    		phi0=0.867 !dergauss2
    		lambdaF=2*pi*1/(2+0.5)**0.5 !dergauss2
    		deg=2
		wavint=2
	ENDIF

	IF  (wavname.eq.'MORLET') THEN
    		cdelta=0.776 !amor
    		phi0=pi**(-1./4.) !amor
    		lambdaF=4*pi*1/(6+(2+6*6)**0.5) !amor
    		deg=6
		wavint=0
	ENDIF


	Norig = Npoint
	Pow2=int(log(Norig*1.)/log(2.))

	ALLOCATE(x(2**Pow2),y(2**Pow2))
	x=datax(1:2**Pow2)
	y=datax(Npointmax+1:Npointmax+2**Pow2)

	! Record original signal length
	Norig = size(x)
	IF (Norig.lt.128) THEN
    		print *,'Norig too small', Norig
	ENDIF

	!n = Norig

	ds = 1./nv
	a0 = (2.0/lambdaF)/(2**ds*Fsonic) !gauss2

	! Create scales
    	!allocate(log2a(Nscale))
       	!log2a = [(ds * i - ds + log(Fsonic*1.)/log(2.),i=1,Nscale)]
    	!deallocate(log2a)

! Find the minimum scale greater than or equal to the MinRegressionScale

!             % determine the cone of influence at finest scale
!             % we will only trust local maxima that terminate inside the cone of
!             % influence at the finest scale
!             conofinfb = round(sigma2*wavscales(1));
!             % beginning and end of cone of influence
!             conofinfb = [conofinfb Norig-conofinfb];
	!NbSc = numoct*nv

	ALLOCATE(cwtcfs_x(2**Pow2,Nscale),cwtcfs_y(2**Pow2,Nscale))
	ALLOCATE(PERIOD(Nscale),wavscales(Nscale),COI(2**Pow2),Inv(Nscale))
	ALLOCATE(Iwavscales(2**Pow2,Nscale),cwtcfs_xy_norm(2**Pow2,Nscale))

	dt=1./Fsonic
	param=-1.

! function of Torrence and Compo
	CALL wavelet(Norig,x,dt,wavint,param,a0,ds,Nscale,2**Pow2,cwtcfs_x,wavscales,PERIOD,COI)

	CALL wavelet(Norig,y,dt,wavint,param,a0,ds,Nscale,2**Pow2,cwtcfs_y,wavscales,PERIOD,COI)

	log2_scale=log(wavscales)/log(2.)
	log2_periode=log(PERIOD)/log(2.)

	!ALLOCATE(time(Norig))
	!time=0.
	!DO i=2,Norig
    	!!time = [(0:1:Norig-1)/Fsonic] !in second
    	!	time(i) = time(i-1)+1./Fsonic !in second
	!ENDDO

    	Inv = 1.0 / wavscales
    	!Iwavscales = transpose(repeat(Inv, Norig, 1))
	DO i=1,2**Pow2
		Iwavscales(i,1:Nscale)=Inv(1:Nscale)
	ENDDO

    	cwtcfs_xy_norm = real(cwtcfs_x * conjg(cwtcfs_y)) * Iwavscales

	DEALLOCATE(Inv,Iwavscales)
	ALLOCATE(variance_wc_xy_time(2**Pow2),wc_xy_time(2**Pow2,Nscale))
	ALLOCATE(COI_1min(N1min),COI_15min(N15min))

    	variance_wc_xy_time = ds / (cdelta * Fsonic) * sum(cwtcfs_xy_norm, dim=2)
    	wc_xy_time = ds / (1.0 * cdelta * Fsonic) * cwtcfs_xy_norm

	DEALLOCATE(cwtcfs_x,cwtcfs_y)
	DEALLOCATE(PERIOD)
	DEALLOCATE(cwtcfs_xy_norm)

    	block_1min = Fsonic * T1min ! average every nblock values (1 min)

    	wc_xy_1min = 0.0
    	variance_xy_wc_1min = 0.0
    	do i = 1, N1min
        	variance_xy_wc_1min(i) = sum(variance_wc_xy_time(block_1min*(i-1)+1:block_1min*i)) / block_1min
        	COI_1min(i) = sum(COI(block_1min*(i-1)+1:block_1min*i)) / block_1min
        	do s = 1, Nscale
            		wc_xy_1min(s, i) = sum(wc_xy_time(block_1min*(i-1)+1:block_1min*i,s)) / block_1min
        	end do
    	end do
    	block_15min = Fsonic * T15min

    	variance_xy_wc_15min = 0.0
    	wc_xy_15min = 0.0
    	do i = 1, N15min
        	variance_xy_wc_15min(i) = sum(variance_wc_xy_time(block_15min*(i-1)+1:block_15min*i)) / block_15min
        	COI_15min(i) = sum(COI(block_15min*(i-1)+1:block_15min*i)) / block_15min
        	do s = 1, Nscale
            	wc_xy_15min(s, i) = sum(wc_xy_time(block_15min*(i-1)+1:block_15min*i,s)) / block_15min
        	end do
    	end do

	DEALLOCATE(variance_wc_xy_time,wc_xy_time)
	DEALLOCATE(COI_1min,COI_15min)
	DEALLOCATE(COI)

	ALLOCATE(time(2**Pow2),xnorm(2**Pow2),ynorm(2**Pow2))

	deg=6
	ALLOCATE(expo(deg+1))
	time(1)=0.
	DO it=2,2**Pow2
		time(it)=time(it-1)+1.
	ENDDO

	expo=polyfit(time,x,deg);
	DO it=1,deg+1
		x=x-expo(it)*time**(it-1)
	ENDDO
	expo=polyfit(time,y,deg);
	DO it=1,deg+1
		y=y-expo(it)*time**(it-1)
	ENDDO


    	variance_xy_15min = 0.0
    	nblock2 = Fsonic * T15min
    	do i = 1, N15min
		meanx=sum(x(nblock2*(i-1)+1:nblock2*i))/nblock2
		meany=sum(y(nblock2*(i-1)+1:nblock2*i))/nblock2
        	variance_xy_15min(i) = sum((x(nblock2*(i-1)+1:nblock2*i) - meanx) * (y(nblock2*(i-1)+1:nblock2*i) - meany))/nblock2
    	end do

	ntt=int(T15min*Fsonic)
	ALLOCATE(nf(ntt/2))
	ALLOCATE(cospectrum(ntt/2 + 1))
    	Freqxy = 0.0
    	cospectre_xy = 0.0
	DO i = 1, ntt/2
        	nf(i) = dble(i) * Fsonic / dble(ntt)
    	ENDDO

    	do it = 1, N15min
		meanx=sum(x((it-1)*ntt+1:it*ntt))/ntt
		stdx=sqrt(sum(x((it-1)*ntt+1:it*ntt)**2)/ntt-meanx**2)
        	xnorm = (x((it-1)*ntt+1:it*ntt) - meanx) / stdx

		meany=sum(y((it-1)*ntt+1:it*ntt))/ntt
		stdy=sqrt(sum(y((it-1)*ntt+1:it*ntt)**2)/ntt-meany**2)
        	ynorm = (y((it-1)*ntt+1:it*ntt) - meany) / stdy

		! calculate fourier transform of variables
		CALL FourierTransform(xnorm, ntt, 1)
		CALL FourierTransform(ynorm, ntt, 1)

		sumw=1.
		ac_freq=1.*Fsonic
		CALL OneSidedPowerSpectrum(xnorm, ynorm, ac_freq, sumw, cospectrum, ntt)
		CALL LisseSpectre(nf(2:ntt/2+1), cospectrum(2:ntt/2+1), Freqxy(:,it), cospectre_xy(:,it), ntt/2, Nfreq)
		cospectre_xy(:,it) = cospectre_xy(:,it)*stdx*stdy
     	end do

	DEALLOCATE(time,xnorm,ynorm)
	DEALLOCATE(nf,cospectrum)
        
        
  	RETURN
END SUBROUTINE Wavelet_analysis_function4_sonic_short4

