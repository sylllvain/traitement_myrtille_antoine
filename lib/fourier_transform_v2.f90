!***************************************************************************
! spectral_analysis.f90
! ---------------------
	MODULE precision

  	INTEGER, PARAMETER          :: stnd_double = SELECTED_REAL_KIND(6,37) ! simple precision
  	!INTEGER, PARAMETER          :: stnd_double = SELECTED_REAL_KIND(15,307) ! double precision, modif sylvain 06/12/2023

	END MODULE precision
!***************************************************************************
! fourier_transform.f90
! ---------------------
! Copyright (C) 2007-2011, Eco2s team, Gerardo Fratini
! Copyright (C) 2011-2019, LI-COR Biosciences, Inc.  All Rights Reserved.
! Author: Gerardo Fratini
!
! This file is part of EddyPro®.
!
! NON-COMMERCIAL RESEARCH PURPOSES ONLY - EDDYPRO® is licensed for 
! non-commercial academic and government research purposes only, 
! as provided in the EDDYPRO® End User License Agreement. 
! EDDYPRO® may only be used as provided in the End User License Agreement
! and may not be used or accessed for any commercial purposes.
! You may view a copy of the End User License Agreement in the file
! EULA_NON_COMMERCIAL.rtf.
!
! Commercial companies that are LI-COR flux system customers 
! are encouraged to contact LI-COR directly for our commercial 
! EDDYPRO® End User License Agreement.
!
! EDDYPRO® contains Open Source Components (as defined in the 
! End User License Agreement). The licenses and/or notices for the 
! Open Source Components can be found in the file LIBRARIES-ENGINE.txt.
!
! EddyPro® is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!
!***************************************************************************
!
! \brief       Provides a driver to rfftf. Fourier-transform the in/out array "xx".
! \author      Gerardo Fratini
! \note
! \sa
! \bug
! \deprecated
! \test
! \todo
!***************************************************************************
subroutine FourierTransform(xx, N, M)
    use precision
    implicit none
    !> in/out variables
    integer, intent(in) :: N
    integer, intent(in) :: M
    real(stnd_double), intent(inout) :: xx(N, M)
    !> local variables
    integer :: i
    real :: xxx(N)
    real :: wsave(N*2 + 15)

    !write(*, '(a)', advance = 'no') '   FFT-ing..'
    call rffti(N, wsave)
    do i = 1, M
        !> data in 1D vector
        xxx(:) = sngl(xx(:, i))
        !> fast fourier transform
        call rfftf(N, xxx, wsave)
        !> replace time data with spectral data
        xx(:, i) = dble(xxx(:))
    end do
    !write(*,'(a)') ' Done.'
end subroutine FourierTransform

!***************************************************************************
!
! \brief       Calculate cospectral densities, starting from un-normalised Fourier \n
!              coefficients, as calculated by rfftf.
! \author      Gerardo Fratini
! \note
! \sa
! \bug
! \deprecated
! \test
! \todo
!***************************************************************************
subroutine AllCospectra(Set, sumw, ac_freq, Spectrum, Cospectrum, N, M)
    use precision
    implicit none
    !> in/out variables
    integer, intent(in) :: N
    integer, intent(in) :: M
    real(stnd_double), intent(in) :: sumw
    real(stnd_double), intent(in) :: ac_freq
    real(stnd_double), intent(in) :: Set(N, M)
    real(stnd_double), intent(out) :: Spectrum(N/2 + 1,M)
    real(stnd_double), intent(out) :: Cospectrum(N/2 + 1,M)
    !> local variables
    integer :: j
    real(stnd_double) :: xx(N)
    real(stnd_double) :: yy(N)

    !write(*, '(a)', advance = 'no') '   Cospectral densities..'

    !> spectra
    do j = 1, M
            xx(1:N) = Set(1:N, j)
            call OneSidedPowerSpectrum(xx, xx, ac_freq, sumw, Spectrum(:,j), N)
    end do

    !> Cospectra
    do j = 2, M
            xx(1:N) = Set(1:N, 1)
            yy(1:N) = Set(1:N, j)
            call OneSidedPowerSpectrum(xx, yy, ac_freq, sumw, Cospectrum(:,j), N)
    end do
    !write(*,'(a)') ' Done.'
end subroutine AllCospectra

!***************************************************************************
!
! \brief       Calculate power (co)spectra from normalised Fourier coefficients \n
!              (Co)spectra are intended as one-sided, i.e. the negative frequency range \n
!              is folded into the positive thus spectral densities for 1 < f < +inf \n
!              are multiplied by 2 to account for the respective negative frequencies. \n
!              Normalization is done first with the "window squared and summed", \n
!              as defined in Numerical Recipes in C/Fortran \n
!              eq. 13.4.11. This equals N**2 if no tapering is applied. \n
!              Further normalization is done with "df", such that: \n
!              int_fmin^fmax{S(f)df} = 1.
!              "df" is given by df = (fmin-fmax) / (N/2) ca. = AcFreq/Ns
! \author      Gerardo Fratini
! \note
! \sa
! \bug
! \deprecated
! \test
! \todo
!***************************************************************************
subroutine OneSidedPowerSpectrum(xx, yy, ac_freq, sumw, co, N)
    use precision
    implicit none
    !> in/out variables
    integer, intent(in) :: N
    real(stnd_double), intent(in) :: ac_freq
    real(stnd_double), intent(in) :: xx(N)
    real(stnd_double), intent(in) :: yy(N)
    real(stnd_double), intent(in) :: sumw
    real(stnd_double), intent(out) :: co(N/2+1)
    !> local variables
    integer :: i = 0

    !> Cospectral densities
	!> In general: Co(a,b)=(Re(fft(a))*Re(fft(b))+Im(fft(a))*Im(fft(b))
    co(1) = xx(1) * yy(1)
    do i = 2, N - 2, 2
        !co(i/2 + 1) = 2d0 * (xx(i) * yy(i) + xx(i + 1) * yy(i + 1))
        co(i/2 + 1) = (xx(i) * yy(i) + xx(i + 1) * yy(i + 1))
    end do
    co(N/2 + 1) = xx(N) * yy(N)
    !co(:) = co(:) * (dble(N)/ac_freq) / sumw
    !co(:) = co(:) / (dble(N)*2d0*3.141592654*ac_freq) / sumw !matlab spectrum
    co(:) = 2d0*co(:) / (dble(N)*ac_freq) / sumw
end subroutine OneSidedPowerSpectrum

subroutine OneSidedPowerSpectrum2(xx, yy, ac_freq, sumw, co, N)
    use precision
    implicit none
    !> in/out variables
    integer, intent(in) :: N
    real(stnd_double), intent(in) :: ac_freq
    real(stnd_double), intent(in) :: xx(N)
    real(stnd_double), intent(in) :: yy(N)
    real(stnd_double), intent(in) :: sumw
    real(stnd_double), intent(out) :: co(N/2+1)
    !> local variables
    integer :: i = 0

    !> Cospectral densities
	!> In general: Co(a,b)=(Re(fft(a))*Re(fft(b))+Im(fft(a))*Im(fft(b))
    co(1) = xx(1) * yy(1)
    do i = 2, N - 2, 2
        co(i/2 + 1) = (xx(i) * yy(i) + xx(i + 1) * yy(i + 1))
    end do
    co(N/2 + 1) = xx(N) * yy(N)
    !co(:) = co(:) * (dble(N)/ac_freq) / sumw
end subroutine OneSidedPowerSpectrum2

!***************************************************************************
!
! \brief       Normalize calculated (co)spectra with the relevant (co)variance
! \author      Gerardo Fratini
! \note
! \sa
! \bug
! \deprecated
! \test
! \todo
!***************************************************************************
subroutine NormalizeCoSpectra(Spectrum, Cospectrum, Stats_cov, N, M)
    use precision
    implicit none
    !> in/out variables
    integer, intent(in) :: N, M
    real(stnd_double), intent(in) :: Stats_Cov(M,M)
    real(stnd_double), intent(out) :: Spectrum(N/2 + 1,M)
    real(stnd_double), intent(out) :: Cospectrum(N/2 + 1,M)
    !> local variables
    integer :: j

    do j = 1, M
        if (Stats_Cov(j,j) /= 0d0)  &
            Spectrum(1:N/2 + 1,j) = Spectrum(1:N/2 + 1,j) / Stats_Cov(j,j)
    end do

    !do j = w_u, w_gas4
    !if (DoCospectrum(j) .and. Stats%Cov(w, j) /= 0d0 .and. Stats%Cov(w, j) /= error) &
    !    Cospectrum(1:N/2 + 1)%of(j) = Cospectrum(1:N/2 + 1)%of(j) / Stats%Cov(w, j)
    !end do
end subroutine NormalizeCoSpectra

!***************************************************************************
!
! \brief       Calculates covariance matrix of given array, ignoring \n
!              provided error code
! \author      Gerardo Fratini
! \note
! \sa
! \bug
! \deprecated
! \test
! \todo
!***************************************************************************
subroutine CovarianceMatrixNoError(Set, nrow, ncol, Cov)
    use precision
    implicit none
    !> in/out variables
    integer, intent(in) :: nrow, ncol
    real(stnd_double), intent(in) :: Set(nrow, ncol)
    real(stnd_double), intent(out) :: Cov(ncol, ncol)
    !> local variables
    integer :: i = 0
    integer :: j = 0
    integer :: k = 0
    integer :: Nact = 0
    real(stnd_double) :: sumi
    real(stnd_double) :: sumj

    do i = 1, ncol
        do j = 1, ncol
            sumi = 0d0
            sumj = 0d0
            Cov(i, j) = 0d0
            Nact = 0
            do k = 1, nrow
                    Nact = Nact + 1
                    Cov(i, j) = Cov(i, j) + Set(k, i) * Set(k, j)
                    sumi = sumi + Set(k, i)
                    sumj = sumj + Set(k, j)
            end do
            if (Nact /= 0) then
                sumi = sumi / dble(Nact)
                sumj = sumj / dble(Nact)
                Cov(i, j) = Cov(i, j) / dble(Nact)
                Cov(i, j) = Cov(i, j) - sumi * sumj
            else
                Cov(i, j) = -999.
            end if
        end do
    end do
end subroutine CovarianceMatrixNoError

!***************************************************************************
!***************************************************************************

    subroutine LisseSpectre(F, S, FL, SL, N, NL)

    use precision
    implicit none

        ! Declare variables
        integer, intent(in) :: NL, N
        real(stnd_double), intent(in) :: F(N), S(N)
        real(stnd_double), intent(out) :: FL(NL), SL(NL)
        integer, allocatable, dimension(:) :: Bloc
        integer :: M, MinBlock, i, j, LHL, LHH, Q, index, ii
        real :: DIB, RIB, RLJ, FF

        ! Initialize variables
        M = size(S) - 1
        MinBlock = 1

	Allocate(Bloc(NL))

        ! Initialize Bloc array
        Bloc(1) = MinBlock

        ! Fill Bloc array
        do i = 2, NL
            DIB = (log(real(M)) - log(real(Bloc(i-1)))) / (NL - i + 1)
            RIB = Bloc(i-1) * exp(DIB)
            Bloc(i) = nint(RIB)
            if (Bloc(i) - Bloc(i-1) < MinBlock) then
                Bloc(i) = Bloc(i-1) + MinBlock
            end if
        end do

        ! Construct frequencies
        FF = maxval(F) / M
        do i = 1, NL
            RLJ = 0.0
            if (i > 1) then
                LHL = Bloc(i-1) + 1
            else
                LHL = 1
            end if
            LHH = Bloc(i)
            do j = LHL, LHH
                RLJ = RLJ + j
            end do
            if (i > 1) then
                Q = Bloc(i) - Bloc(i-1)
            else
                Q = MinBlock
            end if
            FL(i) = FF * RLJ / Q
        end do

        ! Finalize Bloc array
        do ii = 2, NL
	    i = NL - ii + 2
            Bloc(i) = Bloc(i) - Bloc(i-1)
        end do
        !print *,'sum Bloc',SUM(Bloc)

        ! Smoothing
        index = 1
        do i = 1, NL
            SL(i) = 0.0
            do j = 1, Bloc(i)
                SL(i) = SL(i) + S(index)
                index = index + 1
            end do
            SL(i) = SL(i) / Bloc(i)
        end do

	Deallocate(Bloc)

    end subroutine LisseSpectre
!***************************************************************************
 function fftshift_c8(x)
    use precision
    implicit none
    complex(stnd_double), dimension(:,:), allocatable :: fftshift_c8
    complex(stnd_double), dimension(:,:), intent(in) :: x

    fftshift_c8 = cshift(x, shift = -floor(0.5d0*size(x)), DIM=2)
    return
  end function fftshift_c8
!***************************************************************************
subroutine FourierTransform2D(xx, L, M, a, b)
    use precision
    implicit none
    !> in/out variables
    integer, intent(in) :: L
    integer, intent(in) :: M
    real(stnd_double), intent(inout) :: xx(L, M)
    real(stnd_double), intent(out) :: a(L, M),b(L, M)
    !> local variables
    real :: xxx(L,M)
    real, allocatable :: wsave(:),work(:)
    integer :: lensav,lenwrk,ier,i,j,p

    lensav=L + 3*M + INT(LOG(REAL(L))) + INT(LOG(REAL(M))) + 30.
    lenwrk=(L+1)*M
    allocate(wsave(lensav),work(lenwrk))

    call rfft2i(L,M,wsave,lensav,ier)

    xxx = sngl(xx)

    !> 2D fast fourier transform
    call rfft2f (L, L, M, xxx, wsave, lensav, work, lenwrk, ier )

    !> replace time data with spectral data
     xx = dble(xxx)*L*M

     !CALL r4mat_print_some ( L, M, xx, 1, 1, L, M, 'complex' )

     a=0.
     b=0.

     !print *,'INT(M/2)-1',INT(M/2)-1
     a(1,1)=xx(1,1)
     p=2

     IF (MOD(L,2).EQ.0) THEN
     	DO j=2,INT(M/2)
		a(1,j)=xx(1,p)
		b(1,j)=xx(1,p+1)
		p=p+2
     	ENDDO
     	a(1,INT(M/2)+1)=xx(1,p)
     ELSE
     	DO j=2,INT(M/2)+1
		a(1,j)=xx(1,p)
		b(1,j)=xx(1,p+1)
		p=p+2
     	ENDDO
     ENDIF

     p=2
     IF (MOD(L,2).EQ.0) THEN
     	DO i=2,INT(L/2)
     	DO j=1,M
		a(i,j)=xx(p,j)
		b(i,j)=xx(p+1,j)
     	ENDDO
	p=p+2
     	ENDDO
     ELSE
     	DO i=2,INT(L/2)+1
     	DO j=1,M
		a(i,j)=xx(p,j)
		b(i,j)=xx(p+1,j)
     	ENDDO
	p=p+2
     	ENDDO
     ENDIF

     IF (MOD(L,2).EQ.0) THEN
     	a(INT(L/2)+1,1)=xx(L,1)
     	p=2
     	DO j=2,INT(M/2)
		a(INT(L/2)+1,j)=xx(L,p)
		b(INT(L/2)+1,j)=xx(L,p+1)
		p=p+2
     	ENDDO
     	a(INT(L/2)+1,INT(M/2)+1)=xx(L,p)
     ENDIF

     !conjugate
     IF (MOD(M,2).EQ.0) THEN
     	DO j=M,INT(M/2),-1
 		a(1,j)=a(1,M-j+2)
		b(1,j)=-b(1,M-j+2)
     	ENDDO
     ELSE
     	DO j=M,INT(M/2)+1,-1
 		a(1,j)=a(1,M-j+2)
		b(1,j)=-b(1,M-j+2)
     	ENDDO
     ENDIF

     IF (MOD(L,2).EQ.0) THEN
     	DO j=M,2,-1
     	DO i=L,INT(L/2)+1,-1
 		a(i,j)=a(L-i+2,M-j+2)
		b(i,j)=-b(L-i+2,M-j+2)
     	ENDDO
     	ENDDO

     	DO i=L,INT(L/2),-1
 		a(i,1)=a(L-i+2,1)
		b(i,1)=-b(L-i+2,1)
     	ENDDO
     ELSE
     	DO j=M,2,-1
     	DO i=L,INT(L/2)+2,-1
 		a(i,j)=a(L-i+2,M-j+2)
		b(i,j)=-b(L-i+2,M-j+2)
     	ENDDO
     	ENDDO

     	DO i=L,INT(L/2)+1,-1
 		a(i,1)=a(L-i+2,1)
		b(i,1)=-b(L-i+2,1)
    	ENDDO
     ENDIF

    deallocate(wsave,work)
end subroutine FourierTransform2D
!***************************************************************************

    subroutine raPsd2d_SD2_uw(nx,ny,w,t,MM,dr,r,zr,wt)

    use precision

    implicit none

        ! Declare variables
        integer, intent(in) :: nx,ny
        real(stnd_double), intent(in) :: w(nx,ny),t(nx,ny)
        integer, intent(in) :: MM
        real(stnd_double), intent(out) :: zr(MM), r(MM), dr, wt(nx,ny)
	complex, allocatable :: wc(:,:),tc(:,:),wc_shift(:,:),tc_shift(:,:)
	real, allocatable :: wt_shift(:,:),Rw(:,:),Iw(:,:),Rt(:,:),It(:,:)
        integer :: dimDiff, dimMax, halfDim

	ALLOCATE(Rw(nx,ny),Iw(nx,ny),Rt(nx,ny),It(nx,ny),wc(nx,ny),tc(nx,ny),wc_shift(nx,ny),tc_shift(nx,ny))
        allocate(wt_shift(nx, ny))

        ! calculate fourier transform of variables
	CALL FourierTransform2D(w, nx, ny, Rw, Iw)
	CALL FourierTransform2D(t, nx, ny, Rt, It)

	! Pour Moyenne sur Ky

     	wc=CMPLX(Rw,Iw)
     	tc=CMPLX(Rt,It)

        !wt = real(conjg(wc) * tc) / (nx * ny) ! Normalize
        wt = real(conjg(tc) * wc)

	! Moyenne radiale

     	Rw=cshift(cshift(Rw,SHIFT=(-INT(nx/2)),DIM=1),SHIFT=(-INT(ny/2)),DIM=2)
     	Iw=cshift(cshift(Iw,SHIFT=(-INT(nx/2)),DIM=1),SHIFT=(-INT(ny/2)),DIM=2)
     	wc_shift=CMPLX(Rw,Iw)

     	Rt=cshift(cshift(Rt,SHIFT=(-INT(nx/2)),DIM=1),SHIFT=(-INT(ny/2)),DIM=2)
     	It=cshift(cshift(It,SHIFT=(-INT(nx/2)),DIM=1),SHIFT=(-INT(ny/2)),DIM=2)
     	tc_shift=CMPLX(Rt,It)

        wt_shift = real(conjg(wc_shift) * tc_shift) / (nx * ny) ! Normalize

	if (nx.ne.ny) then
		print *,'Error nx should be equal to ny',nx,ny
	endif

        halfDim = INT(nx / 2) + 1 ! Only consider one half of spectrum (due to symmetry)
        dr = 1.0 / (MM - 1)
        call radialavg(nx,ny,wt_shift,MM,zr,r)


	deallocate(Rw,Iw,Rt,It)

	DEALLOCATE(wc,tc,wc_shift,tc_shift,wt_shift)

    end subroutine raPsd2d_SD2_uw
!***************************************************************************
    subroutine radialavg(nx, ny, z, m, Zr, R)
        integer, intent(in) :: nx,ny,m
        real, intent(in) :: z(nx,ny)
        real, intent(out) :: Zr(m), R(m)
        integer :: N, j, nn
        real :: dr, rbins(m + 1)
        real, allocatable :: X(:,:), Y(:,:), rr(:,:)
        logical, allocatable :: bins(:,:), nans(:,:)

        N = size(z, 1)
        allocate(X(N, N), Y(N, N))
        call meshgrid(-1.0, 1.0, N, X, Y)
        allocate(rr(N, N))
        rr = sqrt(X**2 + Y**2)

        dr = 1.0 / (m - 1)
        rbins = [(i * dr - dr / 2, i = 0, m)]
        R = (rbins(1:m) + rbins(2:m + 1)) / 2
        Zr = 0.0
        allocate(nans(N, N))
        nans = .not. isnan(z)

        ! loop over the bins, except the final (r=1) position
        do j = 1, m - 1
            bins = (rr >= rbins(j) .and. rr < rbins(j + 1))
            bins = bins .and. nans
            nn = count(bins)
            if (nn /= 0) then
                Zr(j) = sum(z, mask = bins) / nn
            else
                Zr(j) = NaN
            end if
        end do

        ! special case the last bin location to not average Z values for
        ! radial distances in the corners, beyond R=1
        bins = rr >= rbins(m) .and. rr <= 1
        bins = bins .and. nans
        nn = count(bins)
        if (n /= 0) then
            Zr(m) = sum(z, mask = bins) / nn
        else
            Zr(m) = NaN
        end if
	deallocate(X,Y,rr,nans)
    end subroutine radialavg

    ! Helper function to create a meshgrid similar to MATLAB's meshgrid
    subroutine meshgrid(xstart, xend, n, X, Y)
        real, intent(in) :: xstart, xend
        integer, intent(in) :: n
        real, intent(out) :: X(n,n), Y(n,n)
        integer :: i, j
        real :: step

        step = (xend - xstart) / (n - 1)
        do j = 1, n
            do i = 1, n
                X(i, j) = xstart + (i - 1) * step
                Y(i, j) = xstart + (j - 1) * step
            end do
        end do
    end subroutine meshgrid
!***************************************************************************

    subroutine cospectrum(nx,ny,nz,nx2,ny2,dx,w_ini,t_ini,MM,krad,spectre_rad_uw,kmoy,spectre_moy_uw)

    use precision

    implicit none

        integer, intent(in) :: nx,ny,nz,nx2,ny2,MM

	INTEGER :: k,f
	REAL(stnd_double), intent(in) :: w_ini(nx,ny,nz),t_ini(nx,ny,nz)
	REAL(stnd_double), intent(inout) :: krad(MM,nz),spectre_rad_uw(MM,nz)
	REAL(stnd_double), intent(inout) :: kmoy(nx2,nz),spectre_moy_uw(nx2,nz)
	REAL(stnd_double) :: meanw,stdw,meant,stdt
	REAL(stnd_double), ALLOCATABLE, DIMENSION (:,:) :: w,t,wt
	REAL(stnd_double), ALLOCATABLE, DIMENSION (:) :: r,zr,bb
	REAL :: dx,dr,dk,aa
	REAL, PARAMETER :: pi=3.141592654

	ALLOCATE(w(nx,ny),t(nx,ny))
	ALLOCATE(r(MM),zr(MM),wt(nx,ny))
	ALLOCATE(bb(nx2))

	DO k=1,nz
		meanw=SUM(w_ini(:,:,k))/(nx*ny)
		stdw=SQRT(SUM((w_ini(:,:,k)-meanw)**2)/(nx*ny))
		meant=SUM(t_ini(:,:,k))/(nx*ny)
		stdt=SQRT(SUM((t_ini(:,:,k)-meant)**2)/(nx*ny))

		IF ((stdw.ne.0.).and.(stdt.ne.0.)) THEN

			w(:,:)=(w_ini(:,:,k)-meanw)/stdw
			t(:,:)=(t_ini(:,:,k)-meant)/stdt

			! Moyenne radiale
			CALL raPsd2d_SD2_uw(nx,ny,w,t,MM,dr,r,zr,wt)
			!CALL raPsd2d_SD2_uw(10,10,w(1:10,1:10,k),t(1:10,1:10,k),MM,dr,r,zr)

            		dk=2*pi/(MM*dr*dx*nx)
			DO f=1,MM
            			krad(f,k)=f*dk-0.5*dk
 			ENDDO
			aa=0.
			DO f=2,MM-1
				aa=aa+0.5*(krad(f+1,k)-krad(f,k))*(zr(f+1)+zr(f))
			ENDDO
            		spectre_rad_uw(1:MM,k)=zr(1:MM)/abs(aa)

			! Moyenne sur Ky
			bb(1:nx2)=SUM(wt(1:nx2,1:ny2),2)/ny2
			dk=2*pi/(sqrt(2.)*dx*nx)
			DO f=1,nx2
            			kmoy(f,k)=f*dk-0.5*dk
 			ENDDO
			aa=0.
			DO f=2,nx2-1
				aa=aa+0.5*(kmoy(f+1,k)-kmoy(f,k))*(bb(f+1)+bb(f))
			ENDDO
            		spectre_moy_uw(1:nx2,k)=bb(1:nx2)/abs(aa)

		ELSE
			spectre_rad_uw(:,k)=-999.
			spectre_moy_uw(:,k)=-999.
		ENDIF

	ENDDO

	DEALLOCATE(w,t)

    end subroutine cospectrum

