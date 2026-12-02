!***************************************************************************
! wavelet_analysis.f90
! ---------------------
	Program calcul_wavelet

	use ieee_arithmetic

	!USE I_TECIO
	USE precision

	IMPLICIT none

      	INTEGER :: Nfile,nz,nx,nx_tree,Nvar,Nfreq
	REAL(stnd_double) :: Tfile,delta_x,htree,T0h,T1h
	CHARACTER (LEN=132) :: wavname,directory_imp
	INTEGER :: nv,bloc_average_scale,Pow2_sonic,NN0h,NN1h

	INTEGER :: it,s,i,j,z

	REAL(stnd_double), ALLOCATABLE, DIMENSION (:) :: x0h,x1h
	REAL(stnd_double), ALLOCATABLE, DIMENSION (:,:) :: data_one,u_0h,u_1h
	INTEGER :: N0h,N1h,N0h_new,N1h_new,Nscale_sonic
	INTEGER, ALLOCATABLE, DIMENSION (:) :: zi,si
	REAL(stnd_double), ALLOCATABLE, DIMENSION (:,:) :: log2_scale_sonic,log2_periode_sonic,&
		variance_xy_wc_0h_sonic,variance_xy_wc_1h_sonic,COI_0h,COI_1h
	REAL(stnd_double), ALLOCATABLE, DIMENSION (:,:,:) :: uu_xy_0h_sonic,uu_xy_1h_sonic,fspectre_0h,fspectre_1h

!===========================================================================
! START
!===========================================================================
	nz=1
	delta_x=3.

	htree=30.
	nx_tree=int(htree/delta_x)

	Nvar=3

	nx=1659

	Nfreq=100

	!wavname='DOG';
	wavname='MORLET'

	directory_imp='/gpfs/home/sydupont/spectrum/'

! Wavelet analysis
        
        Nvar=Nvar+0 !on ajoute uw et wt et ut
        
        nv=10 !number of voice per octave
        
        bloc_average_scale=1
        
        T0h=delta_x !number of second in 1 min
        T1h=nx_tree*delta_x !number of second in 30 min
        
	N0h=nx
	N1h=int(nx/nx_tree)

	NN0h=1
	NN1h=nx_tree

	ALLOCATE(x0h(N0h),x1h(N1h))

	x0h(1)=0.5*delta_x
	DO it=2,N0h
		x0h(it)=x0h(it-1)+delta_x
	ENDDO

	x1h(1)=0.5*delta_x*nx_tree
	DO it=2,N1h
		x1h(it)=x1h(it-1)+delta_x*nx_tree
	ENDDO


	ALLOCATE(u_0h(N0h,Nvar*nz),u_1h(N1h,Nvar*nz))
        ALLOCATE(data_one(2*nx,Nvar))

	OPEN (10, FILE = './data/serie_tmp.plt',FORM = 'formatted', STATUS = 'unknown')
	read(10,*)
	read(10,*)
	read(10,*)
	DO it=1,nx
		read(10,*)data_one(it,1),data_one(nx+it,1)
	ENDDO
	CLOSE(10)
	data_one(1:nx,2)=data_one(1:nx,1) !w
	data_one(nx+1:2*nx,2)=data_one(1:nx,1) !w
	data_one(1:nx,3)=data_one(nx+1:2*nx,1) !t
	data_one(nx+1:2*nx,3)=data_one(nx+1:2*nx,1) !t

        Pow2_sonic=int(log(nx*1.)/log(2.))
            
        Nscale_sonic=Pow2_sonic*nv
            
        N0h_new=int(2**Pow2_sonic/1.)
        N1h_new=int(2**Pow2_sonic/(nx_tree))
        
        ALLOCATE(log2_scale_sonic(nz*Nvar,Nscale_sonic))
        ALLOCATE(log2_periode_sonic(nz*Nvar,Nscale_sonic))
        ALLOCATE(COI_0h(N0h_new,nz*Nvar),COI_1h(N1h_new,nz*Nvar))
        
        ALLOCATE(uu_xy_0h_sonic(Nscale_sonic,N0h_new,nz*Nvar))
        ALLOCATE(uu_xy_1h_sonic(Nscale_sonic,N1h_new,nz*Nvar))
        ALLOCATE(variance_xy_wc_0h_sonic(N0h_new,nz*Nvar))
        ALLOCATE(variance_xy_wc_1h_sonic(N1h_new,nz*Nvar))

        ALLOCATE(zi(nz*Nvar))
        ALLOCATE(si(nz*Nvar))
        
        DO s=1,nz
            DO z=1,Nvar
                i=Nvar*(s-1)+z
                zi(i)=z
                si(i)=s
            ENDDO
        ENDDO

        DO i=1,Nvar
            
            
            print *,'>> sonic   = ', i

	    CALL Wavelet_analysis_function4_sonic_short7(2*nx,data_one(:,i),nx,&
		1./delta_x,Nfreq,nv,NN0h,NN1h,Nscale_sonic,N0h_new,N1h_new,wavname,&
		!OUTPUT
                uu_xy_0h_sonic(:,:,i),uu_xy_1h_sonic(:,:,i),variance_xy_wc_0h_sonic(:,i),variance_xy_wc_1h_sonic(:,i),&
		log2_scale_sonic(i,:),log2_periode_sonic(i,:),COI_0h(:,i),COI_1h(:,i))
            
            
        ENDDO

	ALLOCATE(fspectre_0h(Nscale_sonic,N0h_new,nz*Nvar))
	ALLOCATE(fspectre_1h(Nscale_sonic,N1h_new,nz*Nvar))

	DO it=1,Nscale_sonic-1
		fspectre_0h(it,:,:)=0.5*(uu_xy_0h_sonic(it,:,:)+uu_xy_0h_sonic(it+1,:,:)) * &
			2.**(log2_periode_sonic(i,it)) / &
			(1./2.**(log2_periode_sonic(i,it))-1./2.**(log2_periode_sonic(i,it+1)))
		fspectre_1h(it,:,:)=0.5*(uu_xy_1h_sonic(it,:,:)+uu_xy_1h_sonic(it+1,:,:)) * &
			2.**(log2_periode_sonic(i,it)) / &
			(1./2.**(log2_periode_sonic(i,it))-1./2.**(log2_periode_sonic(i,it+1)))
	ENDDO


      	OPEN(10,file='wavelet_coef.plt',form='formatted')
	WRITE(10,*)' TITLE="TITLE"'
      	WRITE(10,'(a)')'VARIABLES= "x" "log10(freq)" "z" "ww" "tt" "wt" "COI"'

	WRITE(10,*) 'ZONE T="z=10m", I=',N0h_new,'J=',Nscale_sonic 
      	DO j=1,Nscale_sonic
      	DO i=1,N0h_new
		WRITE(10,*)x0h(i),log10(1./2.**log2_periode_sonic(1,j)),0.,&
		uu_xy_0h_sonic(j,i,2),uu_xy_0h_sonic(j,i,3),uu_xy_0h_sonic(j,i,1),COI_0h(i,1)
	ENDDO
	ENDDO

	CLOSE(10)

      	OPEN(10,file='fspectre_wavelet.plt',form='formatted')
	WRITE(10,*)' TITLE="TITLE"'
      	WRITE(10,'(a)')'VARIABLES= "x" "log10(freq)" "freq" "ww" "tt" "wt" '

	WRITE(10,*) 'ZONE T="0h", I=',N0h_new,'J=',Nscale_sonic-1
      	DO j=1,Nscale_sonic-1
      	DO i=1,N0h_new
		WRITE(10,*)x0h(i),log10(1./2.**log2_periode_sonic(1,j)),1./2.**log2_periode_sonic(1,j),&
		fspectre_0h(j,i,2),fspectre_0h(j,i,3),fspectre_0h(j,i,1)
	ENDDO
	ENDDO
	WRITE(10,*) 'ZONE T="1h", I=',N1h_new,'J=',Nscale_sonic-1
      	DO j=1,Nscale_sonic-1
      	DO i=1,N1h_new
		WRITE(10,*)x1h(i),log10(1./2.**log2_periode_sonic(1,j)),1./2.**log2_periode_sonic(1,j),&
		fspectre_1h(j,i,2),fspectre_1h(j,i,3),fspectre_1h(j,i,1)
	ENDDO
	ENDDO

	CLOSE(10)

	DEALLOCATE(x0h,x1h)
	DEALLOCATE(u_0h,u_1h)
        DEALLOCATE(data_one)
        DEALLOCATE(log2_scale_sonic)
        DEALLOCATE(log2_periode_sonic)
        DEALLOCATE(COI_0h,COI_1h)
        
        DEALLOCATE(uu_xy_0h_sonic)
        DEALLOCATE(uu_xy_1h_sonic)
        DEALLOCATE(variance_xy_wc_0h_sonic)
        DEALLOCATE(variance_xy_wc_1h_sonic)
	DEALLOCATE(fspectre_0h,fspectre_1h)

        DEALLOCATE(zi)
        DEALLOCATE(si)



!===========================================================================
! END
!===========================================================================
	stop ''
	end program calcul_wavelet



