!*****************************************************************************


       Program moyenne

      
!*****************************************************************************


! PURPOSE :

! Sortie des resultats lus dans le fichier restart sous format tecplot

      use ieee_arithmetic

      USE I_TECIO
      USE tecio_m999        ! NaN/Inf -> -999 dans les .plt binaires
      !Include "tecio.f90"
      USE precision_wavelet

      IMPLICIT none

      INTEGER nx, ny, nz, nt, rotation, coupe, nveg, kcanopee, musica

      REAL Cpair,Lvapr,Md

	  PARAMETER(Cpair=1010., Lvapr=2.50078E6, Md=0.028966) !Md=mol_weight_air

      REAL omega,lattitude,pi,Ugeo,Vgeo,lat,phi,sinphi,cosphi

      PARAMETER (phi=0.,Ugeo=0.0,Vgeo=0.0) !hetero
      PARAMETER (omega=0.0000727, lattitude=43.11, pi=3.141592654)

      CHARACTER (LEN=666) :: grdbasfn

      INTEGER :: nstyps

      INTEGER :: nzsoil            ! Number of grid points in the soil  

      CHARACTER*80 typ

      INTEGER nb_fil,hdmpinopt

	  REAL Hcanopee

	  INTEGER icorrel,jcorrel,kcorrel

	  REAL nb_filinv

      INTEGER nxny

      CHARACTER (LEN=666) :: hdmpftrailer

      CHARACTER (LEN=666) :: hdmpfheader

      REAL :: tintv_dmpin, tbgn_dmpin, tend_dmpin

      INTEGER :: nhisfile_max

      PARAMETER(nhisfile_max=600)

      CHARACTER (LEN=666) :: hisfile(nhisfile_max)

      CHARACTER (LEN=666) :: hisfile_musica(nhisfile_max)


      REAL, allocatable ::  u( :, :, :)	! Total u-velocity (m/s)

      REAL, allocatable ::  v( :, :, :)	! Total v-velocity (m/s)

      REAL, allocatable ::  w( :, :, :)	! Total w-velocity (m/s)

      REAL, allocatable ::  uscal( :, :, :)	! Total u-velocity (m/s)

      REAL, allocatable ::  vscal( :, :, :)	! Total v-velocity (m/s)

      REAL, allocatable ::  wscal( :, :, :)	! Total w-velocity (m/s)

      REAL, allocatable ::  uscalcart( :, :, :)	! Total u-velocity (m/s)

      REAL, allocatable ::  vscalcart( :, :, :)	! Total u-velocity (m/s)

      REAL, allocatable ::  V_total( :, :, :)	! Total u-velocity (m/s)

      REAL, allocatable ::  pt( :, :, :)	! Total w-velocity (m/s)

      REAL, allocatable ::  p( :, :, :)	! Total w-velocity (m/s)




      REAL, allocatable ::  ventmoytp(:,:)		!

      REAL, allocatable ::  vent2moytp(:,:)		!

      REAL, allocatable ::  umoytp(:,:)		!

      REAL, allocatable ::  vmoytp(:,:)		!

      REAL, allocatable ::  wmoytp(:,:)		!

      REAL, allocatable ::  u2moytp(:,:)		!

      REAL, allocatable ::  v2moytp(:,:)		!

      REAL, allocatable ::  w2moytp(:,:)		!

      REAL, allocatable ::  p2moytp(:,:)		!

      REAL, allocatable ::  pt2moytp(:,:)		!

      REAL, allocatable ::  qv2moytp(:,:)		!

      REAL, allocatable ::  pol2moytp(:,:)		!

      REAL, allocatable ::  wpmoytp(:,:)		!

      REAL, allocatable ::  u3moytp(:,:)		!

      REAL, allocatable ::  v3moytp(:,:)		!

      REAL, allocatable ::  w3moytp(:,:)		!

      REAL, allocatable ::  pt3moytp(:,:)		!

      REAL, allocatable ::  qv3moytp(:,:)		!

      REAL, allocatable ::  pol3moytp(:,:)		!

      REAL, allocatable ::  u4moytp(:,:)		!

      REAL, allocatable ::  v4moytp(:,:)		!

      REAL, allocatable ::  w4moytp(:,:)		!

      REAL, allocatable ::  pt4moytp(:,:)		!

      REAL, allocatable ::  qv4moytp(:,:)		!

      REAL, allocatable ::  pol4moytp(:,:)		!

      REAL, allocatable ::  uvmoytp(:,:)		!

      REAL, allocatable ::  uwmoytp(:,:)		!

      REAL, allocatable ::  vwmoytp(:,:)		!

      REAL, allocatable ::  wptmoytp(:,:)		!

      REAL, allocatable ::  wqvmoytp(:,:)		!

      REAL, allocatable ::  wpolmoytp(:,:)		!

      REAL, allocatable ::  qvmoytp(:,:)
      REAL, allocatable ::  polmoytp(:,:)		!

      REAL, allocatable ::  tkemoytp(:,:)	!
 
      REAL, allocatable ::  ptmoytp(:,:)	!
 
      REAL, allocatable ::  pmoytp(:,:)	!
 
      REAL, allocatable ::  uwsousmoytp(:,:)	!
 
      REAL, allocatable ::  vwsousmoytp(:,:)	!
 
      REAL, allocatable ::  wptsousmoytp(:,:)	!
 
      REAL, allocatable ::  wqvsousmoytp(:,:)	!
 
      REAL, allocatable ::  wpolsousmoytp(:,:)	!
 
      REAL, allocatable ::  rnflxmoytp(:,:,:),rnflx2moytp(:,:)
 
      REAL, allocatable ::  shflxmoytp(:,:,:),shflx2moytp(:,:)
 
      REAL, allocatable ::  latflxmoytp(:,:,:),latflx2moytp(:,:)
 
      REAL, allocatable ::  co2flxmoytp(:,:,:),co2flx2moytp(:,:)
 
      REAL, allocatable ::  TsCmoytp(:,:,:),TsC2moytp(:,:)
      REAL, allocatable ::  TsCsunmoytp(:,:),TsCsun2moytp(:,:)
      REAL, allocatable ::  TsCshademoytp(:,:),TsCshade2moytp(:,:)

      REAL, allocatable ::  tsoilmoytp(:,:),qsoilmoytp(:,:)

      REAL, allocatable ::  tsoil2moytp(:,:),qsoil2moytp(:,:)

      REAL, allocatable ::  shflx_vent_moytp(:,:),shflx_w_moytp(:,:),shflx_pt_moytp(:,:),shflx_qv_moytp(:,:),shflx_pol_moytp(:,:),&
	                                shflx_TsC_moytp(:,:),shflx_tsoil_moytp(:,:),shflx_qsoil_moytp(:,:)
 
      REAL, allocatable ::  latflx_vent_moytp(:,:),latflx_w_moytp(:,:),latflx_pt_moytp(:,:),latflx_qv_moytp(:,:),latflx_pol_moytp(:,:),&
	                                latflx_TsC_moytp(:,:),latflx_tsoil_moytp(:,:),latflx_qsoil_moytp(:,:)
 
      REAL, allocatable ::  co2flx_vent_moytp(:,:),co2flx_w_moytp(:,:),co2flx_pt_moytp(:,:),co2flx_qv_moytp(:,:),co2flx_pol_moytp(:,:),&
	                                co2flx_TsC_moytp(:,:),co2flx_tsoil_moytp(:,:),co2flx_qsoil_moytp(:,:)
 
      REAL, allocatable ::  TsC_vent_moytp(:,:),TsC_w_moytp(:,:),TsC_pt_moytp(:,:),TsC_qv_moytp(:,:),TsC_pol_moytp(:,:),&
	                                TsC_TsC_moytp(:,:),TsC_tsoil_moytp(:,:),TsC_qsoil_moytp(:,:)
 
      REAL, allocatable ::                uwI(:,:,:),uwII(:,:,:),uwIII(:,:,:),uwIV(:,:,:),uwInb(:,:,:),uwIInb(:,:,:),uwIIInb(:,:,:),uwIVnb(:,:,:),&
               uwIm(:,:,:),uwIIm(:,:,:),uwIIIm(:,:,:),uwIVm(:,:,:),uwInbm(:,:,:),uwIInbm(:,:,:),uwIIInbm(:,:,:),uwIVnbm(:,:,:),&
               wtI(:,:,:),wtII(:,:,:),wtIII(:,:,:),wtIV(:,:,:),wtInb(:,:,:),wtIInb(:,:,:),wtIIInb(:,:,:),wtIVnb(:,:,:),&
               wtIm(:,:,:),wtIIm(:,:,:),wtIIIm(:,:,:),wtIVm(:,:,:),wtInbm(:,:,:),wtIInbm(:,:,:),wtIIInbm(:,:,:),wtIVnbm(:,:,:),&
               wqI(:,:,:),wqII(:,:,:),wqIII(:,:,:),wqIV(:,:,:),wqInb(:,:,:),wqIInb(:,:,:),wqIIInb(:,:,:),wqIVnb(:,:,:),&
               wqIm(:,:,:),wqIIm(:,:,:),wqIIIm(:,:,:),wqIVm(:,:,:),wqInbm(:,:,:),wqIInbm(:,:,:),wqIIInbm(:,:,:),wqIVnbm(:,:,:),&
               wcI(:,:,:),wcII(:,:,:),wcIII(:,:,:),wcIV(:,:,:),wcInb(:,:,:),wcIInb(:,:,:),wcIIInb(:,:,:),wcIVnb(:,:,:),&
               wcIm(:,:,:),wcIIm(:,:,:),wcIIIm(:,:,:),wcIVm(:,:,:),wcInbm(:,:,:),wcIInbm(:,:,:),wcIIInbm(:,:,:),wcIVnbm(:,:,:)



      REAL, allocatable :: x( :),y( :),z( :),zp( :, :, :)
      REAL, allocatable ::  zpsoil( :, :, :)	! Physical height coordinate defined at
                               ! w-point of the soil (m).
      REAL, allocatable :: uprt   (:,:,:) ! Perturbation u-velocity (m/s)
      REAL, allocatable :: vprt   (:,:,:) ! Perturbation v-velocity (m/s)
      REAL, allocatable :: wprt   (:,:,:) ! Perturbation w-velocity (m/s)
      REAL, allocatable ::  ptprt( :, :, :)	! Perturbation potential temperature (K)
      REAL, allocatable ::  pprt( :, :, :)	! Perturbation pressure (Pascal)
      REAL, allocatable :: qvprt  (:,:,:) ! Perturbation water vapor specific
      REAL, allocatable :: polprt  (:,:,:) ! Perturbation pollen cocnentration
      REAL, allocatable :: qc     (:,:,:) ! Cloud water mixing ratio (kg/kg)
      REAL, allocatable :: qr     (:,:,:) ! Rain water mixing ratio (kg/kg)
      REAL, allocatable :: qi     (:,:,:) ! Cloud ice mixing ratio (kg/kg)
      REAL, allocatable :: qs     (:,:,:) ! Snow mixing ratio (kg/kg)
      REAL, allocatable :: qh     (:,:,:) ! Hail mixing ratio (kg/kg)
      REAL, allocatable ::  pol( :, :, :)	! Pollen concentration (grain/m**3)
      REAL, allocatable ::  tke( :, :, :)	! Turbulent Kinetic Energy ((m/s)**2)
      REAL, allocatable ::  kmh( :, :, :)
      REAL, allocatable ::  kmv( :, :, :)

      REAL, allocatable ::  ubar( :, :, :)	! Base state u-velocity (m/s)
      REAL, allocatable ::  vbar( :, :, :)	! Base state v-velocity (m/s)
      REAL, allocatable :: wbar   (:,:,:) ! Base state w-velocity (m/s)
      REAL, allocatable ::  ptbar( :, :, :)	! Base state potential temperature (K)
      REAL, allocatable ::  pbar( :, :, :)	! Base state pressure (Pascal)
      REAL, allocatable :: rhobar (:,:,:) ! Base state air density (kg/m**3)
      REAL, allocatable ::  qvbar( :, :, :)	! Base state water vapor specific humidity
        			      ! (kg/kg)
      REAL, allocatable ::  polbar( :, :, :)	! Base state pollen concentration
      INTEGER, allocatable ::  soiltyp( :, : , : )  ! Soil type
      REAL, allocatable ::  stypfrct(:,:,:)   ! Fraction of soil types
      INTEGER, allocatable ::  vegtyp( :, :)	! Vegetation type
      REAL, allocatable ::   lai    (:,:)     ! Leaf Area Index
      REAL, allocatable ::  roufns( :, :)	! Surface roughness
      REAL, allocatable ::  veg( :, :)	        ! vegetation fraction
      REAL, allocatable ::  tsoil_arps( :, : , : , :)	! Deep soil temperature (K) (in deep 1 m layer)
      REAL, allocatable ::  qsoil_arps( :, :, : , : )	!Soil moisture (m**3/m**3) 
      REAL, allocatable ::  wetcanp( :, : , : )	! Canopy water amount
      REAL, allocatable ::   snowdpth(:,:)    ! Snow depth (m)
      REAL, allocatable ::raing(:,:)          ! Grid supersaturation rain
      REAL, allocatable ::rainc(:,:)          ! Cumulus convective rain
      REAL, allocatable ::prcrate(:,:,:)      ! precipitation rate (kg/(m**2*s))
                                          ! prcrate(1,1,1) = total precip. rate
                                          ! prcrate(1,1,2) = grid scale precip. rate
                                          ! prcrate(1,1,3) = cumulus precip. rate
                                          ! prcrate(1,1,4) = microphysics precip. rate
      REAL, allocatable ::radfrc(:,:,:)      ! Radiation forcing (K/s)
      REAL, allocatable ::radsw (:,:)        ! Solar radiation reaching the surface
      REAL, allocatable ::rnflx (:,:)        ! Net radiation flux absorbed by surface
      REAL, allocatable ::  radswnet( :, : )	!Net shortwave radiation
      REAL, allocatable ::  radlwin( :, : )	!Incoming longwave radiation
      REAL, allocatable ::  usflx( :, :)	! Flux de momentum a la surface
      REAL, allocatable ::  vsflx( :, :)	! Flux de momentum a la surface
      REAL, allocatable ::  ptsflx( :, :)	! Flux de chaleur sensible a la surface
      REAL, allocatable ::  qvsflx( :, :)	! Flux d'humidite a la surface
      REAL, allocatable ::  polsflx( :, :)	! Pollen cocnentration a la surface
      REAL, allocatable ::  pol_source( :, :, :)	
      REAL, allocatable ::  pol_sed( :, :, :)	
      REAL, allocatable ::  pol_imp( :, :, :)	
      REAL, allocatable ::  pol_surf( :, :)	
      REAL, allocatable ::  polsflx_3d( :, :,:)	! Pollen cocnentration a la surface
	  REAL, allocatable :: dudt( :, :, :),dvdt( :, :, :),dwdt( :, :, :),dpdt( :, :, :),dtdt( :, :, :),dqdt( :, :, :),dcdt( :, :, :)
      REAL, allocatable ::tem1(:,:,:)        ! Work arrays
      REAL, allocatable ::tem2(:,:,:)        ! Work arrays
      REAL, allocatable ::tem3(:,:,:)        ! Work arrays
      REAL, allocatable ::tem4(:,:,:)        ! Work arrays
      REAL, allocatable ::tem5(:,:,:)        ! Work arrays

      REAL, allocatable ::co2flx_3d(:,:,:)        ! Work arrays
      REAL, allocatable ::shflx_3d(:,:,:)        ! Work arrays
      REAL, allocatable ::latflx_3d(:,:,:)        ! Work arrays
      REAL, allocatable ::rnflx_3d(:,:,:)        ! Work arrays
      REAL, allocatable ::dragflx_3d(:,:,:)        ! Work arrays
      REAL, allocatable ::as_veg_3d(:,:,:)        ! Work arrays
      REAL, allocatable ::TsC(:,:,:),TsC_sun(:,:,:),TsC_shade(:,:,:)
      REAL, allocatable ::tsoil(:,:,:)
      REAL, allocatable ::qsoil(:,:,:)


      REAL, allocatable ::  qv( :, :, :)	! Water vapor specific humidity (kg/kg)


      REAL, allocatable ::  qvsfc( :, :)	! Effective S. H. at the surface (kg/kg)


      REAL, allocatable ::umoycts(:,:)        ! Work arrays
      REAL, allocatable ::vmoycts(:,:)        ! Work arrays
      REAL, allocatable ::thetamoycts(:,:)        ! Work arrays

	  REAL, ALLOCATABLE ::	xscal(:),yscal(:),zpscal(:,:,:)
	  REAL, allocatable :: j1( :, :, :),j2( :, :, :),j3( :, :, :),j3inv( :, :, :)
	  REAL, allocatable :: nsqed( :, :, :),rprntl( :, :, :)

       INTEGER :: onvf

	  REAL, ALLOCATABLE :: uwsous( :, :, :),vwsous( :, :, :)
	  REAL, ALLOCATABLE :: wptsous( :, :, :),wqvsous( :, :, :),wpolsous( :, :, :)
								      
	  REAL, ALLOCATABLE :: rnflxmoytp_can(:,:),shflxmoytp_can(:,:),latflxmoytp_can(:,:),co2flxmoytp_can(:,:)
          REAL, ALLOCATABLE :: tsurf(:,:)
	  REAL, ALLOCATABLE :: pbldpth_moytp(:)

	  REAL :: JtAir,JqAir

!-----------------------------------------------------------------------

	  REAL nxnyinv,nxnyinv2,truc,truc2,nyinv

      INTEGER	i,j,k,l, iostat, ios1, ios2, ios3, istat,kref,zzz

	  CHARACTER (LEN=80) :: timsnd

      INTEGER :: tmstrln

      CHARACTER (LEN=666) :: file_name_u,file_name_v,file_name_w,file_name_t,file_name_q,file_name_c,file_name_rn,file_name_hsens,file_name_le,file_name_co2,file_name_tsoil,file_name_qsoil,file_name_ts

	  REAL :: rho00,theta0
      REAL, ALLOCATABLE :: ustar(:),wstar(:),wstarm(:),thetastar(:),thetavstar(:),zLobuk(:,:),qvstar(:),polstar(:),max_ptgrad(:),max_qvgrad(:),max_polgrad(:),ptgrad(:,:)

	  REAL, ALLOCATABLE :: vent_musica(:),pression_musica(:),temp_musica(:),qv_musica(:),co2_musica(:),radsw_musica(:),radlwin_musica(:),dirvent_musica(:)
	  REAL, ALLOCATABLE :: tsoil_musica(:,:),qsoil_musica(:,:)
      !        REAL :: radsw_musica2,radlwin_musica2 ![CARO]
      !       REAL, ALLOCATABLE :: tsoil_musica2(:),qsoil_musica2(:) ![CARO]

     INTEGER :: Nkcorrel
     INTEGER, allocatable :: kkcorrel(:)

     !AJOUTS MYRTILLE

      INTEGER :: Nxtraces,Nxcorrel
      INTEGER, allocatable :: txtraces(:),txcorrel(:)

      REAL :: utmp,vtmp,wtmp,ptmp,pttmp,qvtmp,poltmp

      REAL, ALLOCATABLE :: uxkl(:,:,:)
      REAL, ALLOCATABLE :: ucartxkl(:,:,:)
      REAL, ALLOCATABLE :: vcartxkl(:,:,:)
      REAL, ALLOCATABLE :: vxkl(:,:,:)
      REAL, ALLOCATABLE :: wxkl(:,:,:)
      REAL, ALLOCATABLE :: ptxkl(:,:,:)
      REAL, ALLOCATABLE :: txkl(:,:,:)
      REAL, ALLOCATABLE :: rhxkl(:,:,:)
      REAL, ALLOCATABLE :: t_3dmyr(:,:,:)
      REAL, ALLOCATABLE :: rh_3dmyr(:,:,:)
      REAL, ALLOCATABLE :: vpdxkl(:,:,:)
      REAL, ALLOCATABLE :: t2xkl(:,:,:)
      REAL, ALLOCATABLE :: rh2xkl(:,:,:)
      REAL, ALLOCATABLE :: pxkl(:,:,:)
      REAL, ALLOCATABLE :: qvxkl(:,:,:)
      REAL, ALLOCATABLE :: polxkl(:,:,:)
      REAL, ALLOCATABLE :: thetaxkl(:,:,:)
      REAL, ALLOCATABLE :: u2xkl(:,:,:)
      REAL, ALLOCATABLE :: v2xkl(:,:,:)
      REAL, ALLOCATABLE :: w2xkl(:,:,:)
      REAL, ALLOCATABLE :: pt2xkl(:,:,:)
      REAL, ALLOCATABLE :: qv2xkl(:,:,:)
      REAL, ALLOCATABLE :: pol2xkl(:,:,:)
      REAL, ALLOCATABLE :: u3xkl(:,:,:)
      REAL, ALLOCATABLE :: v3xkl(:,:,:)
      REAL, ALLOCATABLE :: w3xkl(:,:,:)
      REAL, ALLOCATABLE :: pt3xkl(:,:,:)
      REAL, ALLOCATABLE :: qv3xkl(:,:,:)
      REAL, ALLOCATABLE :: pol3xkl(:,:,:)
      !REAL, ALLOCATABLE :: u4xkl(:,:,:)
      !REAL, ALLOCATABLE :: v4xkl(:,:,:)
      !REAL, ALLOCATABLE :: w4xkl(:,:,:)
      REAL, ALLOCATABLE :: uwsousxkl(:,:,:)
      REAL, ALLOCATABLE :: vwsousxkl(:,:,:)
      REAL, ALLOCATABLE :: wptsousxkl(:,:,:)
      REAL, ALLOCATABLE :: wqvsousxkl(:,:,:)
      REAL, ALLOCATABLE :: wpolsousxkl(:,:,:)
      REAL, ALLOCATABLE :: uwxkl(:,:,:)
      REAL, ALLOCATABLE :: vwxkl(:,:,:)
      REAL, ALLOCATABLE :: wptxkl(:,:,:)
      REAL, ALLOCATABLE :: wqvxkl(:,:,:)
      REAL, ALLOCATABLE :: wpolxkl(:,:,:)
      REAL, ALLOCATABLE :: ruwxkl(:,:,:)
      REAL, ALLOCATABLE :: rwptxkl(:,:,:)
      REAL, ALLOCATABLE :: rwqvxkl(:,:,:)
      REAL, ALLOCATABLE :: rwpolxkl(:,:,:)
      REAL, ALLOCATABLE :: shflxmoyxkl(:,:,:)
      REAL, ALLOCATABLE :: latflxmoyxkl(:,:,:)
      REAL, ALLOCATABLE :: co2flxmoyxkl(:,:,:)
      REAL, ALLOCATABLE :: rnflxmoyxkl(:,:,:)
      REAL, ALLOCATABLE :: dragflxmoyxkl(:,:,:)
      REAL, ALLOCATABLE :: tkemoyxkl(:,:,:)
      REAL, ALLOCATABLE :: zsurlxkl(:,:,:)
      REAL, ALLOCATABLE :: tsoilxkl(:,:,:)
      REAL, ALLOCATABLE :: qsoilxkl(:,:,:)
      REAL, ALLOCATABLE :: TsCxkl(:,:,:)
      REAL, ALLOCATABLE :: TsCsunxkl(:,:,:)
      REAL, ALLOCATABLE :: TsCshadexkl(:,:,:)
        
      !Pour la normalisation
      REAL :: theta0my,rho00my,wstarmy,ustarmy,wstarmmy,thetastarmy,qvstarmy,polstarmy,pbldepthmy,wscalmeanmy,uscalmeanmy,vscalmeanmy
      REAL, ALLOCATABLE :: ptmoymy(:),qvmoymy(:)

      INTEGER :: Nttraces, Ncenters
      INTEGER, allocatable :: tttraces(:)
      INTEGER, allocatable :: centers(:)
      INTEGER :: Nfichiersmoy !sur combien de fichiers est-ce que la moyenne doit être faite

      INTEGER :: fph

      !Fin ajouts Myrtille

	    REAL :: HH,mm
  
	    REAL :: point_mesure
  
	    INTEGER :: HHmm
      
      REAL, ALLOCATABLE :: time_arps(:),time_arps2(:)

      real,dimension(:),allocatable           :: xq,yq
      real,dimension(:),allocatable           :: xl,yl
      real,dimension(:),allocatable            :: u1D,w1D,t1D,q1D,c1D
      real,dimension(:,:,:),allocatable  :: u_interp,w_interp,t_interp,q_interp,c_interp
      integer,dimension(:),allocatable           :: nq
      INTEGER :: np,line,Nline

      INTEGER :: MMM
      INTEGER :: nx2,ny2,f,it,kt
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: krad,spectre_rad_uu,spectre_rad_vv,spectre_rad_ww,&
		spectre_rad_tt,spectre_rad_qq,spectre_rad_cc,spectre_rad_uw,spectre_rad_wt,spectre_rad_wq,spectre_rad_wc
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: kmoy,spectre_moy_uu,spectre_moy_vv,spectre_moy_ww,&
		spectre_moy_tt,spectre_moy_qq,spectre_moy_cc,spectre_moy_uw,spectre_moy_wt,spectre_moy_wq,spectre_moy_wc
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: temmm1,temmm2,temmm3,temmm4,temmm5,temmm6,temmm7,temmm8,temmm9,temmm10,temmm11,temmm12,temmm13

      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_uu,spectre_wavelet_1h_uu
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_uu,fspectre_wavelet_1h_uu
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_vv,spectre_wavelet_1h_vv
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_vv,fspectre_wavelet_1h_vv
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_ww,spectre_wavelet_1h_ww
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_ww,fspectre_wavelet_1h_ww
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_tt,spectre_wavelet_1h_tt
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_tt,fspectre_wavelet_1h_tt
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_qq,spectre_wavelet_1h_qq
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_qq,fspectre_wavelet_1h_qq
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_cc,spectre_wavelet_1h_cc
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_cc,fspectre_wavelet_1h_cc
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_uw,spectre_wavelet_1h_uw
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_uw,fspectre_wavelet_1h_uw
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_wt,spectre_wavelet_1h_wt
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_wt,fspectre_wavelet_1h_wt
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_wq,spectre_wavelet_1h_wq
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_wq,fspectre_wavelet_1h_wq
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: spectre_wavelet_0h_wc,spectre_wavelet_1h_wc
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: fspectre_wavelet_0h_wc,fspectre_wavelet_1h_wc
      REAL(stnd_double_wave), ALLOCATABLE, DIMENSION(:,:,:) :: spectre_wavelet_0h_temp,spectre_wavelet_1h_temp
      REAL(stnd_double_wave), ALLOCATABLE, DIMENSION(:,:,:) :: fspectre_wavelet_0h_temp,fspectre_wavelet_1h_temp
      REAL(stnd_double_wave), ALLOCATABLE, DIMENSION(:) :: log2_periode_temp,log2_scale_temp,COI_0h_temp,COI_1h_temp
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: log2_periode,log2_scale,COI_0h,COI_1h
      INTEGER :: nx_tree,Pow2_sonic,Nscale,N0h_new,N1h_new,block_0h,block_1h

	CHARACTER (LEN=666) :: wavname
	INTEGER :: nv


      INTEGER :: itcorrel,ktcorrel,demi_largeur_zone,center,height_max
      REAL, allocatable ::  Ruu2d( :, :, :, :, :, :)	!
      REAL, allocatable ::  Rww2d( :, :, :, :, :, :)	!
      !REAL, allocatable ::  Rpp2d( :, :, :, :, :, :)	!
      !REAL, allocatable ::  Rwu2d( :, :, :, :, :, :)	!
      !REAL, allocatable ::  Rtt2d( :, :, :, :, :, :)	!
      !REAL, allocatable ::  Rwt2d( :, :, :, :, :, :)	!
      !REAL, allocatable ::  Ruul( :, :, :, :, :, :)	!
      !REAL, allocatable ::  Rwwl( :, :, :, :, :, :)	!
      !REAL, allocatable ::  Rttl( :, :, :, :, :, :)	!
      REAL, allocatable ::  ufull (:,:,:,:)
      REAL, allocatable ::  wfull (:,:,:,:)
      !REAL, allocatable ::  pfull (:,:,:,:)
      !REAL, allocatable ::  ptfull(:,:,:,:)
      REAL, allocatable ::  umoyt(:,:,:)
      REAL, allocatable ::  wmoyt(:,:,:)
      !REAL, allocatable ::  pprtmoyt(:,:,:)
      !REAL, allocatable ::  ptprtmoyt(:,:,:)
      REAL, allocatable ::  uprime2(:,:,:)
      REAL, allocatable ::  wprime2(:,:,:)
      !REAL, allocatable ::  pprime2(:,:,:)
      !REAL, allocatable ::  ptprime2(:,:,:)
      
      REAL wuratio

!-----------------------------------------------------------------------
!
!  Misc. internal variables
!
!-----------------------------------------------------------------------
!
  INTEGER :: hinfmt, nchin, istatus
  INTEGER :: lengbf, lenfil, ireturn
  CHARACTER (LEN=80) :: filename
  REAL :: time

  REAL dx,dy,dz

  INTEGER spectre, animation, wavelet, autocorrel, heterogeny
  INTEGER n_veg_layer,n_species_max

  LOGICAL OK


  CHARACTER ficdyn*6
  INTEGER N30min, N5min

!-----------------------------------------------------------------------
!
!  TECPLOT
!
!-----------------------------------------------------------------------
      INTEGER*4   Debug,III,NPts,NElm,DIsDouble,VIsDouble,ShareConnectivity
      INTEGER*4   IMax,JMax,KMax   
      CHARACTER*1 NULCHAR
      INTEGER*4   Zero
      POINTER     (NullPtr,Null)
      INTEGER*4   Null(*)
      INTEGER*4   StrandID,ParentZn
      INTEGER*4   SharingZone(3)
      REAL*8      SolTime
      INTEGER*4,allocatable,dimension(:,:) :: NM
      CHARACTER*50 title_zone,zone_nb
      INTEGER ii,jj,kk

      INTEGER LL
      real,allocatable,dimension(:,:)::temm1,temm2,temm3,temm4,temm5,temm6,temm7
      LOGICAL res

    CHARACTER*666 directory_input
    CHARACTER*666 env_string
    INTEGER env_stat, nb_fil_temps

!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'globcst.inc'

  hinfmt = 1  ! Data format set to 1 for unformatted binary

!  nt = nb_fil  -> deplace apres la lecture de nb_fil dans l'environnement

!. -- formats


 6000 FORMAT('Les dimensions sont : nx = ',I10,', ny = ',I10,', nz = ',&

      I10)

 6010 FORMAT('A-F.MSSG : Il y a un probleme lors de la lecture du ',&

      'fichier "',A,'" :',/,'ios1 = ',I10,', ios2 = ',I10,', ios3 = ',&

      I10)

 6020 FORMAT('A-F.MSSG : Il y a un probleme lors de l','ouverture du ',&

      'fichier "',A,'" : iostat = ',I10)


!-----------------------------------------------------------------------
!
!       Debut de l'execution
!
!-----------------------------------------------------------------------

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

      CALL GET_ENVIRONMENT_VARIABLE('directory_input',directory_input)
      read(directory_input,'(a)') directory_input
      print *,'###directory_input=',directory_input

      Hcanopee = 30.	! Hauteur de la canopee (m)

	  typ = 'flat'!'topo'		! Type de terrain 'flat' ou 'topo'

!-----------------------------------------------------------------------
!     Parametres lus dans l'environnement (cf. run.sh / run_irene.sh)
!     Valeur par defaut (entre parentheses) si la variable est absente :
!       prefix_string      : prefixe des fichiers ARPS ('BRfoc') ->
!                            <prefix>.bingrdbas, <prefix>.bin<temps>...
!       tintv_dmpin_string : intervalle entre fichiers, s (300)
!       tbgn_dmpin_string  : temps du premier fichier, s (0)
!       tend_dmpin_string  : temps du dernier fichier, s (300)
!       nb_fil_string      : nombre de fichiers ((tend-tbgn)/tintv+1) ;
!                            doit etre coherent avec tbgn/tend/tintv
!-----------------------------------------------------------------------

      hdmpfheader = 'BRfoc'
      CALL GET_ENVIRONMENT_VARIABLE('prefix_string',env_string,status=env_stat)
      IF (env_stat == 0 .AND. len_trim(env_string) > 0) hdmpfheader = trim(adjustl(env_string))
      grdbasfn = trim(hdmpfheader)//'.bingrdbas'   ! fichier etat de base et grille (binaire)

	  hdmpinopt = 1		! 1 - Data are at a constant time interval given start and end time
									! 2 - Data are explicitly listed

	  hdmpftrailer = ''		! Whatever character string following the time in the hostory file name (hdmpinopt=1)

      tintv_dmpin = 300.0	! Time interval between history data dumps used (hdmpinopt=1)
      CALL GET_ENVIRONMENT_VARIABLE('tintv_dmpin_string',env_string,status=env_stat)
      IF (env_stat == 0 .AND. len_trim(env_string) > 0) THEN
        read(env_string,*,iostat=env_stat) tintv_dmpin
        IF (env_stat /= 0) STOP 'tintv_dmpin_string illisible'
      ENDIF

      tbgn_dmpin = 0.	! Time at which input history data begins (hdmpinopt=1)
      CALL GET_ENVIRONMENT_VARIABLE('tbgn_dmpin_string',env_string,status=env_stat)
      IF (env_stat == 0 .AND. len_trim(env_string) > 0) THEN
        read(env_string,*,iostat=env_stat) tbgn_dmpin
        IF (env_stat /= 0) STOP 'tbgn_dmpin_string illisible'
      ENDIF

      tend_dmpin = 300.	! Time at which input history data ends (hdmpinopt=1)
      CALL GET_ENVIRONMENT_VARIABLE('tend_dmpin_string',env_string,status=env_stat)
      IF (env_stat == 0 .AND. len_trim(env_string) > 0) THEN
        read(env_string,*,iostat=env_stat) tend_dmpin
        IF (env_stat /= 0) STOP 'tend_dmpin_string illisible'
      ENDIF

      IF (tintv_dmpin <= 0. .OR. tend_dmpin < tbgn_dmpin) &
        STOP 'Il faut tintv_dmpin > 0 et tend_dmpin >= tbgn_dmpin'

      ! Nombre de fichiers implique par les temps (meme regle que GTHINFNS)
      nb_fil_temps = floor((tend_dmpin + 0.01*tintv_dmpin - tbgn_dmpin)/tintv_dmpin) + 1

      nb_fil = nb_fil_temps    ! Nombre de fichiers pour la moyenne en temps
      CALL GET_ENVIRONMENT_VARIABLE('nb_fil_string',env_string,status=env_stat)
      IF (env_stat == 0 .AND. len_trim(env_string) > 0) THEN
        read(env_string,*,iostat=env_stat) nb_fil
        IF (env_stat /= 0) STOP 'nb_fil_string illisible'
      ENDIF
      IF (nb_fil /= nb_fil_temps) THEN
        print *,'ERREUR : nb_fil =',nb_fil,' mais (tend-tbgn)/tintv+1 =',nb_fil_temps
        STOP 'nb_fil incoherent avec tbgn_dmpin, tend_dmpin, tintv_dmpin'
      ENDIF
      nt = nb_fil

      print *,'### prefix=',trim(hdmpfheader),'  nb_fil=',nb_fil,'  tbgn_dmpin=',tbgn_dmpin, &
              '  tend_dmpin=',tend_dmpin,'  tintv_dmpin=',tintv_dmpin

       N5min=6
       !N5min=nb_fil !neutre
       N30min=nb_fil/N5min
       
       print *,'N30min, N5min',N30min,N5min
       
	    dz=14.3!21.4
	    kcanopee = 12
	    kref = 13
        n_veg_layer = 10
        n_species_max = 3  !/!\ CHANGE !!!!!!

    !PARAMETRES A CALCULER
	  spectre = 0		    ! si 1 sortie de donnees pour le calcul du spectre sinon 0
	  wavelet = 0		    ! si 1 sortie de donnees pour le calcul wavelet sinon 0
      autocorrel = 0        ! si 1 sortie de donnees pour le calcul des autocorrelations
	  heterogeny = 1       ! si 1 sortie de donnees coupes et champs avec y differencie
      animation = 0		    ! si 1 sortie de donnees pour l'animation sinon 0
	  rotation = 1		    ! si 1 rotation sur horizontale
	  coupe = 0		        ! coupe sylvain, peut valoir -1 ou 0 ou 1
      musica =1 
      trbisotp = 0


    !PARAMETRES WAVELET
        !MMM=100; !basse resolution pour spectre
        MMM=800; !haute resolution pour spectre
    	!wavname='DOG';
    	wavname='MORLET'
        nv=10 !number of voice per octave

    !PARAMETRES AUTOCORREL
	  icorrel = 75		! coordonnee i du point d'autocorrelation
	  jcorrel = 85		! coordonnee j du point d'autocorrelation
	  kcorrel = 13		! coordonnee k du point d'autocorrelation
      Nkcorrel=1
      ALLOCATE(kkcorrel(Nkcorrel))
      !kkcorrel(1)=4 !7.5 m
      kkcorrel(1)=12 !30 m
      !kkcorrel(3)=26 !122 m

      demi_largeur_zone = 110
      ! ATTENTION, NXTRACES et TXTRACES servent aussi pour lautocorrelation

 dtbig = 0.3 !pour cftmix
 prantl=1. !pour cftmix

    !PARAMETRES HETEROGENY
        ! Pour fichier de sortie avec les profils moyennés sur y uniquement
        ! Sortir les profils à tous les pas de temps et toutes les hauteurs, pour les x choisis.
      !Attention, txtraces(1) et txtraces(Nxtraces) sont utilisés pour le calcul des radiations au milieu du champs et au milieu de la canopée
      !Pour chaque centre, tous les txcorrels sont sortis. 
      !La fig est centree sur le centre et regarde la correlation au point indique.
      !Decalage de 500 mailles pour avoir la continuite en trailing
      Nxcorrel=1!13!8
      txcorrel = (/ 0 /) !(/ -250, -100, -80, -60, -40, -20, 0, 20, 40, 60, 80, 100, 250 /)!(/ 1636, 80, 100, 120, 140, 160, 180, 200, 220, 240, 260, 280, 380, 515, 650, 750, 770, 790, 810, 830, 850, 870, 910, 930, 950, 1050, 1253 /)
      !centers = (/ 180, 515, 850, 1253 /) !lisieres a 180, 850 reels, milieu a 1342 plutot 
      centers = (/ 310, 350, 390, 550, 842, 1035, 1135, 1235, 1295, 1335, 1375 /) !soustraire les 500 dus au decalage
      Ncenters = 11
      !centers = (/ 140, 180, 220, 810, 850, 890, 1050, 1342 /) !soustraire les 500 dus au decalage
      height_max = 36 !z max pour les autocorrelations
      !-20h, -10h, -8h, -6h, -4h, -2h, 0h, 2h, 4h, 6h, 8h, 10h, 20h pour chaque lisière
      !avec en plus le milieu du champs de mais 515 et le milieu de la foret 1253
      Nxtraces = 3
      ALLOCATE(txtraces(Nxtraces))
      !txtraces(1)=516!535!milieu clairiere
      !txtraces(2)=851!770!80!770!80!97 !première maille forêt
      !txtraces(3)=1300!860!89 !milieu bois
      txtraces(1)=76!535!milieu clairiere
      txtraces(2)=108!770!80!770!80!97 !première maille forêt
      txtraces(3)=159!860!89 !milieu bois
        
      ! Pour fichier de sortie avec les profils moyennés sur y uniquement
        ! Sortir les profils à tous les x et toutes les hauteurs, pour les t choisis.
      !Nfichiersmoy=24!pour une demi-heure, en prenant toutes les 5’ de ..H00 à ..H25 inclus
      !Nttraces=24!3*Nfichiersmoy!8h, à raison de 6 fichiers par heure
      Nfichiersmoy=nb_fil!pour une demi-heure, en prenant toutes les 5’ de ..H00 à ..H25 inclus
      Nttraces=nb_fil!3*Nfichiersmoy!8h, à raison de 6 fichiers par heure

     ALLOCATE(tttraces(Nttraces))
      OPEN(63, FILE='arps.txt', FORM='formatted', STATUS='unknown', IOSTAT=istat)
      tttraces(1)=1!73!84!13!73!313!86400s, donner le n° fichier J1, 5h UTC (7h LST)
      !tttraces(2)=372!97!361
      !tttraces(3)=289!121!421
      WRITE(63,*)'Initialisation tttraces ok'
      DO i=1,Nfichiersmoy-1
        DO j=1,Nttraces/Nfichiersmoy
          tttraces(j+i*Nttraces/Nfichiersmoy)=tttraces(j)+i
        ENDDO
      ENDDO
      WRITE(63,*)tttraces
      CLOSE(63)

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
! Obtain the grid dimensions from input data.

!	WRITE(6,'(5x,a/)') 'Nom du fichier etat de bas et grille (binaire) fich.grb.. : '
!
!    READ(5,'(a)') grdbasfn

    grdbasfn = trim(directory_input) // trim(grdbasfn)
    hdmpfheader = trim(directory_input) // trim(hdmpfheader)

    lengbf = len_trim(grdbasfn)

    CALL get_dims_from_data(hinfmt,grdbasfn(1:lengbf),                    &
       nx,ny,nz,nzsoil,nstyps, ireturn)

  IF( ireturn /= 0 ) THEN
    PRINT*,'Problem occured when trying to get dimensions from data.'
    PRINT*,'Program stopped.'
    STOP
  END IF

  ! nstyp (COMMON de globcst.inc) n'etait jamais initialise (= 0) : binread
  ! et fix_stypfrct_nstyp depassaient alors les bornes de stypfrct.
  nstyp = nstyps

  WRITE(6,'(3(a,i5))') 'nx =',nx,', ny=',ny,', nz=',nz


!-----------------------------------------------------------------------
      allocate ( zpsoil( nx, ny, nzsoil),stat=istatus)	!Physical height coordinate defined at
                               ! w-point of the soil (m). 
      allocate ( qsoil_arps(nx,ny,nzsoil,0:nstyps),stat=istatus)	!Soil moisture (m**3/m**3) 
      allocate ( radswnet(nx,ny),stat=istatus)	!Net shortwave radiation 
      allocate ( radlwin(nx,ny),stat=istatus)	!Incoming longwave radiation 
      allocate ( x( nx),stat=istatus)
      allocate ( y( ny),stat=istatus)
      allocate ( zp( nx, ny, nz),stat=istatus)
      allocate ( z( nz),stat=istatus)
      allocate ( ubar( nx, ny, nz),stat=istatus)	! Base state u-velocity (m/s))
      allocate ( vbar( nx, ny, nz),stat=istatus)	! Base state v-velocity (m/s))
      allocate ( ptbar( nx, ny, nz),stat=istatus)	! Base state potential temperature (K))
      allocate ( pbar( nx, ny, nz),stat=istatus)	! Base state pressure (Pascal))
      allocate ( qvbar( nx, ny, nz),stat=istatus)	! Base state water vapor specific humidity (kg/kg))
      allocate ( polbar( nx, ny, nz),stat=istatus)	! Base state pollen concentration
      allocate ( u( nx, ny, nz),stat=istatus)	! Total u-velocity (m/s))
      allocate ( v( nx, ny, nz),stat=istatus)	! Total v-velocity (m/s))
      allocate ( w( nx, ny, nz),stat=istatus)	! Total w-velocity (m/s))
      allocate ( ptprt( nx, ny, nz),stat=istatus)	! Perturbation potential temperature (K))
      allocate ( pprt( nx, ny, nz),stat=istatus)	! Perturbation pressure (Pascal))
      allocate ( dudt( nx, ny, nz),stat=istatus)	! Perturbation pressure (Pascal))
      allocate ( dvdt( nx, ny, nz),stat=istatus)	! Perturbation pressure (Pascal))
      allocate ( dwdt( nx, ny, nz),stat=istatus)	! Perturbation pressure (Pascal))
      allocate ( dpdt( nx, ny, nz),stat=istatus)	! Perturbation pressure (Pascal))
      allocate ( dtdt( nx, ny, nz),stat=istatus)	! Perturbation pressure (Pascal))
      allocate ( dqdt( nx, ny, nz),stat=istatus)	! Perturbation pressure (Pascal))
      allocate ( dcdt( nx, ny, nz),stat=istatus)	! Perturbation pressure (Pascal))
      allocate ( uscal( nx, ny, nz),stat=istatus)	! Total u-velocity (m/s))
      allocate ( vscal( nx, ny, nz),stat=istatus)	! Total v-velocity (m/s))
      allocate ( wscal( nx, ny, nz),stat=istatus)	! Total w-velocity (m/s))
      allocate ( uscalcart( nx, ny, nz),stat=istatus)	! Total u-velocity (m/s))
      allocate ( vscalcart( nx, ny, nz),stat=istatus)	! Total u-velocity (m/s))
      allocate ( V_total( nx, ny, nz),stat=istatus)	! Total horizontal-velocity (m/s))
      allocate ( qv( nx, ny, nz),stat=istatus)	! Water vapor specific humidity (kg/kg))
      allocate ( pol( nx, ny, nz),stat=istatus)	! Pollen concentration
      allocate ( pol_source( nx, ny, nz),stat=istatus)	
      allocate ( pol_sed( nx, ny, nz),stat=istatus)	
      allocate ( pol_imp( nx, ny, nz),stat=istatus)	
      allocate ( pol_surf( nx, ny),stat=istatus)	
      allocate ( tke( nx, ny, nz),stat=istatus)	! Turbulent Kinetic Energy ((m/s))**2))
      allocate ( kmv( nx,ny,nz),stat=istatus)
      allocate ( kmh( nx,ny,nz),stat=istatus)
      allocate ( soiltyp( nx, ny, nstyps),stat=istatus)  ! Soil type
      allocate ( vegtyp( nx, ny),stat=istatus)	! Vegetation type
      allocate ( roufns( nx, ny),stat=istatus)	! Surface roughness
      allocate ( veg( nx, ny),stat=istatus)	        ! vegetation fraction
      allocate ( qvsfc( nx, ny),stat=istatus)	! Effective S. H. at the surface (kg/kg))
      allocate ( tsoil_arps( nx, ny,nzsoil,0:nstyps),stat=istatus)	! Deep soil temperature (K)) (in deep 1 m layer))
      allocate ( wetcanp( nx, ny,0:nstyps),stat=istatus)	! Canopy water amount
      allocate ( usflx( nx, ny),stat=istatus)	! Flux  a la surface
      allocate ( vsflx( nx, ny),stat=istatus)	! Flux  a la surface
      allocate ( ptsflx( nx, ny),stat=istatus)	! Flux de chaleur sensible a la surface
      allocate ( qvsflx( nx, ny),stat=istatus)	! Flux d'humidite a la surface
      allocate ( polsflx( nx, ny),stat=istatus)	! Pollen cocnentration a la surface
      allocate ( polsflx_3d( nx, ny,nz),stat=istatus)	! Pollen cocnentration a la surface
!-----------------------------------------------------------------------
      allocate(uprt   (nx,ny,nz),stat=istatus)
      allocate(vprt   (nx,ny,nz),stat=istatus)
      allocate(wprt   (nx,ny,nz),stat=istatus)
      allocate(qvprt  (nx,ny,nz),stat=istatus)
      allocate(polprt  (nx,ny,nz),stat=istatus)
      allocate(qc     (nx,ny,nz),stat=istatus)
      allocate(qr     (nx,ny,nz),stat=istatus)
      allocate(qi     (nx,ny,nz),stat=istatus)
      allocate(qs     (nx,ny,nz),stat=istatus)
      allocate(qh     (nx,ny,nz),stat=istatus)
      allocate(wbar   (nx,ny,nz),stat=istatus)
      allocate(rhobar (nx,ny,nz),stat=istatus)
      allocate(stypfrct(nx,ny,nstyps),stat=istatus)
      allocate(lai    (nx,ny),stat=istatus)
      allocate(snowdpth(nx,ny),stat=istatus)
      allocate(raing(nx,ny),stat=istatus)
      allocate(rainc(nx,ny),stat=istatus)
      allocate(prcrate(nx,ny,4),stat=istatus)
      allocate(radfrc(nx,ny,nz),stat=istatus)
      allocate(radsw (nx,ny),stat=istatus)
      allocate(rnflx (nx,ny),stat=istatus)
      allocate(tem1(nx,ny,nz),stat=istatus)
      allocate(tem2(nx,ny,nz),stat=istatus)
      allocate(tem3(nx,ny,nz),stat=istatus)
      allocate(tem4(nx,ny,nz),stat=istatus)
      allocate(tem5(nx,ny,nz),stat=istatus)
      allocate(pt(nx,ny,nz),stat=istatus)
      allocate(p(nx,ny,nz),stat=istatus)

      ALLOCATE (co2flx_3d(nx,ny,nz))
      ALLOCATE (shflx_3d(nx,ny,nz))
      ALLOCATE (latflx_3d(nx,ny,nz))
      ALLOCATE (rnflx_3d(nx,ny,nz))
      ALLOCATE (dragflx_3d(nx,ny,nz))
      ALLOCATE (as_veg_3d(nx,ny,nz))
!      ALLOCATE (pbldpth(nx,ny))
      ALLOCATE (TsC(nx,ny,nz),TsC_sun(nx,ny,nz),TsC_shade(nx,ny,nz))
      ALLOCATE (tsoil(nx,ny,nzsoil))
      ALLOCATE (qsoil(nx,ny,nzsoil))

      allocate ( j1( nx, ny, nz),stat=istatus)
      allocate ( j2( nx, ny, nz),stat=istatus)
      allocate ( j3( nx, ny, nz),stat=istatus)
      allocate ( j3inv( nx, ny, nz),stat=istatus)
      allocate ( nsqed( nx, ny, nz),stat=istatus)
      allocate ( rprntl( nx, ny, nz),stat=istatus)

      allocate ( uwsous( nx, ny, nz),stat=istatus)
      allocate ( vwsous( nx, ny, nz),stat=istatus)
      allocate ( wptsous( nx, ny, nz),stat=istatus)
      allocate ( wqvsous( nx, ny, nz),stat=istatus)
      allocate ( wpolsous( nx, ny, nz),stat=istatus)

      allocate(umoycts(nz,nb_fil),stat=istatus)
      allocate(vmoycts(nz,nb_fil),stat=istatus)
      allocate(thetamoycts(nz,nb_fil),stat=istatus)

      allocate(time_arps(nb_fil),stat=istatus)
      allocate(time_arps2(nb_fil),stat=istatus)

      allocate ( thetaxkl(nx,nz,nb_fil), stat=istatus )

IF (HETEROGENY.EQ.1) THEN
      allocate ( uxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( ucartxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( vcartxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( vxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( wxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( pxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( txkl(nx,nz,nb_fil), stat=istatus )
      allocate ( rhxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( t_3dmyr(nx,ny,nz), stat=istatus )
      allocate ( rh_3dmyr(nx,ny,nz), stat=istatus )
      allocate ( vpdxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( t2xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( rh2xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( ptxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( qvxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( polxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( u2xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( v2xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( w2xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( pt2xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( qv2xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( pol2xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( u3xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( v3xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( w3xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( pt3xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( qv3xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( pol3xkl(nx,nz,nb_fil), stat=istatus )
      !allocate ( u4xkl(nx,nz,nb_fil), stat=istatus )
      !allocate ( v4xkl(nx,nz,nb_fil), stat=istatus )
      !allocate ( w4xkl(nx,nz,nb_fil), stat=istatus )
      allocate ( uwsousxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( vwsousxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( wptsousxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( wqvsousxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( wpolsousxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( uwxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( vwxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( wptxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( wqvxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( wpolxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( ruwxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( rwptxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( rwqvxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( rwpolxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( shflxmoyxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( latflxmoyxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( co2flxmoyxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( rnflxmoyxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( dragflxmoyxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( tkemoyxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( zsurlxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( TsCxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( TsCsunxkl(nx,nz,nb_fil), stat=istatus )
      allocate ( TsCshadexkl(nx,nz,nb_fil), stat=istatus )
      allocate ( tsoilxkl(nx,nzsoil,nb_fil), stat=istatus )
      allocate ( qsoilxkl(nx,nzsoil,nb_fil), stat=istatus )
      thetaxkl=0.
      allocate ( ptmoymy(nz), stat=istatus )
      allocate ( qvmoymy(nz), stat=istatus )
ENDIF

IF(AUTOCORREL.EQ.1) THEN
      allocate(Ruu2d(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      !allocate(Rtt2d(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      !allocate(Rwt2d(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      allocate(Rww2d(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      !allocate(Rpp2d(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      !allocate(Rwu2d(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      !allocate(Ruul(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      !allocate(Rttl(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      !allocate(Rwwl(2*demi_largeur_zone+1,ny,height_max,Ncenters,Nxcorrel,Nkcorrel),stat=istatus)
      WRITE(*,*)"allocation of Rxx done"
      allocate(ufull(nx,ny,height_max,nb_fil),stat=istatus)
      allocate(wfull(nx,ny,height_max,nb_fil),stat=istatus)
      !allocate(pfull(nx,ny,nz,nb_fil),stat=istatus)
      !allocate(ptfull(nx,ny,nz,nb_fil),stat=istatus)
      WRITE(*,*)"allocation of xfull done"
      allocate(umoyt(nx,ny,height_max),stat=istatus)
      !allocate(ptprtmoyt(nx,ny,nz),stat=istatus)
      allocate(wmoyt(nx,ny,height_max),stat=istatus)
      !allocate(pprtmoyt(nx,ny,nz),stat=istatus)
      allocate(uprime2(nx,ny,height_max),stat=istatus)
      !allocate(ptprime2(nx,ny,nz),stat=istatus)
      allocate(wprime2(nx,ny,height_max),stat=istatus)
      !allocate(pprime2(nx,ny,nz),stat=istatus)
      WRITE(*,*)"full allocation done"
ENDIF
    ALLOCATE(ustar(nb_fil),wstar(nb_fil),wstarm(nb_fil),thetastar(nb_fil),thetavstar(nb_fil),zLobuk(nz,nb_fil),qvstar(nb_fil),polstar(nb_fil),max_ptgrad(nb_fil),max_qvgrad(nb_fil),max_polgrad(nb_fil),ptgrad(nz,nb_fil))


      umoycts=0.
      vmoycts=0.
      thetamoycts=0.
	rnflxmoytp_can = 0.
	shflxmoytp_can = 0.
	latflxmoytp_can = 0.
	co2flxmoytp_can = 0.
	tsurf=0
    ustar=0.
    wstar=0.
    wstarm=0.
    thetastar=0.
    thetavstar=0.
    zLobuk=0.
    qvstar=0.
    polstar=0.
    max_ptgrad=0.
    max_qvgrad=0.
    max_polgrad=0.
    ptgrad=0.
	  j1=0.
	  j2=0.
	  j3=0.

!-------------------------------------------------------------------------------

!
!	WRITE(*,*)'flat OR topo ?'
!
! 	READ(5,FMT='(A)') typ
!
!	WRITE(*,*)'Number of files for the time average ?'
!
!	READ(5,FMT='(I4)') nb_fil
!
!-----------------------------------------------------------------------

  CALL get_input_file_names(hinfmt,grdbasfn,hisfile,nb_fil,&
                            hdmpinopt,hdmpfheader,hdmpftrailer,&
                            tintv_dmpin,tbgn_dmpin,tend_dmpin,&
							nhisfile_max)

!-----------------------------------------------------------------------
!	Mise a zero des grandeurs var(k) servant a calculer les sommes

	uscal = 0.0
	vscal = 0.0
	wscal = 0.0
	V_total = 0.0
	usflx = 0.0
	vsflx = 0.0
	ptsflx = 0.0
	polsflx  = 0.0
	qvsflx  = 0.0
	pol  = 0.0
	pol_source  = 0.0
	pol_sed  = 0.0
	pol_imp  = 0.0
	pol_surf  = 0.0

IF (AUTOCORREL.EQ.1) THEN
    Ruu2d		= 0.0
    !Rtt2d		= 0.0
    !Rwt2d		= 0.0
    Rww2d		= 0.0
    !Rpp2d		= 0.0
    !Rwu2d		= 0.0
    !Ruul		= 0.0
    !Rttl		= 0.0
    !Rwwl		= 0.0
    ufull       = 0.0
    wfull       = 0.0
    !pfull       = 0.0
    !ptfull      = 0.0
    umoyt       = 0.0
    wmoyt       = 0.0
    !pprtmoyt    = 0.0
    !ptprtmoyt    = 0.0
    uprime2       = 0.0
    wprime2       = 0.0
    !pprime2    = 0.0
    !ptprime2    = 0.0

ENDIF



 IF (ANIMATION.EQ.1) THEN

    OPEN ( 77, FILE = 'animation_u.plt',&

          FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
    
    WRITE (77,*)'TITLE = "Animation"'

    WRITE (77,'(a)')'VARIABLES="X/H","Z/H","U", "V", "W"'

    OPEN ( 82, FILE = 'animation_plan.plt',&

          FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)

    WRITE (82,*)'TITLE = "Animation"'

    WRITE (82,'(a)')'VARIABLES="X/H","Y/H","U" "V" "W" "Ts"'

    OPEN ( 83, FILE = 'animation_plan_y.plt',&

          FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)

    WRITE (83,*)'TITLE = "Animation"'

    WRITE (83,'(a)')'VARIABLES="X/H","Z/H","u" "v" "w"'

    OPEN ( 84, FILE = 'animation_plan_yz.plt',&

          FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)

    WRITE (84,*)'TITLE = "Animation"'

    WRITE (84,'(a)')'VARIABLES="Y/H","Z/H","u" "v" "w"'

 ENDIF
! 	Pour chaque fichier lu, on somme point par point (pour moyenne

!	temporelle)

      allocate ( ventmoytp(nz,nb_fil),stat=istatus)		! 
      allocate ( vent2moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( umoytp(nz,nb_fil),stat=istatus)		! 
      allocate ( vmoytp(nz,nb_fil),stat=istatus)		! 
      allocate ( wmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( u2moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( v2moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( w2moytp(nz,nb_fil),stat=istatus)		!
      allocate ( p2moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( pt2moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( qv2moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( pol2moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( wpmoytp(nz,nb_fil),stat=istatus)		! 
      allocate ( u3moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( v3moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( w3moytp(nz,nb_fil),stat=istatus)		!
      allocate ( pt3moytp(nz,nb_fil),stat=istatus)		!
      allocate ( qv3moytp(nz,nb_fil),stat=istatus)		!
      allocate ( pol3moytp(nz,nb_fil),stat=istatus)		!
      allocate ( u4moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( v4moytp(nz,nb_fil),stat=istatus)		! 
      allocate ( w4moytp(nz,nb_fil),stat=istatus)		!
      allocate ( pt4moytp(nz,nb_fil),stat=istatus)		!
      allocate ( qv4moytp(nz,nb_fil),stat=istatus)		!
      allocate ( pol4moytp(nz,nb_fil),stat=istatus)		!
      allocate ( uvmoytp(nz,nb_fil),stat=istatus)		! 
      allocate ( uwmoytp(nz,nb_fil),stat=istatus)		! 
      allocate ( vwmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( wptmoytp(nz,nb_fil),stat=istatus)		!       
      allocate ( wqvmoytp(nz,nb_fil),stat=istatus)		!       
      allocate ( wpolmoytp(nz,nb_fil),stat=istatus)		!       
      allocate ( tkemoytp(nz,nb_fil),stat=istatus)		!      
      allocate ( ptmoytp(nz,nb_fil),stat=istatus)
      allocate ( pmoytp(nz,nb_fil),stat=istatus)
      allocate ( qvmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( polmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( uwsousmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( vwsousmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( wptsousmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( wqvsousmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( wpolsousmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( rnflxmoytp(nz,nb_fil,5),stat=istatus)		! Ajout d’une troisième dimension, avec trois indices : 
      allocate ( shflxmoytp(nz,nb_fil,5),stat=istatus)		! 1 c’est la moyenne inchangée sur tout le domaine 
      allocate ( latflxmoytp(nz,nb_fil,5),stat=istatus)		! 2 c’est la moyenne uniquement à x = txtraces(Nxtraces) (forêt)
      allocate ( co2flxmoytp(nz,nb_fil,5),stat=istatus)		! 3 c’est la moyenne uniquement à x = txtraces(1) (maïs)
      allocate ( TsCmoytp(nz,nb_fil,5),stat=istatus)		! 4 et 5 c’est pour les mêmes points en x, mais non moyennés sur y  
      allocate ( TsCsunmoytp(nz,nb_fil),stat=istatus)		!
      allocate ( TsCshademoytp(nz,nb_fil),stat=istatus)		!
      allocate ( tsoilmoytp(nzsoil,nb_fil),stat=istatus)		!
      allocate ( qsoilmoytp(nzsoil,nb_fil),stat=istatus)		!
      allocate ( rnflx2moytp(nz,nb_fil),stat=istatus)		!
      allocate ( shflx2moytp(nz,nb_fil),stat=istatus)		!
      allocate ( latflx2moytp(nz,nb_fil),stat=istatus)		!
      allocate ( co2flx2moytp(nz,nb_fil),stat=istatus)		!
      allocate ( TsC2moytp(nz,nb_fil),stat=istatus)		!
      allocate ( TsCsun2moytp(nz,nb_fil),stat=istatus)		!
      allocate ( TsCshade2moytp(nz,nb_fil),stat=istatus)		!
      allocate ( tsoil2moytp(nzsoil,nb_fil),stat=istatus)		!
      allocate ( qsoil2moytp(nzsoil,nb_fil),stat=istatus)		!

      allocate (shflx_vent_moytp(nz,nb_fil),shflx_w_moytp(nz,nb_fil),shflx_pt_moytp(nz,nb_fil),shflx_qv_moytp(nz,nb_fil),shflx_pol_moytp(nz,nb_fil),&
	            shflx_TsC_moytp(nz,nb_fil),shflx_tsoil_moytp(nz,nb_fil),shflx_qsoil_moytp(nz,nb_fil))

      allocate (latflx_vent_moytp(nz,nb_fil),latflx_w_moytp(nz,nb_fil),latflx_pt_moytp(nz,nb_fil),latflx_qv_moytp(nz,nb_fil),latflx_pol_moytp(nz,nb_fil),&
	            latflx_TsC_moytp(nz,nb_fil),latflx_tsoil_moytp(nz,nb_fil),latflx_qsoil_moytp(nz,nb_fil))

      allocate (co2flx_vent_moytp(nz,nb_fil),co2flx_w_moytp(nz,nb_fil),co2flx_pt_moytp(nz,nb_fil),co2flx_qv_moytp(nz,nb_fil),co2flx_pol_moytp(nz,nb_fil),&
	            co2flx_TsC_moytp(nz,nb_fil),co2flx_tsoil_moytp(nz,nb_fil),co2flx_qsoil_moytp(nz,nb_fil))

      allocate (TsC_vent_moytp(nz,nb_fil),TsC_w_moytp(nz,nb_fil),TsC_pt_moytp(nz,nb_fil),TsC_qv_moytp(nz,nb_fil),TsC_pol_moytp(nz,nb_fil),&
	            TsC_TsC_moytp(nz,nb_fil),TsC_tsoil_moytp(nz,nb_fil),TsC_qsoil_moytp(nz,nb_fil))
      
      allocate(rnflxmoytp_can(nb_fil,5),shflxmoytp_can(nb_fil,5),latflxmoytp_can(nb_fil,5),co2flxmoytp_can(nb_fil,5),tsurf(nb_fil,5),pbldpth_moytp(nb_fil))
      !cf definition de rnflxmoytp plus haut
      
      allocate (uwI(nx,nz,nb_fil),uwII(nx,nz,nb_fil),uwIII(nx,nz,nb_fil),uwIV(nx,nz,nb_fil),uwInb(nx,nz,nb_fil),uwIInb(nx,nz,nb_fil),uwIIInb(nx,nz,nb_fil),uwIVnb(nx,nz,nb_fil),&
               uwIm(nx,nz,nb_fil),uwIIm(nx,nz,nb_fil),uwIIIm(nx,nz,nb_fil),uwIVm(nx,nz,nb_fil),uwInbm(nx,nz,nb_fil),uwIInbm(nx,nz,nb_fil),uwIIInbm(nx,nz,nb_fil),uwIVnbm(nx,nz,nb_fil),&
               wtI(nx,nz,nb_fil),wtII(nx,nz,nb_fil),wtIII(nx,nz,nb_fil),wtIV(nx,nz,nb_fil),wtInb(nx,nz,nb_fil),wtIInb(nx,nz,nb_fil),wtIIInb(nx,nz,nb_fil),wtIVnb(nx,nz,nb_fil),&
               wtIm(nx,nz,nb_fil),wtIIm(nx,nz,nb_fil),wtIIIm(nx,nz,nb_fil),wtIVm(nx,nz,nb_fil),wtInbm(nx,nz,nb_fil),wtIInbm(nx,nz,nb_fil),wtIIInbm(nx,nz,nb_fil),wtIVnbm(nx,nz,nb_fil),&
               wqI(nx,nz,nb_fil),wqII(nx,nz,nb_fil),wqIII(nx,nz,nb_fil),wqIV(nx,nz,nb_fil),wqInb(nx,nz,nb_fil),wqIInb(nx,nz,nb_fil),wqIIInb(nx,nz,nb_fil),wqIVnb(nx,nz,nb_fil),&
               wqIm(nx,nz,nb_fil),wqIIm(nx,nz,nb_fil),wqIIIm(nx,nz,nb_fil),wqIVm(nx,nz,nb_fil),wqInbm(nx,nz,nb_fil),wqIInbm(nx,nz,nb_fil),wqIIInbm(nx,nz,nb_fil),wqIVnbm(nx,nz,nb_fil),&
               wcI(nx,nz,nb_fil),wcII(nx,nz,nb_fil),wcIII(nx,nz,nb_fil),wcIV(nx,nz,nb_fil),wcInb(nx,nz,nb_fil),wcIInb(nx,nz,nb_fil),wcIIInb(nx,nz,nb_fil),wcIVnb(nx,nz,nb_fil),&
               wcIm(nx,nz,nb_fil),wcIIm(nx,nz,nb_fil),wcIIIm(nx,nz,nb_fil),wcIVm(nx,nz,nb_fil),wcInbm(nx,nz,nb_fil),wcIInbm(nx,nz,nb_fil),wcIIInbm(nx,nz,nb_fil),wcIVnbm(nx,nz,nb_fil))



      ventmoytp = 0.		! 
      vent2moytp = 0.		! 
      umoytp = 0.		! 
      vmoytp = 0.		! 
      wmoytp = 0.		!
      u2moytp = 0.		! 
      v2moytp = 0.		! 
      w2moytp = 0.		!
      p2moytp = 0.		! 
      pt2moytp = 0.		! 
      qv2moytp = 0.		! 
      pol2moytp = 0.		! 
      wpmoytp = 0.		! 
      u3moytp = 0.		! 
      v3moytp = 0.		! 
      w3moytp = 0.		!
      pt3moytp = 0.		!
      qv3moytp = 0.		!
      pol3moytp = 0.		!
      u4moytp = 0.		! 
      v4moytp = 0.		! 
      w4moytp = 0.		!
      pt4moytp = 0.		!
      qv4moytp = 0.		!
      pol4moytp = 0.		!
      uvmoytp = 0.		! 
      uwmoytp = 0.		! 
      vwmoytp = 0.		!
      wptmoytp = 0.		!       
      wqvmoytp = 0.		!       
      wpolmoytp = 0.		!       
      tkemoytp = 0.		!      
      ptmoytp = 0.
      pmoytp = 0.
      qvmoytp = 0.		!
      polmoytp = 0.		!
      uwsousmoytp = 0.		!
      vwsousmoytp = 0.		!
      wptsousmoytp = 0.		!
      wqvsousmoytp = 0.		!
      wpolsousmoytp = 0.		!
      rnflxmoytp = 0.		!
      shflxmoytp = 0.		!
      latflxmoytp = 0.		!
      co2flxmoytp = 0.		!
      TsCmoytp = 0.		!
      TsCsunmoytp = 0.		!
      TsCshademoytp = 0.		!
      tsoilmoytp = 0.		!
      qsoilmoytp = 0.		!
      shflx2moytp = 0.		!
      latflx2moytp = 0.		!
      co2flx2moytp = 0.		!
      TsC2moytp = 0.		!
      TsCsun2moytp = 0.		!
      TsCshade2moytp = 0.		!
      tsoil2moytp = 0.		!
      qsoil2moytp = 0.		!

	  shflx_vent_moytp=0.
	  shflx_w_moytp=0.
	  shflx_pt_moytp=0.
	  shflx_qv_moytp=0.
	  shflx_pol_moytp=0.
	  shflx_TsC_moytp=0.
	  shflx_tsoil_moytp=0.
	  shflx_qsoil_moytp=0.
	  
	  latflx_vent_moytp=0.
	  latflx_w_moytp=0.
	  latflx_pt_moytp=0.
	  latflx_qv_moytp=0.
	  latflx_pol_moytp=0.
	  latflx_TsC_moytp=0.
	  latflx_tsoil_moytp=0.
	  latflx_qsoil_moytp=0.
	  
	  co2flx_vent_moytp=0.
	  co2flx_w_moytp=0.
	  co2flx_pt_moytp=0.
	  co2flx_qv_moytp=0.
	  co2flx_pol_moytp=0.
	  co2flx_TsC_moytp=0.
	  co2flx_tsoil_moytp=0.
	  co2flx_qsoil_moytp=0.
	  
	  TsC_vent_moytp=0.
	  TsC_w_moytp=0.
	  TsC_pt_moytp=0.
	  TsC_qv_moytp=0.
	  TsC_pol_moytp=0.
	  TsC_TsC_moytp=0.
	  TsC_tsoil_moytp=0.
	  TsC_qsoil_moytp=0.

     rnflxmoytp_can=0.
     shflxmoytp_can=0.
     latflxmoytp_can=0.
     co2flxmoytp_can=0.
     tsurf=0
     pbldpth_moytp=0.


      x=0.
	  y=0.
	  z=0.
	  zp=0.
      zpsoil=0.
      ubar=0.
      vbar=0.
      wbar=0.
      ptbar=0.
      pbar=0.
      rhobar=0.
      qvbar=0.
      polbar=0.

	  JtAir=0.
	  JqAir=0.
      
      uwI=0.
      uwII=0.
      uwIII=0.
      uwIV=0.
      uwInb=0.
      uwIInb=0.
      uwIIInb=0.
      uwIVnb=0.
      uwIm=0.
      uwIIm=0.
      uwIIIm=0.
      uwIVm=0.
      uwInbm=0.
      uwIInbm=0.
      uwIIInbm=0.
      uwIVnbm=0.

      wtI=0.
      wtII=0.
      wtIII=0.
      wtIV=0.
      wtInb=0.
      wtIInb=0.
      wtIIInb=0.
      wtIVnb=0.
      wtIm=0.
      wtIIm=0.
      wtIIIm=0.
      wtIVm=0.
      wtInbm=0.
      wtIInbm=0.
      wtIIInbm=0.
      wtIVnbm=0.

      wqI=0.
      wqII=0.
      wqIII=0.
      wqIV=0.
      wqInb=0.
      wqIInb=0.
      wqIIInb=0.
      wqIVnb=0.
      wqIm=0.
      wqIIm=0.
      wqIIIm=0.
      wqIVm=0.
      wqInbm=0.
      wqIInbm=0.
      wqIIInbm=0.
      wqIVnbm=0.

      wcI=0.
      wcII=0.
      wcIII=0.
      wcIV=0.
      wcInb=0.
      wcIInb=0.
      wcIIInb=0.
      wcIVnb=0.
      wcIm=0.
      wcIIm=0.
      wcIIIm=0.
      wcIVm=0.
      wcInbm=0.
      wcIInbm=0.
      wcIIInbm=0.
      wcIVnbm=0.

!-------------------------------------------------------------------------------
! LECTURE MuSICA
!-------------------------------------------------------------------------------

  CALL get_input_file_names_musica(hinfmt,grdbasfn,hisfile_musica,nb_fil,&
                            hdmpinopt,hdmpfheader,hdmpftrailer,&
                            tintv_dmpin,tbgn_dmpin,tend_dmpin,&
							nhisfile_max)

	ALLOCATE ( zpscal( nx,ny,nz))

	IF (MUSICA.EQ.1) THEN

       OPEN ( 33, FILE = 'input_musica.dat',FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
    ![CARO] ajout de variables pour musica
       WRITE (33,'(a)')'YEAR,JDAY,TIME,WIND,WIND-DIR,PRECIP,TAIR,QAIR,PRESS,SWDOWN,LWDOWN,CO2AIR,DELTA_13CO2_AIR,DELTA_CO18_AIR, DELTA_O18_AIR_VAP,DELTA_O18_RAINFALL,DELTA_DEUT_AIR_VAP, DELTA_DEUT_RAINFALL, WTDEPTH, USTAR, HSENS, ELAT, RNET, GSOIL, FCO2, SWC'
       WRITE (33,'(a)')',1-366,0-24,m/s,deg,mm/dt,C,g/kg,hPa,W/m2,W/m2,ppmv,W/m2,umol/m2/s,kg/m2,W/m2,umol/m2/s,kg/m2,m,m/s,W/m2,W/m2,W/m2,W/m2,umol/m2/s,kg/m2'

       OPEN ( 34, FILE = 'input_musica_sol.dat',FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
    
       WRITE (34,*)'YEAR,JDAY,TIME,Tsoil,Qsoil'
       WRITE (34,*)',1-366,0-24,K,m3/m3'
       
       ALLOCATE(vent_musica(nb_fil),dirvent_musica(nb_fil),pression_musica(nb_fil),temp_musica(nb_fil),qv_musica(nb_fil),&
                 co2_musica(nb_fil),radsw_musica(nb_fil),radlwin_musica(nb_fil))
       ALLOCATE(tsoil_musica(nzsoil,nb_fil),qsoil_musica(nzsoil,nb_fil))
    !        ALLOCATE(tsoil_musica2(nzsoil),qsoil_musica2(nzsoil)) ![CARO]
       vent_musica=0.
        dirvent_musica=0.
        pression_musica=0.
        temp_musica=0.
        qv_musica=0.
        co2_musica=0.
        radsw_musica=0.
        radlwin_musica=0.
        tsoil_musica=0.
        qsoil_musica=0.
    !        radsw_musica2=0. ! [CARO]
    !        radlwin_musica2=0. ! [CARO]
    !        tsoil_musica2=0. ! [CARO]
    !        qsoil_musica2=0. ! [CARO]

    ENDIF

    IF (SPECTRE.EQ.1) THEN
	nx2=(nx)/2;
	ny2=(ny)/2;
	ALLOCATE(krad(MMM,nz,nb_fil),spectre_rad_uu(MMM,nz,nb_fil),spectre_rad_vv(MMM,nz,nb_fil),spectre_rad_ww(MMM,nz,nb_fil),&
		spectre_rad_tt(MMM,nz,nb_fil),spectre_rad_qq(MMM,nz,nb_fil),spectre_rad_cc(MMM,nz,nb_fil),&
		spectre_rad_uw(MMM,nz,nb_fil),spectre_rad_wt(MMM,nz,nb_fil),spectre_rad_wq(MMM,nz,nb_fil),spectre_rad_wc(MMM,nz,nb_fil))
	ALLOCATE(kmoy(nx2,nz,nb_fil),spectre_moy_uu(nx2,nz,nb_fil),spectre_moy_vv(nx2,nz,nb_fil),spectre_moy_ww(nx2,nz,nb_fil),&
		spectre_moy_tt(nx2,nz,nb_fil),spectre_moy_qq(nx2,nz,nb_fil),spectre_moy_cc(nx2,nz,nb_fil),&
		spectre_moy_uw(nx2,nz,nb_fil),spectre_moy_wt(nx2,nz,nb_fil),spectre_moy_wq(nx2,nz,nb_fil),spectre_moy_wc(nx2,nz,nb_fil))
    ENDIF


    IF (WAVELET.EQ.1) THEN
        dx = x(2)-x(1)
	nx_tree=max(1,int(Hcanopee/dx))

        Pow2_sonic=int(log(nx*1.)/log(2.))
            
        Nscale=Pow2_sonic*nv
            
        N0h_new=int(2**Pow2_sonic/1.)
        N1h_new=int(2**Pow2_sonic/(nx_tree))

	block_0h=1
	block_1h=nx_tree
        
        ALLOCATE(log2_scale(Nscale,nz,nb_fil))
        ALLOCATE(log2_periode(Nscale,nz,nb_fil))
        ALLOCATE(COI_0h(N0h_new,nz,nb_fil),COI_1h(N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_uu(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_uu(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_uu(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_uu(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_vv(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_vv(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_vv(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_vv(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_ww(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_ww(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_ww(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_ww(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_tt(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_tt(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_tt(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_tt(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_qq(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_qq(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_qq(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_qq(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_cc(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_cc(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_cc(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_cc(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_uw(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_uw(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_uw(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_uw(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_wt(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_wt(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_wt(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_wt(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_wq(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_wq(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_wq(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_wq(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_0h_wc(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(spectre_wavelet_1h_wc(Nscale,N1h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_0h_wc(Nscale,N0h_new,nz,nb_fil))
	ALLOCATE(fspectre_wavelet_1h_wc(Nscale,N1h_new,nz,nb_fil))

    ENDIF
    


  !Modif Myrtille
  IF (HETEROGENY.EQ.1) THEN
  
  OPEN(96, FILE = "coupes_xz.plt", FORM = "formatted", STATUS = "unknown", IOSTAT = istat)
  WRITE(96,*)' TITLE="Coupes x-z à y = 80"'
  WRITE(96,'(a)')'VARIABLES= "x" "z" "u" "v" "uvect" "vvect" &
                  "w" "p" "pt" "qv" "pol" &
                  "TKE" "winddir" &
                  "uw" "wpt" "wqv" "wpol"'
  
  OPEN(97, FILE = 'coupes_xy_0.plt',FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
  WRITE(97,*)' TITLE="Coupes x-y à 392m au-dessus du sol"'
  WRITE(97,'(a)')'VARIABLES= "x" "y" "u" "v" "uvect" "vvect" &
                  "w" "p" "pt" "qv" "pol" &
                  "TKE" "winddir" &
                  "uw" "wpt" "wqv" "wpol"'

  OPEN(95, FILE = 'coupes_xy_1_fluxes.plt',FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
  WRITE(95,*)' TITLE="Coupes x-y à 31.5m au-dessus du sol"'
  WRITE(95,'(a)')'VARIABLES= "x" "y"&
                  "Hflxmus" "LEflxmus" "Rnflxmus"'
  
  OPEN(94, FILE = 'coupes_xy_1.plt',FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
  WRITE(94,*)' TITLE="Coupes x-y à 34.5m au-dessus du sol"'
  WRITE(94,'(a)')'VARIABLES= "x" "y"&
                  "u" "v" "uvect" "vvect"&
                  "w" "p" "pt" "qv" "pol" &
                  "TKE" "winddir" &
                  "uw" "wpt" "wqv" "wpol"'
  
  OPEN(98, FILE = 'coupes_xy_3.plt',FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
  WRITE(98,*)' TITLE="Coupes x-y à 10.5m au-dessus du sol"'
  WRITE(98,'(a)')'VARIABLES= "x" "y"&
                  "u" "v" "uvect" "vvect"&
                  "w" "p" "pt" "qv" "pol" &
                  "TKE" "winddir" &
                  "uw" "wpt" "wqv" "wpol"'

  OPEN(99, FILE = 'coupes_xy_2.plt',FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
  WRITE(99,*)' TITLE="Coupes x-y à 122m au-dessus du sol"'
  WRITE(99,'(a)')'VARIABLES= "x" "y" "u" "v" "uvect" "vvect"&
                  "w" "p" "pt" "qv" "pol" &
                  "TKE" "winddir" &
                  "uw" "wpt" "wqv" "wpol"'
 ENDIF
   !Fin modif

!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!*******************************************************************************
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!*******************************************************************************    
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!*******************************************************************************
	  DO l=1,nb_fil
!*******************************************************************************
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!*******************************************************************************
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!*******************************************************************************
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!*******************************************************************************
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------

      uprt=0.
      vprt=0.
      wprt=0.
      ptprt=0.
      pprt=0.
      qvprt=0.
      polprt=0.
      qc=0.
      qr=0.
      qi=0.
      qs=0.
      qh=0.
      pol=0.
      tke=0.
      kmh=0.
      kmv=0.
      stypfrct=0.
      lai=0.
      roufns=0.
      veg=0.
      tsoil=0.
      qsoil=0.
      wetcanp=0.
      snowdpth=0.
      raing=0.
      rainc=0.
      prcrate=0.
      radfrc=0.
      radsw=0.
      rnflx=0.
      radswnet=0.
      radlwin=0.
      usflx=0.
      vsflx=0.
      ptsflx=0.
      qvsflx=0.
      polsflx=0.
      pol_source=0.
      pol_sed=0.
      pol_imp=0.
      pol_surf=0.
      polsflx_3d=0.
	  dudt=0.
	  dvdt=0.
	  dwdt=0.
	  dpdt=0.
	  dtdt=0.
	  dqdt=0.
	  dcdt=0.
      tem1=0.
      tem2=0.
      tem3=0.


	    IF (hdmpinopt.eq.2) THEN

		 WRITE(6,'(5x,a/)') 'Nom du fichier historique fich.rs.. : '

         READ(5,'(a)')hisfile(l)

        ENDIF

        filename = hisfile(l)

		lenfil = len_trim(filename)


	  
        CALL dtaread(nx,ny,nz,nzsoil,nstyps,                              &
           hinfmt, nchin,grdbasfn,lengbf,                         &
		   filename,lenfil, time,                                 &
           x,y,z,zp,zpsoil, uprt ,vprt ,wprt ,ptprt, pprt ,             &
           qvprt, polprt,qc, qr, qi, qs, qh, pol,tke, kmh,kmv,                     &
           ubar, vbar, wbar, ptbar, pbar, rhobar, qvbar,polbar,                &
           soiltyp,stypfrct,vegtyp,lai,roufns,veg,                      &
           tsoil_arps,qsoil_arps,wetcanp,snowdpth,                                &
           raing,rainc,prcrate,                                         &
           radfrc,radsw,rnflx,radswnet,radlwin,                         &
           usflx,vsflx,ptsflx,qvsflx,polsflx,pol_source,                     &
		   pol_sed,pol_imp,pol_surf,polsflx_3d,                                   &
		   dudt,dvdt,dwdt,dpdt,dtdt,dqdt,dcdt,&

                 n_veg_layer,n_species_max,&

           ireturn, tem1, tem2, tem3)


	  
         curtim = time
         
         time_arps(l) = Hour+(curtim+minute*60.)/3600.
         time_arps2(l) = curtim

         print *,'### FILE, time ===',filename,time_arps(l),Hour,minute,curtim
         

    u = uprt + ubar

	v = vprt + vbar

	w = wprt

	qv = qvprt

	pt=ptprt

	p(1:nx-1,1:ny-1,1:nz-1)=pprt(1:nx-1,1:ny-1,1:nz-1)/rhobar(1:nx-1,1:ny-1,1:nz-1) !pascal/kg m-3=m2/s2

	p(nx,:,:) = p(nx-1,:,:)
	p(:,ny,:) = p(:,ny-1,:)
	p(:,:,nz) = p(:,:,nz-1)

	pol=polprt

	! JtAir, JqAir : stockage dans l'air entre le premier et le dernier fichier,
	! non defini avec un seul fichier (tend = tbgn : division par zero)
	IF ((l.eq.1).AND.(tend_dmpin > tbgn_dmpin)) THEN
	  DO k=2,kref
	  DO j=1,ny-1
	  DO i=1,nx-1
	   JtAir = JtAir - (ptbar(i,j,k)+ptprt(i,j,k))*rhobar(i,j,k)*(zp(i,j,k+1)-zp(i,j,k))/(tbgn_dmpin-tend_dmpin)
	   JqAir = JqAir - (qvbar(i,j,k)+qvprt(i,j,k))*rhobar(i,j,k)*(zp(i,j,k+1)-zp(i,j,k))/(tbgn_dmpin-tend_dmpin)
	  ENDDO
	  ENDDO
	  ENDDO
	ELSEIF ((l.eq.nb_fil).AND.(tend_dmpin > tbgn_dmpin)) THEN
	  DO k=2,kref
	  DO j=1,ny-1
	  DO i=1,nx-1
	   JtAir = JtAir + (ptbar(i,j,k)+ptprt(i,j,k))*rhobar(i,j,k)*(zp(i,j,k+1)-zp(i,j,k))/(tbgn_dmpin-tend_dmpin)
	   JqAir = JqAir + (qvbar(i,j,k)+qvprt(i,j,k))*rhobar(i,j,k)*(zp(i,j,k+1)-zp(i,j,k))/(tbgn_dmpin-tend_dmpin)
	  ENDDO
	  ENDDO
	  ENDDO
	ENDIF
	
!	Calcul de u,v,w aux points scalaires

    CALL avgx (u,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,uscal)

 	CALL avgy (v,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,vscal)

	CALL avgz (w,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,wscal)

	ALLOCATE ( xscal(nx))

	ALLOCATE ( yscal(ny))

	DO i=1,nx-1

      xscal(i)=(x(i)+x(i+1))*0.5

	ENDDO

	DO j=1,ny-1

	   yscal(j)=(y(j)+y(j+1))*0.5

	ENDDO

	CALL avgz (zp,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,zpscal)

        print *,'##### dx=',x(2)-x(1)

!-------------------------------------------------------------------------------
! LECTURE MuSICA
!-------------------------------------------------------------------------------

	IF (hdmpinopt.eq.2) THEN

		 WRITE(6,'(5x,a/)') 'Nom du fichier historique fich.rs.. : '

         READ(5,'(a)')hisfile_musica(l)

    ENDIF

    filename = hisfile_musica(l)

    inquire( file=trim(filename), exist=res )
    

    IF (res) THEN

    lenfil = len_trim(filename)

    open(unit=1000,file=filename,form='unformatted',                 &
        status='unknown',iostat=istat)

    write(6,'(1x,a,a)')'Read history particle data file ',filename

   READ(1000) truc
   READ(1000) tem1(:,1,1)
   READ(1000) tem1(1,:,1)
   READ(1000) nveg
   READ(1000) nzsoil
   READ(1000) tem1(:,:,1:nveg+1)
   READ(1000) tem1(:,:,1:nzsoil)
   READ(1000) as_veg_3d(:,:,1:nveg)
   READ(1000) tem1(:,:,1:nveg)
   READ(1000) tem1(:,:,1:nveg)
   READ(1000) tem1(:,:,1:nveg)
   READ(1000) tem1(:,:,1:nveg)
   READ(1000) tem1(:,:,1:nveg)
   READ(1000) tem1(:,:,1:nveg)
   READ(1000) co2flx_3d(:,:,1:nveg)!mol m-2 s-1
   READ(1000) rnflx_3d(:,:,1:nveg)
   READ(1000) shflx_3d(:,:,1:nveg)!W m-2
   READ(1000) latflx_3d(:,:,1:nveg)!W m-2
   READ(1000) tem1(:,:,1:nveg)
   READ(1000) TsC(:,:,1:nveg)
   READ(1000) TsC_sun(:,:,1:nveg)
   READ(1000) TsC_shade(:,:,1:nveg)
   READ(1000) tsoil(:,:,1:nzsoil)
   READ(1000) qsoil(:,:,1:nzsoil)
   
   close (1000)

! Modif Sylvain/Myrtille 05/09/23
! Ajouté car dans le modèle, dans sfcphy3d, subroutine canopy_output, 
!l’écriture du fichier remplace les 0 par des -9999, or ça fausse les flux à la lecture...
!L’idée derrière ce remplacement apparemment c’est pour bien voir quand c’est un 0 dû à
!l’absence d’arbres, plutôt que quand c’est un 0.000000000001 parce que les flux sont faibles.
!Mais du coup en faisant des moyennes avec des flux semi présents et semi absents, bah, c’est caca.

   where (co2flx_3d.eq.-9999.) co2flx_3d=0.
   where (rnflx_3d.eq.-9999.) rnflx_3d=0.
   where (shflx_3d.eq.-9999.) shflx_3d=0.
   where (latflx_3d.eq.-9999.) latflx_3d=0.
   where (as_veg_3d.eq.-9999.) as_veg_3d=0.
   where (TsC.eq.-9999.) TsC=0.
   where (TsC_sun.eq.-9999.) TsC_sun=0.
   where (TsC_shade.eq.-9999.) TsC_shade=0.

! Fin modif Sylvain 05/09/23

ELSE !If res==0, ie no mus file found
        print *,'No .mus files',trim(filename)
        nveg=1
        nzsoil=10
        co2flx_3d=0.
        rnflx_3d=0.
        shflx_3d=0.
        as_veg_3d=0.
        latflx_3d=0.
        TsC=0.
        TsC_sun=0.
        TsC_shade=0.
        tsoil=0.
        qsoil=0.

ENDIF !MuSICA filse not found

!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
    OPEN(80,file='hauteur.dat',form='formatted')

	DO k=1,nz
	 WRITE(80,*)zpscal(1,1,k)
	ENDDO
	
    CLOSE(80)

!-----------------------------------------------------------------------
!
! j1,j2,j3
!
!-----------------------------------------------------------------------

    CALL jacob(nx,ny,nz,x,y,z,zp,j1,j2,j3)

	DO k=1,nz-1
	DO j=1,ny-1
	DO i=1,nx-1
	j3inv(i,j,k) = 1.0/j3(i,j,k)
	ENDDO
	ENDDO
	ENDDO

!-----------------------------------------------------------------------
!
! rotation sur streamlines
!
!-----------------------------------------------------------------------

IF (ROTATION.EQ.1) THEN

  tem5=0.
	DO k=2,nz-1
    umoycts(k,l)=SUM(uscal(2:nx-1,2:ny-1,k))/((nx-2)*(ny-2))
    vmoycts(k,l)=SUM(vscal(2:nx-1,2:ny-1,k))/((nx-2)*(ny-2))
	  thetamoycts(k,l)=ATAN(vmoycts(k,l)/umoycts(k,l))

    ! AJOUT MYRTILLE, cf fonctions angleRotation et averageAngle dans statistiques.py sur Ysysinstru
    !IF (HETEROGENY.EQ.1) THEN
    DO i=1, nx-1
      DO j=1, ny-1
        tem5(i,j,k)=ATAN(vscal(i,j,k)/uscal(i,j,k))
        IF (ieee_is_nan(tem5(i,j,k))) THEN
                print *,"i, j, k",i,j,k
                print *,"vscal",vscal(i,j,k)
                print *,"uscal",uscal(i,j,k)
                print *,"atan",ATAN(vscal(i,j,k)/uscal(i,j,k))
        ENDIF
       ENDDO
      thetaxkl(i,k,l)=ATAN(SUM(SIN(tem5(i,2:ny-1,k)))/SUM(COS(tem5(i,2:ny-1,k)))) !pas besoin de diviser par le nombre de valeurs, ca s’annule
      
      !thetaxkl(i,k,l) = ATAN(SUM(vscal(i,2:ny-1,k))/(ny-2)/(SUM(uscal(i,2:ny-1,k))/(ny-2)))
    ENDDO
    !ENDIF
    ! FIN AJOUT


	ENDDO
    print *,'#### angle rotation canopy top = ',thetamoycts(kcorrel,l)*180/3.141592654

	uscalcart = uscal
	vscalcart = vscal

    ! rotation sur l'horizontale

print *,"uscal is nan before rotation?",ANY(ieee_is_nan(uscal))
print *,"vscal is nan before rotation?",ANY(ieee_is_nan(vscal))

    DO k=2,nz-1
    DO j=1,ny-1
    DO i=1,nx-1
    
   ! IF (HETEROGENY.EQ.1) THEN
	uscal(i,j,k) = uscalcart(i,j,k)*COS(thetaxkl(i,k,l))+vscalcart(i,j,k)*SIN(thetaxkl(i,k,l))
	vscal(i,j,k) = vscalcart(i,j,k)*COS(thetaxkl(i,k,l))-uscalcart(i,j,k)*SIN(thetaxkl(i,k,l))
!	ELSEIF (HETEROGENY.EQ.0) THEN
!    uscal(i,j,k) = uscalcart(i,j,k)*COS(thetamoycts(k,l))+vscalcart(i,j,k)*SIN(thetamoycts(k,l))
!	vscal(i,j,k) = vscalcart(i,j,k)*COS(thetamoycts(k,l))-uscalcart(i,j,k)*SIN(thetamoycts(k,l))
!    ENDIF

    END DO
    END DO
    END DO

print *,"thetaxkl",ANY(ieee_is_nan(thetaxkl))
print *,"uscal is nan after rotation?",ANY(ieee_is_nan(uscal))
print *,"vscal is nan after rotation?",ANY(ieee_is_nan(vscal))

    !rotation pour flux du sol, v on s'en fiche
    DO j=1,ny-1
    DO i=1,nx-1
        usflx(i,j) = usflx(i,j)*COS(thetaxkl(i,2,l))+vsflx(i,j)*SIN(thetaxkl(i,2,l))
    ENDDO
    ENDDO


   ELSE
        uscalcart=uscal
        vscalcart=vscal
   ENDIF
!
!-----------------------------------------------------------------------
!
!  Calculate the static stability parameter N squared (Brunt-Vaisala
!  frequency). The arrays tem1,tem2,tau11,tau12 are used as work
!  arrays for the following call.
!
!-----------------------------------------------------------------------
!
    nsqed = 0.
    rprntl = 0.

    CALL stabnsq(nx,ny,nz,                                              &
                 ptprt,pprt,qv,qc,qr,qi,qs,qh,ptbar,qvbar,pbar,         &
                 j3,j3inv,nsqed,tem1,tem2,tem3,tem4)

    CALL cftmix(nx,ny,nz,                                             &
           nsqed,zp,tke,rprntl,tem1)

!-----------------------------------------------------------------------
!
! height of PBL top
!
!-----------------------------------------------------------------------

!   CALL pbldepth(nx,ny,nz, u+ubar,v+vbar,w,ptprt,qv+qvbar,ptbar, zp,j3,shflx_tot,        &
!                  pbldpth,kcanopee)

    dx=x(2)-x(1)
    dy=y(2)-y(1)

	uwsous = 0.
	vwsous = 0.
	wptsous = 0.
	wqvsous = 0.
	wpolsous = 0.

	CALL SOUSMAILLE_momentum(nx,ny,nz,u,v,w,uscal,vscal,wscal,j1,j2,j3,dx,dy,dz,&
	                      kmv,uwsous,vwsous,&
	                      tem1,tem2,tem3,tem4)

	CALL SOUSMAILLE_scalaire(nx,ny,nz,pt,j1,j2,j3,dx,dy,dz,&
	                      kmv,rprntl,wptsous,&
	                      tem1,tem2,tem3,tem4)

	CALL SOUSMAILLE_scalaire(nx,ny,nz,qv,j1,j2,j3,dx,dy,dz,&
	                      kmv,rprntl,wqvsous,&
	                      tem1,tem2,tem3,tem4)

	CALL SOUSMAILLE_scalaire(nx,ny,nz,pol,j1,j2,j3,dx,dy,dz,&
	                      kmv,rprntl,wpolsous,&
	                      tem1,tem2,tem3,tem4)

!--------------------------------------------------------------------
! Impression animation avec tecplot
!--------------------------------------------------------------------

 IF (ANIMATION.EQ.1) THEN

    WRITE (77,*)'ZONE T="CHAMPS',l,'temps" I=', nx-1,'J=',nz-2
	j=50
	do k=2,nz-1
	do i=1,nx-1

       write(77,*) (xscal(i)-380.)/Hcanopee, zpscal(i,j,k)/Hcanopee,uscal(i,j,k),vscal(i,j,k),wscal(i,j,k) 

	enddo
	enddo


    !
    WRITE (83,*)'ZONE T="CHAMPS',l,'temps" I=', nx-1,'J=',39

    !	
	j=50
	do k=2,40
	do i=1,nx-1

       write(83,*) (xscal(i)-200.)/Hcanopee, zpscal(i,j,k)/Hcanopee,uscal(i,j,k), vscal(i,j,k), wscal(i,j,k) 

	enddo
	enddo

    WRITE (82,*)'ZONE T="top',l,'temps" I=', nx-1,'J=',ny-1
	
	k=nveg
	do j=1,ny-1
	do i=1,nx-1

       write(82,*) (xscal(i)-200.)/Hcanopee, yscal(j)/Hcanopee,uscal(i,j,k), vscal(i,j,k), wscal(i,j,k),TsC(i,j,k)
	enddo
	enddo

    WRITE (82,*)'ZONE T="mid',l,'temps" I=', nx-1,'J=',ny-1
	
	k=5
	do j=1,ny-1
	do i=1,nx-1

       write(82,*) (xscal(i)-200.)/Hcanopee, yscal(j)/Hcanopee,uscal(i,j,k), vscal(i,j,k), wscal(i,j,k),TsC(i,j,k)
	enddo
	enddo

    WRITE (82,*)'ZONE T="sol',l,'temps" I=', nx-1,'J=',ny-1
	
	k=2
	do j=1,ny-1
	do i=1,nx-1

       write(82,*) (xscal(i)-200.)/Hcanopee, yscal(j)/Hcanopee,uscal(i,j,k), vscal(i,j,k), wscal(i,j,k),tsoil(i,j,1)
	enddo
	enddo

	i=50
	do k=2,40
	do j=1,ny-1

       write(84,*) yscal(j)/Hcanopee, zpscal(i,j,k)/Hcanopee,uscal(i,j,k), vscal(i,j,k), wscal(i,j,k)
	enddo
	enddo


    !
    ! Open Instant_TS.plt and write the header information.
    ! 
      allocate (temm1(nx,ny),stat=istatus)
      allocate (temm2(nx,ny),stat=istatus)
      allocate (temm3(nx,ny),stat=istatus)
      allocate (temm4(nx,ny),stat=istatus)
      allocate (temm5(nx,ny),stat=istatus)
      allocate (temm6(nx,ny),stat=istatus)
      allocate (temm7(nx,ny),stat=istatus)

      temm1=0.
      temm2=0.
      temm3=0.
      temm4=0.
      temm5=0.
      temm6=0.
      temm7=0.

      write(zone_nb,'(I1)')int(l)
      filename = 'Champs2D_'//trim(zone_nb)//'.plt'//NULCHAR

      I = TECINI112('Champs2D'//NULCHAR, &
                    'x y tair ts u v w'//NULCHAR, &
                    filename, &
                    '.'//NULCHAR, &
                     0, &
                     Debug, &
                     VIsDouble)
    !  
    !  Make sure writing to file #1.
    !  
      III = 1
      I = TECFIL112(III)
    !  
    !  Write the zone header information for the finite-element zone.
    !  
      KMax      = 1
      SolTime   = 0.
      StrandID  = 0
      ParentZn = 0
      ShareConnectivity = 0
    
    DO kk=2,Nveg+1

      write(zone_nb,'(I3)')int(kk)
      title_zone = 'Zone '//trim(zone_nb)

      I = TECZNE112(trim(title_zone)//NULCHAR, &
                    0, &  ! FEORDERED
                    nx-1, & !
                    ny-1, & !
                    KMax, &
                    0, &
                    0, &
                    0, &
                    SolTime, &
                    StrandID, &
                    ParentZn, &
                    1, &
                    0, &
                    0, &
                    0, &
                    0, &
                    0, &
                    Null, &
                    Null, &
                    Null, &
                    ShareConnectivity)

      do ii=1,nx-1
      do jj=1,ny-1
         temm1(ii,jj)=xscal(ii)
         temm2(ii,jj)=yscal(jj)
         temm3(ii,jj)=ptbar(ii,jj,kk)+ptprt(ii,jj,kk)
         temm4(ii,jj)=TsC(ii,jj,kk)
         temm5(ii,jj)=uscal(ii,jj,kk)
         temm6(ii,jj)=vscal(ii,jj,kk)
         temm7(ii,jj)=wscal(ii,jj,kk)
      enddo
      enddo



      III       = (nx-1)*(ny-1)
      DIsDouble = 0

      I    = TECDAT_M999(III,temm1(1:(nx-1),1:(ny-1)),DIsDouble)
      I    = TECDAT_M999(III,temm2(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm3(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm4(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm5(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm6(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm7(1:nx-1,1:ny-1),DIsDouble)

    enddo

    write(zone_nb,'(I1)')int(l)
    filename = 'Champs2D_'//trim(zone_nb)//'.dat'//NULCHAR
    write(zone_nb,'(I4)')(ny-1)*5

    OPEN(11,file=filename,form='formatted')
    DO kk=2,Nveg+1
      do ii=1,nx-1
         write(11,'('//trim(zone_nb)//'F12.4)')(ptbar(ii,jj,kk)+ptprt(ii,jj,kk),jj=1,ny-1),(TsC(ii,jj,kk),jj=1,ny-1),(uscal(ii,jj,kk),jj=1,ny-1),(vscal(ii,jj,kk),jj=1,ny-1),(wscal(ii,jj,kk),jj=1,ny-1)
      enddo
    enddo
    CLOSE(11)

      I = TECEND112() 

      DEALLOCATE (temm1)
      DEALLOCATE (temm2)
      DEALLOCATE (temm3)
      DEALLOCATE (temm4)
      DEALLOCATE (temm5)
      DEALLOCATE (temm6)
      DEALLOCATE (temm7)

 ENDIF

!--------------------------------------------------------------------
!	DEALLOCATE ( xscal)
!	DEALLOCATE ( yscal)

!--------------------------------------------------------------------
! Ecriture de fichiers pour le calcul des spectres
!--------------------------------------------------------------------

 IF (SPECTRE.EQ.1) THEN

	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,uscal,uscal,MMM,krad(:,:,l),spectre_rad_uu(:,:,l),kmoy(:,:,l),spectre_moy_uu(:,:,l))
	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,vscal,vscal,MMM,krad(:,:,l),spectre_rad_vv(:,:,l),kmoy(:,:,l),spectre_moy_vv(:,:,l))
	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,wscal,wscal,MMM,krad(:,:,l),spectre_rad_ww(:,:,l),kmoy(:,:,l),spectre_moy_ww(:,:,l))
	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,pt,pt,MMM,krad(:,:,l),spectre_rad_tt(:,:,l),kmoy(:,:,l),spectre_moy_tt(:,:,l))
	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,qv,qv,MMM,krad(:,:,l),spectre_rad_qq(:,:,l),kmoy(:,:,l),spectre_moy_qq(:,:,l))
	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,pol,pol,MMM,krad(:,:,l),spectre_rad_cc(:,:,l),kmoy(:,:,l),spectre_moy_cc(:,:,l))

	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,uscal,wscal,MMM,krad(:,:,l),spectre_rad_uw(:,:,l),kmoy(:,:,l),spectre_moy_uw(:,:,l))
	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,wscal,pt,MMM,krad(:,:,l),spectre_rad_wt(:,:,l),kmoy(:,:,l),spectre_moy_wt(:,:,l))
	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,wscal,qv,MMM,krad(:,:,l),spectre_rad_wq(:,:,l),kmoy(:,:,l),spectre_moy_wq(:,:,l))
	CALL cospectrum(nx,ny,nz,nx2,ny2,dx,wscal,pol,MMM,krad(:,:,l),spectre_rad_wc(:,:,l),kmoy(:,:,l),spectre_moy_wc(:,:,l))
    
 ENDIF !spectre

IF (WAVELET.EQ.1) THEN

	ALLOCATE(spectre_wavelet_0h_temp(Nscale,N0h_new,ny))
	ALLOCATE(spectre_wavelet_1h_temp(Nscale,N1h_new,ny))
        ALLOCATE(log2_scale_temp(Nscale))
        ALLOCATE(log2_periode_temp(Nscale))
        ALLOCATE(COI_0h_temp(N0h_new),COI_1h_temp(N1h_new))
	DO k=2,nz-1
	DO j=2,ny-1

	CALL wavelet_spectrum(nx,DBLE(uscal(:,j,k)),DBLE(uscal(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	log2_scale(:,k,l)=log2_scale_temp(:)
	log2_periode(:,k,l)=log2_periode_temp(:)
	COI_0h(:,k,l)=COI_0h_temp(:)
	COI_1h(:,k,l)=COI_1h_temp(:)
	spectre_wavelet_0h_uu(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_uu(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(vscal(:,j,k)),DBLE(vscal(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_vv(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_vv(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(wscal(:,j,k)),DBLE(wscal(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_ww(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_ww(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(pt(:,j,k)),DBLE(pt(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_tt(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_tt(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(qv(:,j,k)),DBLE(qv(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_qq(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_qq(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(pol(:,j,k)),DBLE(pol(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_cc(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_cc(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(uscal(:,j,k)),DBLE(wscal(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_uw(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_uw(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(wscal(:,j,k)),DBLE(pt(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_wt(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_wt(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(wscal(:,j,k)),DBLE(qv(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_wq(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_wq(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)

	DO j=2,ny-1
	CALL wavelet_spectrum(nx,DBLE(wscal(:,j,k)),DBLE(pol(:,j,k)),DBLE(1./dx),nv,block_0h,block_1h,Nscale,N0h_new,N1h_new,wavname,&
		!OUTPUT
		spectre_wavelet_0h_temp(:,:,j),spectre_wavelet_1h_temp(:,:,j),&
		log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)
	ENDDO
	spectre_wavelet_0h_wc(:,:,k,l)=SUM(spectre_wavelet_0h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
	spectre_wavelet_1h_wc(:,:,k,l)=SUM(spectre_wavelet_1h_temp(:,:,2:ny-1),DIM=3)/(ny-2)
    ENDDO

	DEALLOCATE(spectre_wavelet_0h_temp)
	DEALLOCATE(spectre_wavelet_1h_temp)
	DEALLOCATE(log2_scale_temp,log2_periode_temp,COI_0h_temp,COI_1h_temp)


	DO k=2,nz-1
	DO it=1,Nscale-1
		fspectre_wavelet_0h_uu(it,:,k,l)=0.5*(spectre_wavelet_0h_uu(it,:,k,l)+spectre_wavelet_0h_uu(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_uu(it,:,k,l)=0.5*(spectre_wavelet_1h_uu(it,:,k,l)+spectre_wavelet_1h_uu(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_vv(it,:,k,l)=0.5*(spectre_wavelet_0h_vv(it,:,k,l)+spectre_wavelet_0h_vv(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_vv(it,:,k,l)=0.5*(spectre_wavelet_1h_vv(it,:,k,l)+spectre_wavelet_1h_vv(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_ww(it,:,k,l)=0.5*(spectre_wavelet_0h_ww(it,:,k,l)+spectre_wavelet_0h_ww(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_ww(it,:,k,l)=0.5*(spectre_wavelet_1h_ww(it,:,k,l)+spectre_wavelet_1h_ww(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_tt(it,:,k,l)=0.5*(spectre_wavelet_0h_tt(it,:,k,l)+spectre_wavelet_0h_tt(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_tt(it,:,k,l)=0.5*(spectre_wavelet_1h_tt(it,:,k,l)+spectre_wavelet_1h_tt(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_qq(it,:,k,l)=0.5*(spectre_wavelet_0h_qq(it,:,k,l)+spectre_wavelet_0h_qq(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_qq(it,:,k,l)=0.5*(spectre_wavelet_1h_qq(it,:,k,l)+spectre_wavelet_1h_qq(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_cc(it,:,k,l)=0.5*(spectre_wavelet_0h_cc(it,:,k,l)+spectre_wavelet_0h_cc(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_cc(it,:,k,l)=0.5*(spectre_wavelet_1h_cc(it,:,k,l)+spectre_wavelet_1h_cc(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_uw(it,:,k,l)=0.5*(spectre_wavelet_0h_uw(it,:,k,l)+spectre_wavelet_0h_uw(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_uw(it,:,k,l)=0.5*(spectre_wavelet_1h_uw(it,:,k,l)+spectre_wavelet_1h_uw(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_wt(it,:,k,l)=0.5*(spectre_wavelet_0h_wt(it,:,k,l)+spectre_wavelet_0h_wt(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_wt(it,:,k,l)=0.5*(spectre_wavelet_1h_wt(it,:,k,l)+spectre_wavelet_1h_wt(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_wq(it,:,k,l)=0.5*(spectre_wavelet_0h_wq(it,:,k,l)+spectre_wavelet_0h_wq(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_wq(it,:,k,l)=0.5*(spectre_wavelet_1h_wq(it,:,k,l)+spectre_wavelet_1h_wq(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_0h_wc(it,:,k,l)=0.5*(spectre_wavelet_0h_wc(it,:,k,l)+spectre_wavelet_0h_wc(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
		fspectre_wavelet_1h_wc(it,:,k,l)=0.5*(spectre_wavelet_1h_wc(it,:,k,l)+spectre_wavelet_1h_wc(it+1,:,k,l)) * &
			2.**(log2_periode(it,k,l)) / &
			(1./2.**(log2_periode(it,k,l))-1./2.**(log2_periode(it+1,k,l)))
	ENDDO
	ENDDO


ENDIF !wavelet

IF(AUTOCORREL.EQ.1) THEN
           
    !Stockage des valeurs complètes pour faire les calculs de (co)variance après avoir soustrait la moyenne
    !Attention c’est excessivement spatiophage, possible que grâce à xlarge et des petits domaines
    !Attention les indices sont decales pour replacer le trailing edge a la toute fin de la foret et avoir la continuite.

DO j=2,ny-1
DO k=2,height_max
   DO i=1,nx-500-1
      ufull(i,j,k,l) = uscal(i+500,j,k)
      wfull(i,j,k,l) = wscal(i+500,j,k)
      !pfull(:,:,:,l) = pprt(:,:,:)
      !ptfull(:,:,:,l) = ptprt(:,:,:)
      umoyt(i,j,k) = umoyt(i,j,k) + uscal(i+500,j,k)
      wmoyt(i,j,k) = wmoyt(i,j,k) + wscal(i+500,j,k)
   ENDDO
   DO i=nx-500,nx-500+1 !pour eviter la bande de nan due aux bords, ca marche pas quand meme
      ufull(i,j,k,l) = uscal(2,j,k)
      wfull(i,j,k,l) = wscal(2,j,k)
      umoyt(i,j,k) = umoyt(i,j,k) + uscal(2,j,k)
      wmoyt(i,j,k) = wmoyt(i,j,k) + wscal(2,j,k) 
   ENDDO
   DO i=nx-500+1,nx
      ufull(i,j,k,l) = uscal(i-(nx-500),j,k)
      wfull(i,j,k,l) = wscal(i-(nx-500),j,k)
      umoyt(i,j,k) = umoyt(i,j,k) + uscal(i-(nx-500),j,k)
      wmoyt(i,j,k) = wmoyt(i,j,k) + wscal(i-(nx-500),j,k)
   ENDDO
ENDDO
ENDDO


!DO j=2,ny-1
!DO k=2,height_max
!   DO i=2,nx-1sor
!      ufull(i,j,k,l) = uscal(i,j,k)
!      wfull(i,j,k,l) = wscal(i,j,k)
!      !pfull(:,:,:,l) = pprt(:,:,:)
!      !ptfull(:,:,:,l) = ptprt(:,:,:)
!      umoyt(i,j,k) = umoyt(i,j,k) + uscal(i,j,k)
!      wmoyt(i,j,k) = wmoyt(i,j,k) + wscal(i,j,k)
!   ENDDO
!ENDDO
!ENDDO

ENDIF

 !Ajout Myrtille 18/04/24 pour debug les wavelets quand plusieurs fichiers dans la boucle l
!DEALLOCATE ( xscal )
!DEALLOCATE ( yscal )


!--------------------------------------------------------------------

	CALL STATISTIQUE(nx,ny,nz,nzsoil,uscal,vscal,wscal,&

!            !modification myrtille
!            l,nb_fil,Nttraces,time_arps,tttraces,&
            Nxtraces,txtraces,&
!            !fin modification
  
            p,pt,qv,pol,tke,shflx_3d,latflx_3d,co2flx_3d,rnflx_3d,&
	           TsC,TsC_sun,TsC_shade,tsoil,qsoil,&
	           uwsous,vwsous,wptsous,wqvsous,wpolsous,&
			   ventmoytp(:,l),vent2moytp(:,l),&
	           umoytp(:,l),vmoytp(:,l),wmoytp(:,l),pmoytp(:,l),ptmoytp(:,l),qvmoytp(:,l),polmoytp(:,l),&
			   u2moytp(:,l),v2moytp(:,l),w2moytp(:,l),p2moytp(:,l),pt2moytp(:,l),qv2moytp(:,l),pol2moytp(:,l),&
			   u3moytp(:,l),v3moytp(:,l),w3moytp(:,l),pt3moytp(:,l),qv3moytp(:,l),pol3moytp(:,l),&
			   u4moytp(:,l),v4moytp(:,l),w4moytp(:,l),pt4moytp(:,l),qv4moytp(:,l),pol4moytp(:,l),&
			   uvmoytp(:,l),uwmoytp(:,l),vwmoytp(:,l),wpmoytp(:,l),wptmoytp(:,l),wqvmoytp(:,l),wpolmoytp(:,l),&
			   tkemoytp(:,l),shflxmoytp(:,l,:),latflxmoytp(:,l,:),co2flxmoytp(:,l,:),rnflxmoytp(:,l,:),&
			   shflx2moytp(:,l),latflx2moytp(:,l),co2flx2moytp(:,l),rnflx2moytp(:,l),&
	           TsCmoytp(:,l,:),TsCsunmoytp(:,l),TsCshademoytp(:,l),tsoilmoytp(:,l),qsoilmoytp(:,l),&
	           TsC2moytp(:,l),TsCsun2moytp(:,l),TsCshade2moytp(:,l),tsoil2moytp(:,l),qsoil2moytp(:,l),&
			   uwsousmoytp(:,l),vwsousmoytp(:,l),wptsousmoytp(:,l),wqvsousmoytp(:,l),wpolsousmoytp(:,l),&

			   shflx_vent_moytp(:,l),shflx_w_moytp(:,l),shflx_pt_moytp(:,l),shflx_qv_moytp(:,l),shflx_pol_moytp(:,l),&
	           shflx_TsC_moytp(:,l),shflx_tsoil_moytp(:,l),shflx_qsoil_moytp(:,l),&
			   
			   latflx_vent_moytp(:,l),latflx_w_moytp(:,l),latflx_pt_moytp(:,l),latflx_qv_moytp(:,l),latflx_pol_moytp(:,l),&
	           latflx_TsC_moytp(:,l),latflx_tsoil_moytp(:,l),latflx_qsoil_moytp(:,l),&
			   
			   co2flx_vent_moytp(:,l),co2flx_w_moytp(:,l),co2flx_pt_moytp(:,l),co2flx_qv_moytp(:,l),co2flx_pol_moytp(:,l),&
	           co2flx_TsC_moytp(:,l),co2flx_tsoil_moytp(:,l),co2flx_qsoil_moytp(:,l), &
			   
			   TsC_vent_moytp(:,l),TsC_w_moytp(:,l),TsC_pt_moytp(:,l),TsC_qv_moytp(:,l),TsC_pol_moytp(:,l),&
	           TsC_TsC_moytp(:,l),TsC_tsoil_moytp(:,l),TsC_qsoil_moytp(:,l), &
        
               uwI(:,:,l),uwII(:,:,l),uwIII(:,:,l),uwIV(:,:,l),uwInb(:,:,l),uwIInb(:,:,l),uwIIInb(:,:,l),uwIVnb(:,:,l),&
               uwIm(:,:,l),uwIIm(:,:,l),uwIIIm(:,:,l),uwIVm(:,:,l),uwInbm(:,:,l),uwIInbm(:,:,l),uwIIInbm(:,:,l),uwIVnbm(:,:,l),&
               wtI(:,:,l),wtII(:,:,l),wtIII(:,:,l),wtIV(:,:,l),wtInb(:,:,l),wtIInb(:,:,l),wtIIInb(:,:,l),wtIVnb(:,:,l),&
               wtIm(:,:,l),wtIIm(:,:,l),wtIIIm(:,:,l),wtIVm(:,:,l),wtInbm(:,:,l),wtIInbm(:,:,l),wtIIInbm(:,:,l),wtIVnbm(:,:,l),&
               wqI(:,:,l),wqII(:,:,l),wqIII(:,:,l),wqIV(:,:,l),wqInb(:,:,l),wqIInb(:,:,l),wqIIInb(:,:,l),wqIVnb(:,:,l),&
               wqIm(:,:,l),wqIIm(:,:,l),wqIIIm(:,:,l),wqIVm(:,:,l),wqInbm(:,:,l),wqIInbm(:,:,l),wqIIInbm(:,:,l),wqIVnbm(:,:,l),&
               wcI(:,:,l),wcII(:,:,l),wcIII(:,:,l),wcIV(:,:,l),wcInb(:,:,l),wcIInb(:,:,l),wcIIInb(:,:,l),wcIVnb(:,:,l),&
               wcIm(:,:,l),wcIIm(:,:,l),wcIIIm(:,:,l),wcIVm(:,:,l),wcInbm(:,:,l),wcIInbm(:,:,l),wcIIInbm(:,:,l),wcIVnbm(:,:,l) &
			   
			   )

	IF (MUSICA.EQ.1) THEN

       point_mesure = 25.0 !41.5 ! [CARO]

	   DO k=2,nz-1
	      IF ((zpscal(1,1,k).ge.point_mesure).AND.(zpscal(1,1,k-1).lt.point_mesure)) THEN
		    DO j=1,ny-1
		    DO i=1,nx-1
      	        vent_musica(l) = vent_musica(l) + &
      			      ((zpscal(1,1,k)-point_mesure)*SQRT(uscal(i,j,k-1)**2+vscal(i,j,k-1)**2+wscal(i,j,k-1)**2) + &
      				  (point_mesure-zpscal(1,1,k-1))*SQRT(uscal(i,j,k)**2+vscal(i,j,k)**2+wscal(i,j,k)**2))&
      				  /(zpscal(1,1,k)-zpscal(1,1,k-1))
      	        dirvent_musica(l) = dirvent_musica(l) + MOD(ATAN2(&
      			      ((zpscal(1,1,k)-point_mesure)*uscal(i,j,k-1) + &
      				  (point_mesure-zpscal(1,1,k-1))*uscal(i,j,k))&
      				  /(zpscal(1,1,k)-zpscal(1,1,k-1)) , &
      			      ((zpscal(1,1,k)-point_mesure)*vscal(i,j,k-1) + &
      				  (point_mesure-zpscal(1,1,k-1))*vscal(i,j,k))&
      				  /(zpscal(1,1,k)-zpscal(1,1,k-1)) ),2*3.141592654)*180./3.141592654  !angle in degree, 0 to 360

      	        pression_musica(l) = pression_musica(l) + &
      			      ((zpscal(1,1,k)-point_mesure)*(pbar(i,j,k-1)+pprt(i,j,k-1)*rhobar(i,j,k-1)) + &
      				  (point_mesure-zpscal(1,1,k-1))*(pbar(i,j,k)+pprt(i,j,k)*rhobar(i,j,k)))&
      				  /(zpscal(1,1,k)-zpscal(1,1,k-1))
      	        temp_musica(l) = temp_musica(l) + &
      			      ((zpscal(1,1,k)-point_mesure)*(ptbar(i,j,k-1)+ptprt(i,j,k-1)) + &
      				  (point_mesure-zpscal(1,1,k-1))*(ptbar(i,j,k)+ptprt(i,j,k)))&
      				  /(zpscal(1,1,k)-zpscal(1,1,k-1))
      	        qv_musica(l) = qv_musica(l) + &
      			      ((zpscal(1,1,k)-point_mesure)*(qvbar(i,j,k-1)+qvprt(i,j,k-1)) + &
      				  (point_mesure-zpscal(1,1,k-1))*(qvbar(i,j,k)+qvprt(i,j,k)))&
      				  /(zpscal(1,1,k)-zpscal(1,1,k-1))
      	        co2_musica(l) = co2_musica(l) + &
      			      ((zpscal(1,1,k)-point_mesure)*(polbar(i,j,k-1)+polprt(i,j,k-1)) + &
      				  (point_mesure-zpscal(1,1,k-1))*(polbar(i,j,k)+polprt(i,j,k)))&
      				  /(zpscal(1,1,k)-zpscal(1,1,k-1))
                        !                  radsw_musica = radsw_musica + radsw(i,j)
                        !                  radlwin_musica = radlwin_musica + radlwin(i,j)
                        !                  tsoil_musica(:) = tsoil_musica(:) + tsoil(i,j,:)
                        !                  qsoil_musica(:) = qsoil_musica(:) + qsoil(i,j,:)
			ENDDO
			ENDDO
		  ENDIF
	   ENDDO
! [CARO]
                DO j=1,ny-1
                DO i=1,nx-1
      !              radsw_musica = radsw_musica + radsw(i,j)
      !              radlwin_musica = radlwin_musica + radlwin(i,j)
      tsoil_musica(:,l) = tsoil_musica(:,l) + tsoil(i,j,:)
      qsoil_musica(:,l) = qsoil_musica(:,l) + qsoil(i,j,:)
                  ENDDO
                  ENDDO
radsw_musica(l) = SUM(radsw(1:nx-1,1:ny-1))
radlwin_musica(l) = SUM(radlwin(1:nx-1,1:ny-1))
![\CARO]


IF (l.eq.1) THEN
OPEN ( 12, FILE = 'as_veg.plt', FORM = 'formatted')

        WRITE (12,*)' TITLE = "As_veg"'
        WRITE (12,'(a)')'VARIABLES="x" "z" "as_veg"'
        WRITE(12,*) 'ZONE T="temps=',0,'", I=',nx-3,'J=',nz-1

        DO k=1,nz-1
        DO i=2,nx-2
                write(12,*) 0.5*(x(i)+x(i+1)),zpscal(1,1,k),SUM(as_veg_3d(i,2:ny-1,k))/(ny-2)
        ENDDO
        ENDDO
        write(*,*)as_veg_3d(3,3,1:13)
CLOSE (12)
ENDIF

dragflx_3d(:,:,:) = as_veg_3d(:,:,:) / (1 + pi/2) * 0.2 * uscal(:,:,:) * SQRT(uscal(:,:,:)**2+vscal(:,:,:)**2+wscal(:,:,:)**2)*rhobar(:,:,:)
!0.2 c'est Cd, voir dans init3d comment af_veg est defini a partir de as_veg

       vent_musica(l) = vent_musica(l)/((nx-1)*(ny-1))
       dirvent_musica(l) = dirvent_musica(l)/((nx-1)*(ny-1))
       pression_musica(l) = pression_musica(l)/((nx-1)*(ny-1))
       temp_musica(l) = temp_musica(l)/((nx-1)*(ny-1))
       qv_musica(l) = qv_musica(l)/((nx-1)*(ny-1))
       co2_musica(l) = co2_musica(l)/((nx-1)*(ny-1))
       radsw_musica(l) = radsw_musica(l)/((nx-1)*(ny-1))
       radlwin_musica(l) = radlwin_musica(l)/((nx-1)*(ny-1))
       tsoil_musica(:,l) = tsoil_musica(:,l)/((nx-1)*(ny-1))-273.15
       qsoil_musica(:,l) = qsoil_musica(:,l)/((nx-1)*(ny-1))
!       radsw_musica2 = radsw_musica2/((nx-1)*(ny-1)) ![CARO]
!       radlwin_musica2 = radlwin_musica2/((nx-1)*(ny-1)) ![CARO]
!       tsoil_musica2 = tsoil_musica2/((nx-1)*(ny-1))-273.15 ![CARO]
!       qsoil_musica2 = qsoil_musica2/((nx-1)*(ny-1)) ![CARO]

	   HH = Hour+int((curtim+minute*60.)/3600.) 
       mm = nint(((curtim+minute*60.)/3600.-int((curtim+minute*60)/3600.))*60.)
       HHmm = HH*100+mm

       CALL julday( year, month, day, jday )         ! Get the Julian day
! [CARO] ajout de valeurs manquantes -9999.
	   WRITE(33,'(I4,1(",",I4),24(",",F14.8))')YEAR,JDAY,HH+MM/60.,vent_musica(l),dirvent_musica(l),0.,&
	         temp_musica(l)*(1.0E5/pression_musica(l))**(-287./1004.)-273.15,qv_musica(l)*1000.,pression_musica(l)/100.,&
                 radsw_musica(l),radlwin_musica(l),co2_musica(l), -9999., -9999., -9999., -9999., -9999., -9999., -1.4, -9999., -9999., -9999., -9999., -9999., -9999., -9999.

	   WRITE(34,'(I4,1(",",I4),21(",",F14.8))')YEAR,JDAY,HH+MM/60.,tsoil_musica(:,l),qsoil_musica(:,l)

!write(*,*) '[CARO]'
!write(*,*) zpsoil(1,1,1:nzsoil)
!write(*,*) tsoil_musica(:)
!write(*,*) tsoil_musica2(:)
!write(*,*) tsoil_musica2(:)+273.15
!write(*,*) qsoil_musica(:)
!write(*,*) qsoil_musica2(:)
!write(*,*) radsw_musica,radsw_musica2
!write(*,*) radlwin_musica,radlwin_musica2
!write(*,*) '[\CARO]'



       !print *,'#######',MOD(ATAN2(5.,0.),2*3.141592654)*180./3.141592654,dirvent_musica
	ENDIF   


!----------------------------------------------------------------------!
!
!            MYRTILLE : création tableaux moyennes sur y               !
!
!----------------------------------------------------------------------!

IF (HETEROGENY.EQ.1) THEN
DO i=2,nx-1
DO j=2,ny-1
DO k=1,nz-1
t_3dmyr(i,j,k) = (pt(i,j,k) + ptbar(i,j,k)) * &
                 (((p(i,j,k) + pbar(i,j,k))/100000)**0.287) - 273.15
rh_3dmyr(i,j,k) = (qv(i,j,k) + qvbar(i,j,k)) * 101325 / &
                 (qv(i,j,k) + qvbar(i,j,k) * 0.378 + 0.622) / &
                 (610.70 * 10**(7.5 * t_3dmyr(i,j,k) / (237.3 + t_3dmyr(i,j,k)))) * 100
ENDDO
ENDDO
ENDDO


    DO i=2, nx-1
      DO k=1, nz-1
        !C'est degueu comme facon de faire maintenant qu'on ne regarde que
        !la dimension spatiale il faudrait juste faire une var sans dim temporelle
        !et sommer a chaque pas de temps dans la meme var.
        uxkl(i,k,l) = SUM(uscal(i,2:ny-1,k))
        ucartxkl(i,k,l) = SUM(uscalcart(i,2:ny-1,k))
        vcartxkl(i,k,l) = SUM(vscalcart(i,2:ny-1,k))
        vxkl(i,k,l) = SUM(vscal(i,2:ny-1,k))
        wxkl(i,k,l) = SUM(wscal(i,2:ny-1,k))
        pxkl(i,k,l) = SUM(p(i,2:ny-1,k))
        ptxkl(i,k,l) = SUM(pt(i,2:ny-1,k))
        qvxkl(i,k,l) = SUM(qv(i,2:ny-1,k))
       !Tair: ptot = p+pbar, Tair=pttot * (ptot/100000)^0.287 - 273.15
       !RH = e / esat * 100, avec esat = 610.70 * 10^(7.5 * Tair / (237.3 + Tair)) et e = qvtot * 101325 / (qvtot * 0.378 + 0.622)
        !vpd = esat * (1-RH/100)
        txkl(i,k,l) = SUM(t_3dmyr(i,2:ny-1,k))
        rhxkl(i,k,l) = SUM(rh_3dmyr(i,2:ny-1,k))
        vpdxkl(i,k,l) = SUM((610.70 * 10**(7.5 * t_3dmyr(i,j,k) / (237.3 + t_3dmyr(i,j,k))))*(1-rh_3dmyr(i,2:ny-1,k)/100))
        t2xkl(i,k,l) = SUM(t_3dmyr(i,2:ny-1,k)**2)
        rh2xkl(i,k,l) = SUM(rh_3dmyr(i,2:ny-1,k)**2)
        polxkl(i,k,l) = SUM(pol(i,2:ny-1,k))
        !thetaxkl(i,k,l) calculé en début (à "IF (ROTATION.EQ.1) THEN", avant que uscal ne soit réalloué)
        !Calcul des variances
        u2xkl(i,k,l) = SUM((uscal(i,2:ny-1,k))**2)
        v2xkl(i,k,l) = SUM((vscal(i,2:ny-1,k))**2)
        w2xkl(i,k,l) = SUM((wscal(i,2:ny-1,k))**2)
        pt2xkl(i,k,l) = SUM((pt(i,2:ny-1,k))**2)
        qv2xkl(i,k,l) = SUM((qv(i,2:ny-1,k))**2)
        pol2xkl(i,k,l) = SUM((pol(i,2:ny-1,k))**2)
        !Calcul des skewness normalisées par les variances à la puissance 3/2
        u3xkl(i,k,l) = SUM(uscal(i,2:ny-1,k)**3)
        v3xkl(i,k,l) = SUM(vscal(i,2:ny-1,k)**3)
        w3xkl(i,k,l) = SUM(wscal(i,2:ny-1,k)**3)
        pt3xkl(i,k,l) = SUM(pt(i,2:ny-1,k)**3)
        qv3xkl(i,k,l) = SUM(qv(i,2:ny-1,k)**3)
        pol3xkl(i,k,l) = SUM(pol(i,2:ny-1,k)**3)
        !Calcul des écarts-types normalisés par la moyenne locale
        !u2xkl(i,k,l) = SQRT(SUM((uscal(i,2:ny-1,k)-uxkl(i,k,l))**2))/(ny-2)/uxkl(i,k,l)
        !v2xkl(i,k,l) = SQRT(SUM((vscal(i,2:ny-1,k)-vxkl(i,k,l))**2))/(ny-2)/vxkl(i,k,l)
        !w2xkl(i,k,l) = SQRT(SUM((wscal(i,2:ny-1,k)-wxkl(i,k,l))**2))/(ny-2)/wxkl(i,k,l)
        !pt2xkl(i,k,l) = SQRT(SUM((pt(i,2:ny-1,k)-ptxkl(i,k,l))**2))/(ny-2)/ptxkl(i,k,l)
        !qv2xkl(i,k,l) = SQRT(SUM((qv(i,2:ny-1,k)-qvxkl(i,k,l))**2))/(ny-2)/qvxkl(i,k,l)
        !pol2xkl(i,k,l) = SQRT(SUM((pol(i,2:ny-1,k)-polxkl(i,k,l))**2))/(ny-2)/polxkl(i,k,l)
        !Calcul des kurtosis (à normaliser par quoi ?)
        !u4xkl(i,k,l) = SUM((uscal(i,2:ny-1,k)-uxkl(i,k,l))**4)/(ny-2)
        !v4xkl(i,k,l) = SUM((vscal(i,2:ny-1,k)-vxkl(i,k,l))**4)/(ny-2)
        !w4xkl(i,k,l) = SUM((wscal(i,2:ny-1,k)-wxkl(i,k,l))**4)/(ny-2)
        !Calcul des flux (sous-maille et flux totaux)
        uwsousxkl(i,k,l) = SUM(uwsous(i,2:ny-1,k))
        vwsousxkl(i,k,l) = SUM(vwsous(i,2:ny-1,k))
        wptsousxkl(i,k,l) = SUM(wptsous(i,2:ny-1,k))
        wqvsousxkl(i,k,l) = SUM(wqvsous(i,2:ny-1,k))
        wpolsousxkl(i,k,l) = SUM(wpolsous(i,2:ny-1,k))
        uwxkl(i,k,l) = SUM((uscal(i,2:ny-1,k))*(wscal(i,2:ny-1,k)))
        vwxkl(i,k,l) = SUM((vscal(i,2:ny-1,k))*(wscal(i,2:ny-1,k)))
        wptxkl(i,k,l) = SUM((pt(i,2:ny-1,k))*(wscal(i,2:ny-1,k)))
        wqvxkl(i,k,l) = SUM((qv(i,2:ny-1,k))*(wscal(i,2:ny-1,k)))
        wpolxkl(i,k,l) = SUM((pol(i,2:ny-1,k))*(wscal(i,2:ny-1,k)))
        !Calcul des coefficients de corrélation croisée
        !Attention les calculs sont probablement faux depuis le changement de calcul des variances
        ruwxkl(i,k,l) = (uwxkl(i,k,l)+uwsousxkl(i,k,l))/SQRT(ABS(u2xkl(i,k,l)))/SQRT(ABS(w2xkl(i,k,l)))
        rwptxkl(i,k,l) = (wptxkl(i,k,l)+wptsousxkl(i,k,l))/SQRT(ABS(pt2xkl(i,k,l)))/SQRT(ABS(w2xkl(i,k,l)))
        rwqvxkl(i,k,l) = (wqvxkl(i,k,l)+wqvsousxkl(i,k,l))/SQRT(ABS(qv2xkl(i,k,l)))/SQRT(ABS(w2xkl(i,k,l)))
        rwpolxkl(i,k,l) = (wpolxkl(i,k,l)+wpolsousxkl(i,k,l))/SQRT(ABS(pol2xkl(i,k,l)))/SQRT(ABS(w2xkl(i,k,l)))
        !Flux MuSiCA
        shflxmoyxkl(i,k,l) = SUM(shflx_3d(i,2:ny-1,k))
        latflxmoyxkl(i,k,l) = SUM(latflx_3d(i,2:ny-1,k))
        co2flxmoyxkl(i,k,l) = SUM(co2flx_3d(i,2:ny-1,k))
        rnflxmoyxkl(i,k,l) = SUM(rnflx_3d(i,2:ny-1,k))
        dragflxmoyxkl(i,k,l) = SUM(dragflx_3d(i,2:ny-1,k))
        !Est-ce que je suis sûre de moi pour le calcul de la TKE ?
        tkemoyxkl(i,k,l) = SUM(tke(i,2:ny-1,k)) !Attention, uniquement la TKE de sousmaille ici!
        !zsurl je ne sais pas comment gerer le /ny qui n'y etait pas quand il etait fait avant
        zsurlxkl(i,k,l) = (zpscal(1,1,k)-0.7*Hcanopee)/(-SQRT(SQRT((uwxkl(i,k,l)+uwsousxkl(i,k,l))**2+(vwxkl(i,k,l)+vwsousxkl(i,k,l))**2))**3*(ptbar(1,1,k)+ptxkl(i,k,l))*(1+0.608*qvxkl(i,k,l))/(0.40*9.81*(wptxkl(i,k,l)+wptsousxkl(i,k,l)+0.608*wqvxkl(i,k,l)+0.608*wqvsousxkl(i,k,l))))
        TsCxkl(i,k,l) = SUM(TsC(i,2:ny-1,k))
        TsCsunxkl(i,k,l) = SUM(TsC_sun(i,2:ny-1,k))
        TsCshadexkl(i,k,l) = SUM(TsC_shade(i,2:ny-1,k))

         !Hauteur de pbl non ajoutée
        
        ! Replace nan and huge values
      ENDDO

        !flux quantite de mouvement a la surface pour drag
        dragflxmoyxkl(i,1,l) = SUM(SQRT(usflx(i,2:ny-1)**2 + vsflx(i,2:ny-1)**2))

      DO k=1, nzsoil
        tsoilxkl(i,k,l) = SUM(tsoil(i,2:ny-1,k))
        qsoilxkl(i,k,l) = SUM(qsoil(i,2:ny-1,k))
      ENDDO

    ENDDO
    where (abs(ruwxkl(:,:,l))>HUGE(abs(ruwxkl(:,:,l)))) ruwxkl(:,:,l)=-999.
    where (abs(rwptxkl(:,:,l))>HUGE(abs(rwptxkl(:,:,l)))) rwptxkl(:,:,l)=-999.
    where (abs(rwqvxkl(:,:,l))>HUGE(abs(rwqvxkl(:,:,l)))) rwqvxkl(:,:,l)=-999.
    where (abs(rwpolxkl(:,:,l))>HUGE(abs(rwpolxkl(:,:,l)))) rwpolxkl(:,:,l)=-999.
    where (ieee_is_nan(ruwxkl(:,:,l))) ruwxkl(:,:,l)=-999.
    where (ieee_is_nan(rwptxkl(:,:,l))) rwptxkl(:,:,l)=-999.
    where (ieee_is_nan(rwqvxkl(:,:,l))) rwqvxkl(:,:,l)=-999.
    where (ieee_is_nan(rwpolxkl(:,:,l))) rwpolxkl(:,:,l)=-999.
    write(*,*) 'tableaux .xkl créés pour l=',l
ENDIF !HETEROGENY

	!JtAir = cpair*JtAir/((zp(1,1,kref+1)-zp(1,1,2))*(x(nx-1)-x(1))*(y(ny-1)-y(1)))
	!JqAir = Lvapr*JqAir/((zp(1,1,kref+1)-zp(1,1,2))*(x(nx-1)-x(1))*(y(ny-1)-y(1)))

            CALL pbldepth_moy_old(nz,ptmoytp(:,l),qvmoytp(:,l),ptbar(1,1,:),zp(1,1,:),       &
                              pbldpth_moytp(l),kcanopee)
            


                        DO k=2,nz
        DO i=1,3
			   rnflxmoytp_can(l,i) = rnflxmoytp_can(l,i) + rnflxmoytp(k,l,i)
			   shflxmoytp_can(l,i) = shflxmoytp_can(l,i) + shflxmoytp(k,l,i)
			   latflxmoytp_can(l,i) = latflxmoytp_can(l,i) + latflxmoytp(k,l,i)
			   co2flxmoytp_can(l,i) = co2flxmoytp_can(l,i) + co2flxmoytp(k,l,i)
        ENDDO
			ENDDO
                        
      			!print *,'H, LE, CO2, Rn, Zi',shflxmoytp_can,latflxmoytp_can,co2flxmoytp_can,rnflxmoytp_can,pbldpth_moytp
			!print *,'flux H, LE, CO2',rhobar(5,5,kref)*cpair*(wptmoytp(kref)+wptsousmoytp(kref)),&
			!                          rhobar(5,5,kref)*Lvapr*(wqvmoytp(kref)+wqvsousmoytp(kref)),&
			!						  (rhobar(5,5,kref)/Md)*(wpolmoytp(kref)+wpolsousmoytp(kref))
			!print *,'H, LE, CO2, Rn, sol',shflxmoytp(1),latflxmoytp(1),co2flxmoytp(1),rnflxmoytp(1)
			!print *,'JtAir, JqAir',JtAir,JqAir
            rho00 = rhobar(5,5,kref)

			theta0 = ptbar(5,5,kref) + ptmoytp(kref,l)
			!wstar(l) = (9.81*pbldpth_moytp(l)*((shflxmoytp_can(l)+shflxmoytp(1,l))/(Cpair*rho00)+0.608*(latflxmoytp_can(l)+latflxmoytp(1,l))/(Lvapr*rho00)))**(1./3.)

			wstar(l) = (9.81*pbldpth_moytp(l)*(wptmoytp(kref,l)+wptsousmoytp(kref,l)+0.608*wqvmoytp(kref,l)+0.608*wqvsousmoytp(kref,l))/((ptbar(1,1,kref)+ptmoytp(kref,l))*(1+0.608*qvmoytp(kref,l))))**(1./3.)

           !zLobuk(k,l) = zpscal(1,1,k)/(-SQRT(SQRT(uwmoytp(k,l)**2+vwmoytp(k,l)**2))**3*(ptbar(1,1,k)+ptmoytp(k,l))*(1+0.608*qvmoytp(k,l))/(0.40*9.81*(wptmoytp(k,l)+wptsousmoytp(k,l)+0.608*wqvmoytp(k,l)+0.608*wqvsousmoytp(k,l))))


			ustar(l) = SQRT(SQRT((uwmoytp(kref,l)+uwsousmoytp(kref,l))**2+(vwmoytp(kref,l)+vwsousmoytp(kref,l))**2))
            
            wstarm(l)=abs((wstar(l)**3+5*ustar(l)**3)**(1./3.))

			thetavstar(l) = ((shflxmoytp_can(l,1)+shflxmoytp(1,l,1))/(Cpair*rho00)+0.608*(latflxmoytp_can(l,1)+latflxmoytp(1,l,1))/(Lvapr*rho00))/wstarm(l)

			thetastar(l) = (shflxmoytp_can(l,1)+shflxmoytp(1,l,1))/(Cpair*rho00*wstarm(l))

			qvstar(l) = (latflxmoytp_can(l,1)+latflxmoytp(1,l,1))/(rho00*wstarm(l)*Lvapr)

			polstar(l) = (co2flxmoytp_can(l,1)+co2flxmoytp(1,l,1))*Md/(rho00*wstarm(l))

                        PRINT *,"l, zref, wstar, pbldpth_moytp, ustar, uwmoytp, uwsousmoytp, vwmoytp, vwsousmoytp, wstarm, uwsousmoytp(kref+1,l), uwxkl, uwsousxkl"
                        PRINT *,l,zpscal(1,1,kref),wstar(l),pbldpth_moytp(l),ustar(l),uwmoytp(kref,l),uwsousmoytp(kref,l),vwmoytp(kref,l),vwsousmoytp(kref,l),wstarm(l),uwsousmoytp(kref+1,l),uwxkl(10,kref,l),uwsousxkl(10,kref,l)

IF (HETEROGENY.EQ.1) THEN
  !Modification Myrtille : écriture champs x-y à t fixé
  !p, qv, pt, pol sont les perturbations par rapport à l’état initial.
  !il faut donc retirer la moyenne de cette perturbation sur la coupe pour avoir p’ pt’ qv’ pol’

  nxnyinv = 1./ (((nx-2)*(ny-2)))

  IF (ANY(tttraces(1:Nttraces/Nfichiersmoy)==l)) THEN !pour instantanés aux temps principaux de tttraces
!  IF (ANY(tttraces(1:Nttraces)==l)) THEN !pour moyenne temporelle en python par la suite, sur tous les pas de temps de tttraces

  WRITE(96,*) 'ZONE T="t=',time_arps(l),'", I=',nx-2,'J=',nz
  DO k=1, nz
     DO i=2, nx-1
        WRITE(96,*)xscal(i),zpscal(1,1,k),&
                uscal(i,80,k)/wstarm(l),&
                vscal(i,80,k)/wstarm(l),&
                uscalcart(i,80,k),vscalcart(i,80,k),&
                wscal(i,80,k)/wstarm(l),&
                p(i,80,k),pt(i,80,k)/thetastar(l),&
                qv(i,80,k)/qvstar(l),pol(i,80,k)/polstar(l),&
                (tke(i,80,k)+0.5*((uscal(i,80,k)-umoytp(k,l))**2+(vscal(i,80,k)-vmoytp(k,l))**2+(wscal(i,80,k)-wmoytp(k,l))**2))/wstarm(l)**2,&
                tem5(i,80,k),&
                ((uscal(i,80,k)-umoytp(k,l))*(wscal(i,80,k)-wmoytp(k,l))+uwsous(i,80,k))/wstarm(l)/wstarm(l),& !uw
                ((wscal(i,80,k)-wmoytp(k,l))*(pt(i,80,k)-ptmoytp(k,l))+wptsous(i,80,k))/wstarm(l)/thetastar(l),& !wpt
                ((wscal(i,80,k)-wmoytp(k,l))*(qv(i,80,k)-qvmoytp(k,l))+wqvsous(i,80,k))/wstarm(l)/qvstar(l),& !wqv
                ((wscal(i,80,k)-wmoytp(k,l))*(pol(i,80,k)-polmoytp(k,l))+wpolsous(i,80,k))/wstarm(l)/polstar(l) !wpol
     ENDDO
  ENDDO
  
  WRITE(97,*) 'ZONE T="t=',time_arps(l),'", I=',INT((nx+1)/2),'J=',INT((ny+1)/2)                    
    DO j=1, ny, 2
        DO i=1, nx, 2
          WRITE(97,*)xscal(i),yscal(j),&
          (uscal(i,j,48)-umoytp(48,l))/wstarm(l),& !.scalcart : sans rotation
          (vscal(i,j,48)-vmoytp(48,l))/wstarm(l),&
          uscalcart(i,j,48),vscalcart(i,j,48),&
          (wscal(i,j,48)-wmoytp(48,l))/wstarm(l),& !.scal : avec rotation (v très faible)
          p(i,j,48)-pmoytp(48,l),(pt(i,j,48)-ptmoytp(48,l))/thetastar(l),&
          (qv(i,j,48)-qvmoytp(48,l))/qvstar(l),(pol(i,j,48)-polmoytp(48,l))/polstar(l),&
          (tke(i,j,48)+0.5*((uscal(i,j,48)-umoytp(48,l))**2+(vscal(i,j,48)-vmoytp(48,l))**2+(wscal(i,j,48)-wmoytp(48,l))**2))/wstarm(l)**2,&
          tem5(i,j,48),&
          ((uscal(i,j,48)-umoytp(48,l))*(wscal(i,j,48)-wmoytp(48,l))+uwsous(i,j,48))/wstarm(l)/wstarm(l),& !uw
          ((wscal(i,j,48)-wmoytp(48,l))*(pt(i,j,48)-ptmoytp(48,l))+wptsous(i,j,48))/wstarm(l)/thetastar(l),& !wpt
          ((wscal(i,j,48)-wmoytp(48,l))*(qv(i,j,48)-qvmoytp(48,l))+wqvsous(i,j,48))/wstarm(l)/qvstar(l),& !wqv
          ((wscal(i,j,48)-wmoytp(48,l))*(pol(i,j,48)-polmoytp(48,l))+wpolsous(i,j,48))/wstarm(l)/polstar(l) !wpol
       ENDDO
    ENDDO

  WRITE(95,*) 'ZONE T="t=',time_arps(l),'", I=',INT((nx+1)/2),'J=',INT((ny+1)/2)
  DO j=1, ny, 2
     DO i=1, nx, 2
       WRITE(95,*)xscal(i),yscal(j),&
       shflx_3d(i,j,11),latflx_3d(i,j,11),rnflx_3d(i,j,11)
     ENDDO
  ENDDO
  
  WRITE(94,*) 'ZONE T="t=',time_arps(l),'", I=',INT((nx+1)/2),'J=',INT((ny+1)/2)
    DO j=1, ny, 2
        DO i=1, nx, 2
          WRITE(94,*)xscal(i),yscal(j),&
          (uscal(i,j,5)-umoytp(5,l))/wstarm(l),& !.scalcart : sans rotation
          (vscal(i,j,5)-vmoytp(5,l))/wstarm(l),&
          uscalcart(i,j,5),vscalcart(i,j,5),&
          (wscal(i,j,5)-wmoytp(5,l))/wstarm(l),& !.scal : avec rotation (v très faible)
          p(i,j,5)-pmoytp(5,l),(pt(i,j,5)-ptmoytp(5,l))/thetastar(l),&
          (qv(i,j,5)-qvmoytp(5,l))/qvstar(l),(pol(i,j,5)-polmoytp(5,l))/polstar(l),&
          (tke(i,j,5)+0.5*((uscal(i,j,5)-umoytp(5,l))**2+(vscal(i,j,5)-vmoytp(5,l))**2+(wscal(i,j,5)-wmoytp(5,l))**2))/wstarm(l)**2,&
          tem5(i,j,5),&
          ((uscal(i,j,5)-umoytp(5,l))*(wscal(i,j,5)-wmoytp(5,l))+uwsous(i,j,5))/wstarm(l)/wstarm(l),& !uw
          ((wscal(i,j,5)-wmoytp(5,l))*(pt(i,j,5)-ptmoytp(5,l))+wptsous(i,j,5))/wstarm(l)/thetastar(l),& !wpt
          ((wscal(i,j,5)-wmoytp(5,l))*(qv(i,j,5)-qvmoytp(5,l))+wqvsous(i,j,5))/wstarm(l)/qvstar(l),& !wqv
          ((wscal(i,j,5)-wmoytp(5,l))*(pol(i,j,5)-polmoytp(5,l))+wpolsous(i,j,5))/wstarm(l)/polstar(l) !wpol
        ENDDO
    ENDDO

  WRITE(98,*) 'ZONE T="t=',time_arps(l),'", I=',INT((nx+1)/2),'J=',INT((ny+1)/2)
    DO j=1, ny, 2
        DO i=1, nx, 2
          WRITE(98,*)xscal(i),yscal(j),&
          (uscal(i,j,12)-umoytp(12,l))/wstarm(l),& !.scalcart : sans rotation
          (vscal(i,j,12)-vmoytp(12,l))/wstarm(l),&
          uscalcart(i,j,12),vscalcart(i,j,12),&
          (wscal(i,j,12)-wmoytp(12,l))/wstarm(l),& !.scal : avec rotation (v très faible)
          p(i,j,12)-pmoytp(12,l),(pt(i,j,12)-ptmoytp(12,l))/thetastar(l),&
          (qv(i,j,12)-qvmoytp(12,l))/qvstar(l),(pol(i,j,12)-polmoytp(12,l))/polstar(l),&
          (tke(i,j,12)+0.5*((uscal(i,j,12)-umoytp(12,l))**2+(vscal(i,j,12)-vmoytp(12,l))**2+(wscal(i,j,12)-wmoytp(12,l))**2))/wstarm(l)**2,&
          tem5(i,j,12),&
          ((uscal(i,j,12)-umoytp(12,l))*(wscal(i,j,12)-wmoytp(12,l))+uwsous(i,j,12))/wstarm(l)/wstarm(l),& !uw
          ((wscal(i,j,12)-wmoytp(12,l))*(pt(i,j,12)-ptmoytp(12,l))+wptsous(i,j,12))/wstarm(l)/thetastar(l),& !wpt
          ((wscal(i,j,12)-wmoytp(12,l))*(qv(i,j,12)-qvmoytp(12,l))+wqvsous(i,j,12))/wstarm(l)/qvstar(l),& !wqv
          ((wscal(i,j,12)-wmoytp(12,l))*(pol(i,j,12)-polmoytp(12,l))+wpolsous(i,j,12))/wstarm(l)/polstar(l) !wpol
        ENDDO
    ENDDO

    WRITE(99,*) 'ZONE T="t=',time_arps(l),'", I=',INT((nx+1)/2),'J=',INT((ny+1)/2)                    
      DO j=1, ny, 2
          DO i=1, nx, 2
            WRITE(99,*)xscal(i),yscal(j),&
          (uscal(i,j,26)-umoytp(26,l))/wstarm(l),& !.scalcart : sans rotation
          (vscal(i,j,26)-vmoytp(26,l))/wstarm(l),&
          uscalcart(i,j,26),vscalcart(i,j,26),&
          (wscal(i,j,26)-wmoytp(26,l))/wstarm(l),& !.scal : avec rotation (v très faible)
          p(i,j,26)-pmoytp(26,l),(pt(i,j,26)-ptmoytp(26,l))/thetastar(l),&
          (qv(i,j,26)-qvmoytp(26,l))/qvstar(l),(pol(i,j,26)-polmoytp(26,l))/polstar(l),&
          (tke(i,j,26)+0.5*((uscal(i,j,26)-umoytp(26,l))**2+(vscal(i,j,26)-vmoytp(26,l))**2+(wscal(i,j,26)-wmoytp(26,l))**2))/wstarm(l)**2,&
          tem5(i,j,26),&
          ((uscal(i,j,26)-umoytp(26,l))*(wscal(i,j,26)-wmoytp(26,l))+uwsous(i,j,26))/wstarm(l)/wstarm(l),& !uw
          ((wscal(i,j,26)-wmoytp(26,l))*(pt(i,j,26)-ptmoytp(26,l))+wptsous(i,j,26))/wstarm(l)/thetastar(l),& !wpt
          ((wscal(i,j,26)-wmoytp(26,l))*(qv(i,j,26)-qvmoytp(26,l))+wqvsous(i,j,26))/wstarm(l)/qvstar(l),& !wqv
          ((wscal(i,j,26)-wmoytp(26,l))*(pol(i,j,26)-polmoytp(26,l))+wpolsous(i,j,26))/wstarm(l)/polstar(l) !wpol
        ENDDO
      ENDDO
  ENDIF
ENDIF

DEALLOCATE ( xscal )
DEALLOCATE ( yscal )
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!******************************************************************************!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!******************************************************************************
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!******************************************************************************
    ENDDO !nbfile
!******************************************************************************
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!******************************************************************************
!------------------------------------------------------------------------------
!******************************************************************************
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------

    !Modif Myrtille
IF (HETEROGENY.EQ.1) THEN
    CLOSE(97)
    CLOSE(98)
    CLOSE(94)
    CLOSE(99)
    CLOSE(96)
    CLOSE(95)
    DEALLOCATE(ptmoymy)
    DEALLOCATE(qvmoymy)
ENDIF
    !Fin modif


IF (SPECTRE.EQ.1) THEN
        OPEN ( 12, FILE = 'cospectra.plt', FORM = 'formatted')

	WRITE (12,*)'TITLE = "Cospectra"'

	WRITE (12,'(a)')'VARIABLES="2pi*Freq","Z","time","Suu","Svv","Sww","Stt","Sqq","Scc", &
			"Suw","Swt","Swq","Swc"'

	WRITE (12,*)'ZONE T="radial", I=', MMM-1, 'J=', nz-2, 'K=', nb_fil
	DO l=1,nb_fil
	DO k=2,nz-1
	DO f=2,MMM
        	write(12,*) krad(f,k,l),zpscal(1,1,k),time_arps(l),&
		krad(f,k,l)*spectre_rad_uu(f,k,l),krad(f,k,l)*spectre_rad_vv(f,k,l),krad(f,k,l)*spectre_rad_ww(f,k,l),&
		krad(f,k,l)*spectre_rad_tt(f,k,l),krad(f,k,l)*spectre_rad_qq(f,k,l),krad(f,k,l)*spectre_rad_cc(f,k,l),&
		krad(f,k,l)*spectre_rad_uw(f,k,l),krad(f,k,l)*spectre_rad_wt(f,k,l),krad(f,k,l)*spectre_rad_wq(f,k,l),&
		krad(f,k,l)*spectre_rad_wc(f,k,l)
	ENDDO
	ENDDO
	ENDDO

	WRITE (12,*)'ZONE T="moyenne", I=', nx2-1, 'J=', nz-2, 'K=', nb_fil
	DO l=1,nb_fil
	DO k=2,nz-1
	DO f=2,nx2
        	write(12,*) kmoy(f,k,l),zpscal(1,1,k),time_arps(l),&
		kmoy(f,k,l)*spectre_moy_uu(f,k,l),kmoy(f,k,l)*spectre_moy_vv(f,k,l),kmoy(f,k,l)*spectre_moy_ww(f,k,l),&
		kmoy(f,k,l)*spectre_moy_tt(f,k,l),kmoy(f,k,l)*spectre_moy_qq(f,k,l),kmoy(f,k,l)*spectre_moy_cc(f,k,l),&
		kmoy(f,k,l)*spectre_moy_uw(f,k,l),kmoy(f,k,l)*spectre_moy_wt(f,k,l),kmoy(f,k,l)*spectre_moy_wq(f,k,l),&
		kmoy(f,k,l)*spectre_moy_wc(f,k,l)
	ENDDO
	ENDDO
	ENDDO

        CLOSE(12)



      Debug=0

      allocate(temmm1(MMM,nz-1,nb_fil),temmm2(MMM,nz-1,nb_fil),temmm3(MMM,nz-1,nb_fil),temmm4(MMM,nz-1,nb_fil),&
	temmm5(MMM,nz-1,nb_fil),temmm6(MMM,nz-1,nb_fil),temmm7(MMM,nz-1,nb_fil),temmm8(MMM,nz-1,nb_fil),&
	temmm9(MMM,nz-1,nb_fil),temmm10(MMM,nz-1,nb_fil),temmm11(MMM,nz-1,nb_fil),temmm12(MMM,nz-1,nb_fil),&
	temmm13(MMM,nz-1,nb_fil))

      ficdyn='cospec'
      WRITE ( UNIT = timsnd, FMT = '(i6.6)') Nint( curtim)

      
      filename = trim(ficdyn) // trim(timsnd) // '.plt'//NULCHAR

      I = TECINI112('Spectrum'//NULCHAR, &
                    '2pi*Freq Z time Suu Svv Sww Stt Sqq Scc Suw Swt Swq Swc'//NULCHAR, &
                    filename, &
                    '.'//NULCHAR, &
                     0, &
                     Debug, &
                     VIsDouble)
    !  
    !  Make sure writing to file #1.
    !  
      III = 1
      I = TECFIL112(III)
    !  
    !  Write the zone header information for the finite-element zone.
    !  
      KMax      = nb_fil
      SolTime   = 0.
      StrandID  = 0
      ParentZn = 0
      ShareConnectivity = 0
      
      title_zone = 'radial'
      
      I = TECZNE112(trim(title_zone)//NULCHAR, &
                    0, &  ! FEORDERED
                    MMM-1, & !
                    nz-2, & !
                    KMax, &
                    0, &
                    0, &
                    0, &
                    SolTime, &
                    StrandID, &
                    ParentZn, &
                    1, &
                    0, &
                    0, &
                    0, &
                    0, &
                    0, &
                    Null, &
                    Null, &
                    Null, &
                    ShareConnectivity)
      
      
      do k=2,nz-1
      do f=2,MMM
         temmm1(f,k,1:nb_fil)=krad(f,k,1:nb_fil)
         temmm2(f,k,1:nb_fil)=zpscal(1,1,k)
         temmm3(f,k,1:nb_fil)=time_arps(1:nb_fil)
         temmm4(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_uu(f,k,1:nb_fil)
         temmm5(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_vv(f,k,1:nb_fil)
         temmm6(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_ww(f,k,1:nb_fil)
         temmm7(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_tt(f,k,1:nb_fil)
         temmm8(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_qq(f,k,1:nb_fil)
         temmm9(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_cc(f,k,1:nb_fil)
         temmm10(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_uw(f,k,1:nb_fil)
         temmm11(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_wt(f,k,1:nb_fil)
         temmm12(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_wq(f,k,1:nb_fil)
         temmm13(f,k,1:nb_fil)=krad(f,k,1:nb_fil)*spectre_rad_wc(f,k,1:nb_fil)
      enddo
      enddo

      III       = (MMM-1)*(nz-2)*(nb_fil)
      DIsDouble = 0

      I    = TECDAT_M999(III,temmm1(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm2(2:MMM,2:nz-1,1:nb_fil),DIsDouble)

      I    = TECDAT_M999(III,temmm3(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm4(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm5(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm6(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm7(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm8(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm9(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm10(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm11(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm12(2:MMM,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm13(2:MMM,2:nz-1,1:nb_fil),DIsDouble)

      deallocate(temmm1,temmm2,temmm3,temmm4,temmm5,temmm6,temmm7,temmm8,temmm9,temmm10,temmm11,temmm12,temmm13)

      allocate(temmm1(nx2,nz-1,nb_fil),temmm2(nx2,nz-1,nb_fil),temmm3(nx2,nz-1,nb_fil),temmm4(nx2,nz-1,nb_fil),&
	temmm5(nx2,nz-1,nb_fil),temmm6(nx2,nz-1,nb_fil),temmm7(nx2,nz-1,nb_fil),temmm8(nx2,nz-1,nb_fil),&
	temmm9(nx2,nz-1,nb_fil),temmm10(nx2,nz-1,nb_fil),temmm11(nx2,nz-1,nb_fil),temmm12(nx2,nz-1,nb_fil),&
	temmm13(nx2,nz-1,nb_fil))

      title_zone = 'moyenne'
      
      I = TECZNE112(trim(title_zone)//NULCHAR, &
                    0, &  ! FEORDERED
                    nx2-1, & !
                    nz-2, & !
                    KMax, &
                    0, &
                    0, &
                    0, &
                    SolTime, &
                    StrandID, &
                    ParentZn, &
                    1, &
                    0, &
                    0, &
                    0, &
                    0, &
                    0, &
                    Null, &
                    Null, &
                    Null, &
                    ShareConnectivity)
      
      
      do k=2,nz-1
      do f=2,nx2
         temmm1(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)
         temmm2(f,k,1:nb_fil)=zpscal(1,1,k)
         temmm3(f,k,1:nb_fil)=time_arps(1:nb_fil)
         temmm4(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_uu(f,k,1:nb_fil)
         temmm5(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_vv(f,k,1:nb_fil)
         temmm6(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_ww(f,k,1:nb_fil)
         temmm7(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_tt(f,k,1:nb_fil)
         temmm8(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_qq(f,k,1:nb_fil)
         temmm9(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_cc(f,k,1:nb_fil)
         temmm10(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_uw(f,k,1:nb_fil)
         temmm11(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_wt(f,k,1:nb_fil)
         temmm12(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_wq(f,k,1:nb_fil)
         temmm13(f,k,1:nb_fil)=kmoy(f,k,1:nb_fil)*spectre_moy_wc(f,k,1:nb_fil)
      enddo
      enddo

      III       = (nx2-1)*(nz-2)*(nb_fil)
      DIsDouble = 0

      I    = TECDAT_M999(III,temmm1(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm2(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm3(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm4(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm5(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm6(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm7(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm8(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm9(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm10(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm11(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm12(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
      I    = TECDAT_M999(III,temmm13(2:nx2,2:nz-1,1:nb_fil),DIsDouble)
 
      I = TECEND112() 

      deallocate(temmm1,temmm2,temmm3,temmm4,temmm5,temmm6,temmm7,temmm8,temmm9,temmm10,temmm11,temmm12,temmm13)

	DEALLOCATE(krad,spectre_rad_uu,spectre_rad_vv,spectre_rad_ww,spectre_rad_tt,spectre_rad_qq,spectre_rad_cc,&
		spectre_rad_uw,spectre_rad_wt,spectre_rad_wq,spectre_rad_wc)
	DEALLOCATE(kmoy,spectre_moy_uu,spectre_moy_vv,spectre_moy_ww,spectre_moy_tt,spectre_moy_qq,spectre_moy_cc,&
		spectre_moy_uw,spectre_moy_wt,spectre_moy_wq,spectre_moy_wc)
ENDIF !spectre


IF (WAVELET.EQ.1) THEN

       OPEN ( 12, FILE = 'cospectra_wavelet.plt', FORM = 'formatted')

	WRITE (12,*)'TITLE = "Cospectra"'

	WRITE (12,'(a)')'VARIABLES="x" "2pi*Freq","Z","Suu","Svv","Sww","Stt","Sqq","Scc","Suw","Swt","Swq","Swc"'

	WRITE (12,*)'ZONE T="0h", I=', Nscale, 'J=', N0h_new, 'K=', int((nz-2)/10)+1
	l=1
        DO k=3, nz-1, 10
	DO i=1,N0h_new
	DO f=1,Nscale
        	write(12,*) (x(i)+x(i+1))*0.5,2.*pi/2.**log2_periode(f,k,l),zpscal(1,1,k),&
		SUM(fspectre_wavelet_0h_uu(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_vv(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_ww(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_tt(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_qq(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_cc(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_uw(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_wt(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_wq(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_0h_wc(f,i,k,1:nb_fil))/nb_fil
	ENDDO
	ENDDO
	ENDDO

	WRITE (12,*)'ZONE T="1h", I=', Nscale, 'J=', N1h_new, 'K=', int((nz-2)/10)+1
	DO k=3,nz-1,10
	DO i=1,N1h_new
	DO f=1,Nscale
        	write(12,*) (x(1)+x(2))*0.5+(i-1)*nx_tree*dx,2.*pi/2.**log2_periode(f,k,l),zpscal(1,1,k),&
		SUM(fspectre_wavelet_1h_uu(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_vv(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_ww(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_tt(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_qq(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_cc(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_uw(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_wt(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_wq(f,i,k,1:nb_fil))/nb_fil,&
		SUM(fspectre_wavelet_1h_wc(f,i,k,1:nb_fil))/nb_fil
	ENDDO
	ENDDO
	ENDDO

        CLOSE(12)

        DEALLOCATE(log2_scale)
        DEALLOCATE(log2_periode)
        DEALLOCATE(COI_0h,COI_1h)
	DEALLOCATE(spectre_wavelet_0h_uu, spectre_wavelet_1h_uu)
	DEALLOCATE(fspectre_wavelet_0h_uu, fspectre_wavelet_1h_uu)
	DEALLOCATE(spectre_wavelet_0h_vv, spectre_wavelet_1h_vv)
	DEALLOCATE(fspectre_wavelet_0h_vv, fspectre_wavelet_1h_vv)
	DEALLOCATE(spectre_wavelet_0h_ww, spectre_wavelet_1h_ww)
	DEALLOCATE(fspectre_wavelet_0h_ww, fspectre_wavelet_1h_ww)
	DEALLOCATE(spectre_wavelet_0h_tt, spectre_wavelet_1h_tt)
	DEALLOCATE(fspectre_wavelet_0h_tt, fspectre_wavelet_1h_tt)
	DEALLOCATE(spectre_wavelet_0h_qq, spectre_wavelet_1h_qq)
	DEALLOCATE(fspectre_wavelet_0h_qq, fspectre_wavelet_1h_qq)
	DEALLOCATE(spectre_wavelet_0h_cc, spectre_wavelet_1h_cc)
	DEALLOCATE(fspectre_wavelet_0h_cc, fspectre_wavelet_1h_cc)
	DEALLOCATE(spectre_wavelet_0h_uw, spectre_wavelet_1h_uw)
	DEALLOCATE(fspectre_wavelet_0h_uw, fspectre_wavelet_1h_uw)
	DEALLOCATE(spectre_wavelet_0h_wt, spectre_wavelet_1h_wt)
	DEALLOCATE(fspectre_wavelet_0h_wt, fspectre_wavelet_1h_wt)
	DEALLOCATE(spectre_wavelet_0h_wq, spectre_wavelet_1h_wq)
	DEALLOCATE(fspectre_wavelet_0h_wq, fspectre_wavelet_1h_wq)
	DEALLOCATE(spectre_wavelet_0h_wc, spectre_wavelet_1h_wc)
	DEALLOCATE(fspectre_wavelet_0h_wc, fspectre_wavelet_1h_wc)

ENDIF !wavelet


IF (AUTOCORREL.EQ.1) THEN

  WRITE(*,*)"debut du calcul des autocorrelations"

  nb_filinv = 1. / nb_fil
    !Calcul de la moyenne temporelle a partir de la somme
      DO i=2,nx-1
        DO j=2,ny-1
          DO k=2,height_max
            umoyt(i,j,k) = umoyt(i,j,k)*nb_filinv
            wmoyt(i,j,k) = wmoyt(i,j,k)*nb_filinv
            !pprtmoyt(i,j,k) = pprtmoyt(i,j,k)*nb_filinv
            !ptprtmoyt(i,j,k) = ptprtmoyt(i,j,k)*nb_filinv
          ENDDO
        ENDDO
      ENDDO

    !Calcul des covariances somme(u-ubar)*(uref-urefbar)
    !A diviser par nb_fil ensuite pour avoir la covariance
    DO l=1,nb_fil
    	DO k=2,height_max
	      DO j=2,ny-1
	        DO center=1,Ncenters
            DO i=centers(center)-demi_largeur_zone,centers(center)+demi_largeur_zone
              DO it=1,Nxcorrel
                itcorrel = centers(center)+txcorrel(it)
                IF (itcorrel.lt.0) THEN
                  itcorrel=nx-3-itcorrel
                ENDIF
                DO kt=1,Nkcorrel
                  ktcorrel = kkcorrel(kt)
                  Ruu2d(i,j,k,center,it,kt) = Ruu2d(i,j,k,center,it,kt) + (ufull(itcorrel,j,ktcorrel,l) - umoyt(itcorrel,j,ktcorrel)) * (ufull(i,j,k,l) - umoyt(i,j,k))
                  Rww2d(i,j,k,center,it,kt) = Rww2d(i,j,k,center,it,kt) + (wfull(itcorrel,j,ktcorrel,l) - wmoyt(itcorrel,j,ktcorrel)) * (wfull(i,j,k,l) - wmoyt(i,j,k))
                  !Rpp2d(i,j,k,center,it,kt) = Rpp2d(i,j,k,center,it,kt) + (pfull(itcorrel,j,ktcorrel,l) - pprtmoyt(itcorrel,j,ktcorrel)) * (pfull(i,j,k,l) - pprtmoyt(i,j,k))
                  !Rwu2d(i,j,k,center,it,kt) = Rwu2d(i,j,k,center,it,kt) + (wfull(itcorrel,j,ktcorrel,l) - wmoyt(itcorrel,j,ktcorrel)) * (ufull(i,j,k,l) - umoyt(i,j,k))
                  !Rtt2d(i,j,k,center,it,kt) = Rtt2d(i,j,k,center,it,kt) + (ptfull(itcorrel,j,ktcorrel,l) - ptprtmoyt(itcorrel,j,ktcorrel)) * (ptfull(i,j,k,l) - ptprtmoyt(i,j,k))
                  !Rwt2d(i,j,k,center,it,kt) = Rwt2d(i,j,k,center,it,kt) + (wfull(itcorrel,j,ktcorrel,l) - wmoyt(itcorrel,j,ktcorrel)) * (ptfull(i,j,k,l) - ptprtmoyt(i,j,k))
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    !Calcul des variances somme(u-ubar)2
    !A diviser par nb_fil ensuite pour avoir la variance
    DO l=1,nb_fil
      DO k=2,height_max
        DO j=2,ny-1
          DO i=2,nx-1
            uprime2(i,j,k) = uprime2(i,j,k) + (ufull(i,j,k,l) - umoyt(i,j,k)) ** 2
            wprime2(i,j,k) = wprime2(i,j,k) + (wfull(i,j,k,l) - wmoyt(i,j,k)) ** 2
            !pprime2(i,j,k) = pprime2(i,j,k) + (pfull(i,j,k,l) - pprtmoyt(i,j,k)) ** 2
            !ptprime2(i,j,k) = ptprime2(i,j,k) + (ptfull(i,j,k,l) - ptprtmoyt(i,j,k)) ** 2
          ENDDO
        ENDDO
      ENDDO
    ENDDO

		Ruu2d(:,:,:,:,:,:)	= Ruu2d(:,:,:,:,:,:)*nb_filinv
		Rww2d(:,:,:,:,:,:)	= Rww2d(:,:,:,:,:,:)*nb_filinv
		!Rpp2d(:,:,:,:,:,:)	= Rpp2d(:,:,:,:,:,:)*nb_filinv
		!Rwu2d(:,:,:,:,:,:)	= Rwu2d(:,:,:,:,:,:)*nb_filinv
		!Rtt2d(:,:,:,:,:,:)	= Rtt2d(:,:,:,:,:,:)*nb_filinv
		!Rwt2d(:,:,:,:,:,:)	= Rwt2d(:,:,:,:,:,:)*nb_filinv
    uprime2(:,:,:) = uprime2(:,:,:)*nb_filinv
    wprime2(:,:,:) = wprime2(:,:,:)*nb_filinv
    !pprime2(:,:,:) = pprime2(:,:,:)*nb_filinv
    !ptprime2(:,:,:) = ptprime2(:,:,:)*nb_filinv

    WRITE(*,*)"Calcul des (co)variances termine, debut calcul correlations"

    !correlation_uu = covariance_uu/racine(variance_u * variance_uref)
  	DO k=2,height_max
	    DO j=2,ny-1
	      DO center=1,Ncenters
          DO i=centers(center)-demi_largeur_zone,centers(center)+demi_largeur_zone
            DO it=1,Nxcorrel
              itcorrel = centers(center)+txcorrel(it)
              IF (itcorrel.lt.0) THEN
                itcorrel=nx-3-itcorrel
              ENDIF
              DO kt=1,Nkcorrel
                ktcorrel = kkcorrel(kt)
                Ruu2d(i,j,k,center,it,kt) = Ruu2d(i,j,k,center,it,kt) / SQRT(ABS(uprime2(itcorrel,j,ktcorrel)*uprime2(i,j,k)))
                Rww2d(i,j,k,center,it,kt) = Rww2d(i,j,k,center,it,kt) / SQRT(ABS(wprime2(itcorrel,j,ktcorrel)*wprime2(i,j,k)))
                !Rpp2d(i,j,k,center,it,kt) = Rpp2d(i,j,k,center,it,kt) / SQRT(ABS(pprime2(itcorrel,j,ktcorrel)*pprime2(i,j,k)))
                !Rwu2d(i,j,k,center,it,kt) = Rwu2d(i,j,k,center,it,kt) / SQRT(ABS(wprime2(itcorrel,j,ktcorrel)*uprime2(i,j,k)))
                !Rtt2d(i,j,k,center,it,kt) = Rtt2d(i,j,k,center,it,kt) / SQRT(ABS(ptprime2(itcorrel,j,ktcorrel)*ptprime2(i,j,k)))
                !Rwt2d(i,j,k,center,it,kt) = Rwt2d(i,j,k,center,it,kt) / SQRT(ABS(wprime2(itcorrel,j,ktcorrel)*ptprime2(i,j,k)))
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    WRITE(*,*)"Calcul des correlations termine"

    ! Replace infinite values
    !where (abs(Ruu2d)>HUGE(abs(Ruu2d))) Ruu2d=-999.
    !where (abs(Rww2d)>HUGE(abs(Rww2d))) Rww2d=-999.
    !where (abs(Rpp2d)>HUGE(abs(Rpp2d))) Rpp2d=-999.
    !where (abs(Rwu2d)>HUGE(abs(Rwu2d))) Rwu2d=-999.
    !where (abs(Ruul)>HUGE(abs(Ruul))) Ruul=-999.
    !where (abs(Rwwl)>HUGE(abs(Rwwl))) Rwwl=-999.
    ! Replace nan values
    !where (ieee_is_nan(Ruu2d)) Ruu2d=-999.
    !where (ieee_is_nan(Rww2d)) Rww2d=-999.
    !where (ieee_is_nan(Rpp2d)) Rpp2d=-999.
    !where (ieee_is_nan(Rwu2d)) Rwu2d=-999.
    !where (ieee_is_nan(Ruul)) Ruul=-999.
    !where (ieee_is_nan(Rwwl)) Rwwl=-999.

ENDIF

    !Suppression Myrtille 18/04/24 pour debug wavelets
	!DEALLOCATE ( xscal)

	!DEALLOCATE ( yscal)

	IF (MUSICA.EQ.1) THEN

       CLOSE(33)
       CLOSE(34)

       DEALLOCATE(vent_musica,dirvent_musica,pression_musica,temp_musica,qv_musica,&
                 co2_musica)
       !DEALLOCATE(tsoil_musica,qsoil_musica)
!        DEALLOCATE(tsoil_musica2,qsoil_musica2) ! [CARO]

	ENDIF


      deallocate(radswnet)
      deallocate(radlwin)
      deallocate(qvprt)
      deallocate(polprt)
      deallocate(qc)
      deallocate(qr)
      deallocate(qi)
      deallocate(qs)
      deallocate(qh)
      deallocate(stypfrct)
      deallocate(lai)
      deallocate(snowdpth)
      deallocate(raing)
      deallocate(rainc)
      deallocate(prcrate)
      deallocate(radfrc)
      deallocate(radsw)
      deallocate(rnflx)
      deallocate(uscalcart)
      deallocate(vscalcart)
      deallocate(dudt)
      deallocate(dvdt)
      deallocate(dwdt)
      deallocate(dpdt)
      deallocate(dtdt)
      deallocate(dqdt)
      deallocate(dcdt)

      !DEALLOCATE (co2flx_3d)
      !DEALLOCATE (shflx_3d)
      !DEALLOCATE (latflx_3d)
      !DEALLOCATE (rnflx_3d)
      !DEALLOCATE (TsC)
      !DEALLOCATE (tsoil_arps)
      !DEALLOCATE (qsoil_arps)
      !DEALLOCATE (tsoil)
      !DEALLOCATE (qsoil)
!      DEALLOCATE (pbldpth)
      deallocate ( j1 )
      deallocate ( j2 )
      deallocate ( j3inv )
      deallocate ( nsqed)
      deallocate ( rprntl)

      deallocate ( uwsous )
      deallocate ( vwsous )
      deallocate ( wptsous )
      deallocate ( wqvsous )
      deallocate ( wpolsous )

	    nxnyinv = 1./ (((nx-2)*(ny-2)))

	    nxnyinv2 = 1./ (((nx-3)*(ny-3)))


!	calcul des fluctuations par rapport a la moyenne spatio-temporelle calculee ci-dessus

	    !u3moytp	= u3moytp	+ 2*umoytp**3 - 3*umoytp*u2moytp
	    !v3moytp	= v3moytp	+ 2*vmoytp**3 - 3*vmoytp*v2moytp
	    !w3moytp	= w3moytp	+ 2*wmoytp**3 - 3*wmoytp*w2moytp
        !pt3moytp	= pt3moytp	+ 2*ptmoytp**3 - 3*ptmoytp*pt2moytp
        !qv3moytp	= qv3moytp	+ 2*qvmoytp**3 - 3*qvmoytp*qv2moytp
	    !pol3moytp	= pol3moytp	+ 2*polmoytp**3 - 3*polmoytp*pol2moytp
	    !u4moytp	= u4moytp	- umoytp**4 - 6*(u2moytp-umoytp*umoytp)*umoytp**2 - 4*umoytp*u3moytp
	    !v4moytp	= v4moytp	- vmoytp**4 - 6*(v2moytp-vmoytp*vmoytp)*vmoytp**2 - 4*vmoytp*v3moytp
	    !w4moytp	= w4moytp	- wmoytp**4 - 6*(w2moytp-wmoytp*wmoytp)*wmoytp**2 - 4*wmoytp*w3moytp
	    !pt4moytp	= pt4moytp	- ptmoytp**4 - 6*(pt2moytp-ptmoytp*ptmoytp)*ptmoytp**2 - 4*ptmoytp*pt3moytp
	    !qv4moytp	= qv4moytp	- qvmoytp**4 - 6*(qv2moytp-qvmoytp*qvmoytp)*qvmoytp**2 - 4*qvmoytp*qv3moytp
	    !pol4moytp	= pol4moytp	- polmoytp**4 - 6*(pol2moytp-polmoytp*polmoytp)*polmoytp**2 - 4*polmoytp*pol3moytp
	    !vent2moytp	= vent2moytp	- ventmoytp*ventmoytp
	    !u2moytp	= u2moytp	- umoytp*umoytp
	    !v2moytp	= v2moytp	- vmoytp*vmoytp
	    !w2moytp	= w2moytp	- wmoytp*wmoytp
	    !p2moytp	= p2moytp	- pmoytp*pmoytp
	    !pt2moytp	= pt2moytp	- ptmoytp*ptmoytp
	    !qv2moytp	= qv2moytp	- qvmoytp*qvmoytp
	    !pol2moytp	= pol2moytp	- polmoytp*polmoytp
	    !wpmoytp	= wpmoytp	- wmoytp*pmoytp
	    !uvmoytp	= uvmoytp	- umoytp*vmoytp
	    !uwmoytp	= uwmoytp	- umoytp*wmoytp
	    !vwmoytp	= vwmoytp	- vmoytp*wmoytp
	    !wptmoytp	= wptmoytp	- wmoytp*ptmoytp
	    !wqvmoytp	= wqvmoytp	- wmoytp*qvmoytp
	    !wpolmoytp	= wpolmoytp	- wmoytp*polmoytp
       
WRITE(*,*)"Debut des calculs pour moyenne spatio-temporelle"
    !l=tttraces(Nttraces)  
    DO i=2,nx-1
        DO k=1,nz-1
        DO l=1,N30min
          !Calcul des moyennes spatio-temporelles, seules les val en l=tttraces(Nttraces)
          !sont correctes, les autres indices ne servent à rien et il faudrait vraiment que je prenne
          !le temps de nettoyer le code (Myrtille, sept 2025)
          uxkl(i,k,l) = SUM(uxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          ucartxkl(i,k,l) = SUM(ucartxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          vcartxkl(i,k,l) = SUM(vcartxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          vxkl(i,k,l) = SUM(vxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          wxkl(i,k,l) = SUM(wxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          pxkl(i,k,l) = SUM(pxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          ptxkl(i,k,l) = SUM(ptxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          qvxkl(i,k,l) = SUM(qvxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          txkl(i,k,l) = SUM(txkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          rhxkl(i,k,l) = SUM(rhxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          vpdxkl(i,k,l) = SUM(vpdxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          polxkl(i,k,l) = SUM(polxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          uwsousxkl(i,k,l) = SUM(uwsousxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          vwsousxkl(i,k,l) = SUM(vwsousxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          wptsousxkl(i,k,l) = SUM(wptsousxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          wqvsousxkl(i,k,l) = SUM(wqvsousxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          wpolsousxkl(i,k,l) = SUM(wpolsousxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          shflxmoyxkl(i,k,l) = SUM(shflxmoyxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          latflxmoyxkl(i,k,l) = SUM(latflxmoyxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          co2flxmoyxkl(i,k,l) = SUM(co2flxmoyxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          rnflxmoyxkl(i,k,l) = SUM(rnflxmoyxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          dragflxmoyxkl(i,k,l) = SUM(dragflxmoyxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          tkemoyxkl(i,k,l) = SUM(tkemoyxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          TsCxkl(i,k,l) = SUM(TsCxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          TsCsunxkl(i,k,l) = SUM(TsCsunxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          TsCshadexkl(i,k,l) = SUM(TsCshadexkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          ustar(l) = SUM(ustar(6*(l-1)+1:6*l)) / N5min
          wstar(l) = SUM(wstar(6*(l-1)+1:6*l)) / N5min
          wstarm(l) = SUM(wstarm(6*(l-1)+1:6*l)) / N5min
          thetavstar(l) = SUM(thetavstar(6*(l-1)+1:6*l)) / N5min
          qvstar(l) = SUM(qvstar(6*(l-1)+1:6*l)) / N5min
          polstar(l) = SUM(polstar(6*(l-1)+1:6*l)) / N5min


          !c'est pas encore les variances/flux mais j'ai besoin de ca pour le calcul des skewness
          u2xkl(i,k,l) = SUM(u2xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          v2xkl(i,k,l) = SUM(v2xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          w2xkl(i,k,l) = SUM(w2xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          pt2xkl(i,k,l) = SUM(pt2xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          qv2xkl(i,k,l) = SUM(qv2xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          pol2xkl(i,k,l) = SUM(pol2xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          t2xkl(i,k,l) = SUM(t2xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          rh2xkl(i,k,l) = SUM(rh2xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          uwxkl(i,k,l) = SUM(uwxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          vwxkl(i,k,l) = SUM(vwxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          wptxkl(i,k,l) = SUM(wptxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          wqvxkl(i,k,l) = SUM(wqvxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          wpolxkl(i,k,l) = SUM(wpolxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min

          !Les skewness sont bonnes apres etre passees par la
          u3xkl(i,k,l) = SUM(u3xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min + 2 * uxkl(i,k,l)**3 - 3 * uxkl(i,k,l) * u2xkl(i,k,l)
          v3xkl(i,k,l) = SUM(v3xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min + 2 * vxkl(i,k,l)**3 - 3 * vxkl(i,k,l) * v2xkl(i,k,l)
          w3xkl(i,k,l) = SUM(w3xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min + 2 * wxkl(i,k,l)**3 - 3 * wxkl(i,k,l) * w2xkl(i,k,l)
          pt3xkl(i,k,l) = SUM(pt3xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min + 2 * ptxkl(i,k,l)**3 - 3 * ptxkl(i,k,l) * pt2xkl(i,k,l)
          qv3xkl(i,k,l) = SUM(qv3xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min + 2 * qvxkl(i,k,l)**3 - 3 * qvxkl(i,k,l) * qv2xkl(i,k,l)
          pol3xkl(i,k,l) = SUM(pol3xkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min + 2 * polxkl(i,k,l)**3 - 3 * polxkl(i,k,l) * pol2xkl(i,k,l)

          !avec cette facon de calculer et ce choix d'indices, seules les variances en l=Nttraces sont correctes, les autres indices
          !temporels correspondent seulement a la somme des carres.
          u2xkl(i,k,l) = u2xkl(i,k,l) - uxkl(i,k,l)**2
          v2xkl(i,k,l) = v2xkl(i,k,l) - vxkl(i,k,l)**2
          w2xkl(i,k,l) = w2xkl(i,k,l) - wxkl(i,k,l)**2
          pt2xkl(i,k,l) = pt2xkl(i,k,l) - ptxkl(i,k,l)**2
          qv2xkl(i,k,l) = qv2xkl(i,k,l) - qvxkl(i,k,l)**2
          pol2xkl(i,k,l) = pol2xkl(i,k,l) - polxkl(i,k,l)**2
          t2xkl(i,k,l) = t2xkl(i,k,l) - txkl(i,k,l)**2
          rh2xkl(i,k,l) = rh2xkl(i,k,l) - rhxkl(i,k,l)**2
          !idem pour les flux evidemment
          uwxkl(i,k,l) = uwxkl(i,k,l) - uxkl(i,k,l)*wxkl(i,k,l)
          vwxkl(i,k,l) = vwxkl(i,k,l) - vxkl(i,k,l)*wxkl(i,k,l)
          wptxkl(i,k,l) = wptxkl(i,k,l) - ptxkl(i,k,l)*wxkl(i,k,l)
          wqvxkl(i,k,l) = wqvxkl(i,k,l) - qvxkl(i,k,l)*wxkl(i,k,l)
          wpolxkl(i,k,l) = wpolxkl(i,k,l) - polxkl(i,k,l)*wxkl(i,k,l)

        ENDDO
        ENDDO
      ENDDO
      
        where (u2xkl.ne.0.) 
            u3xkl=u3xkl/(ABS(u2xkl)**(3/2.))
     		!u4xkl=u4xkl/(ABS(u2xkl)**(4/2.))
        elsewhere
            u3xkl=-999.
            !u4xkl=-999.
        end where
     	where (v2xkl.ne.0.) 
			v3xkl=v3xkl/(ABS(v2xkl)**(3/2.))
			!v4xkl=v4xkl/(ABS(v2xkl)**(4/2.))
        elsewhere
            v3xkl=-999.
            !v4xkl=-999.
        end where

     	where (w2xkl.ne.0.) 
			w3xkl=w3xkl/(ABS(w2xkl)**(3/2.))
			!w4xkl=w4xkl/(ABS(w2xkl)**(4/2.))
        elsewhere
            w3xkl=-999.
            !w4xkl=-999.
        end where

        !print *,'pt3,pt2,skt=',pt3xkl(1:7,1),pt2xkl(1:7,1),pt3xkl(1:7,1)/(ABS(pt2xkl(1:7,1))**(3/2.))

     	where (pt2xkl.ne.0.) 
			pt3xkl=pt3xkl/(ABS(pt2xkl)**(3/2.))
			!pt4xkl=pt4xkl/(ABS(pt2xkl)**(4/2.))
        elsewhere
            pt3xkl=-999.
            !pt4xkl=-999.
        end where
        
     	where (qv2xkl.ne.0.) 
			qv3xkl=qv3xkl/(ABS(qv2xkl)**(3/2.))
			!qv4xkl=qv4xkl/(ABS(qv2xkl)**(4/2.))
        elsewhere
            qv3xkl=-999.
            !qv4xkl=-999.
        end where

     	where (pol2xkl.ne.0.) 
			pol3xkl=pol3xkl/(ABS(pol2xkl)**(3/2.))
			!pol4xkl=pol4xkl/(ABS(pol2xkl)**(4/2.))
        elsewhere
            pol3xkl=-999.
            !pol4xkl=-999.
        end where
        
        ! Replace Infinity values
        where (abs(u3xkl)>HUGE(abs(u3xkl))) u3xkl=-999.
        where (abs(v3xkl)>HUGE(abs(v3xkl))) v3xkl=-999.
        where (abs(w3xkl)>HUGE(abs(w3xkl))) w3xkl=-999.
        where (abs(pt3xkl)>HUGE(abs(pt3xkl))) pt3xkl=-999.
        where (abs(qv3xkl)>HUGE(abs(qv3xkl))) qv3xkl=-999.
        where (abs(pol3xkl)>HUGE(abs(pol3xkl))) pol3xkl=-999.

        !where (abs(u4xkl)>HUGE(abs(u4xkl))) u4xkl=-999.
        !where (abs(v4xkl)>HUGE(abs(v4xkl))) v4xkl=-999.
        !where (abs(w4xkl)>HUGE(abs(w4xkl))) w4xkl=-999.
        !where (abs(pt4xkl)>HUGE(abs(pt4xkl))) pt4xkl=-999.
        !where (abs(qv4xkl)>HUGE(abs(qv4xkl))) qv4xkl=-999.
        !where (abs(pol4xkl)>HUGE(abs(pol4xkl))) pol4xkl=-999.

        ! Replace nan values
        where (ieee_is_nan(u3xkl)) u3xkl=-999.
        where (ieee_is_nan(v3xkl)) v3xkl=-999.
        where (ieee_is_nan(w3xkl)) w3xkl=-999.
        where (ieee_is_nan(pt3xkl)) pt3xkl=-999.
        where (ieee_is_nan(qv3xkl)) qv3xkl=-999.
        where (ieee_is_nan(pol3xkl)) pol3xkl=-999.

        !where (ieee_is_nan(u4xkl)) u4xkl=-999.
        !where (ieee_is_nan(v4xkl)) v4xkl=-999.
        !where (ieee_is_nan(w4xkl)) w4xkl=-999.
        !where (ieee_is_nan(pt4xkl)) pt4xkl=-999.
        !where (ieee_is_nan(qv4xkl)) qv4xkl=-999.
        !where (ieee_is_nan(pol4xkl)) pol4xkl=-999.
        
          WRITE(*,*)"Last step variances and fluxes ok"

DO i=2,nx-1
DO k=1,nzsoil-1
DO l=1,N30min
          tsoilxkl(i,k,l) = SUM(tsoilxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
          qsoilxkl(i,k,l) = SUM(qsoilxkl(i,k,6*(l-1)+1:6*l)) / (ny-2) / N5min
ENDDO
ENDDO
ENDDO

    l=tttraces(Nttraces)  
    DO i=2,nx-1
        DO k=1,nz-1
          uxkl(i,k,l) = SUM(uxkl(i,k,1:N30min)) / N30min
          ucartxkl(i,k,l) = SUM(ucartxkl(i,k,1:N30min)) / N30min
          vcartxkl(i,k,l) = SUM(vcartxkl(i,k,1:N30min)) / N30min
          vxkl(i,k,l) = SUM(vxkl(i,k,1:N30min)) / N30min
          wxkl(i,k,l) = SUM(wxkl(i,k,1:N30min)) / N30min
          pxkl(i,k,l) = SUM(pxkl(i,k,1:N30min)) / N30min
          ptxkl(i,k,l) = SUM(ptxkl(i,k,1:N30min)) / N30min
          qvxkl(i,k,l) = SUM(qvxkl(i,k,1:N30min)) / N30min
          txkl(i,k,l) = SUM(txkl(i,k,1:N30min)) / N30min
          rhxkl(i,k,l) = SUM(rhxkl(i,k,1:N30min)) / N30min
          vpdxkl(i,k,l) = SUM(vpdxkl(i,k,1:N30min)) / N30min
          polxkl(i,k,l) = SUM(polxkl(i,k,1:N30min)) / N30min
          uwsousxkl(i,k,l) = SUM(uwsousxkl(i,k,1:N30min)) / N30min
          vwsousxkl(i,k,l) = SUM(vwsousxkl(i,k,1:N30min)) / N30min
          wptsousxkl(i,k,l) = SUM(wptsousxkl(i,k,1:N30min)) / N30min
          wqvsousxkl(i,k,l) = SUM(wqvsousxkl(i,k,1:N30min)) / N30min
          wpolsousxkl(i,k,l) = SUM(wpolsousxkl(i,k,1:N30min)) / N30min
          shflxmoyxkl(i,k,l) = SUM(shflxmoyxkl(i,k,1:N30min)) / N30min
          latflxmoyxkl(i,k,l) = SUM(latflxmoyxkl(i,k,1:N30min)) / N30min
          co2flxmoyxkl(i,k,l) = SUM(co2flxmoyxkl(i,k,1:N30min)) / N30min
          rnflxmoyxkl(i,k,l) = SUM(rnflxmoyxkl(i,k,1:N30min)) / N30min
          dragflxmoyxkl(i,k,l) = SUM(dragflxmoyxkl(i,k,1:N30min)) / N30min
          tkemoyxkl(i,k,l) = SUM(tkemoyxkl(i,k,1:N30min)) / N30min
          TsCxkl(i,k,l) = SUM(TsCxkl(i,k,1:N30min)) / N30min
          TsCsunxkl(i,k,l) = SUM(TsCsunxkl(i,k,1:N30min)) / N30min
          TsCshadexkl(i,k,l) = SUM(TsCshadexkl(i,k,1:N30min)) / N30min
          ustar(l) = SUM(ustar(1:N30min)) / N30min
          wstar(l) = SUM(wstar(1:N30min)) / N30min
          wstarm(l) = SUM(wstarm(1:N30min)) / N30min
          thetavstar(l) = SUM(thetavstar(1:N30min)) / N30min
          qvstar(l) = SUM(qvstar(1:N30min)) / N30min
          polstar(l) = SUM(polstar(1:N30min)) / N30min


          u2xkl(i,k,l) = SUM(u2xkl(i,k,1:N30min)) / N30min
          v2xkl(i,k,l) = SUM(v2xkl(i,k,1:N30min)) / N30min
          w2xkl(i,k,l) = SUM(w2xkl(i,k,1:N30min)) / N30min
          pt2xkl(i,k,l) = SUM(pt2xkl(i,k,1:N30min)) / N30min
          qv2xkl(i,k,l) = SUM(qv2xkl(i,k,1:N30min)) / N30min
          pol2xkl(i,k,l) = SUM(pol2xkl(i,k,1:N30min)) / N30min
          t2xkl(i,k,l) = SUM(t2xkl(i,k,1:N30min)) / N30min
          rh2xkl(i,k,l) = SUM(rh2xkl(i,k,1:N30min)) / N30min
          uwxkl(i,k,l) = SUM(uwxkl(i,k,1:N30min)) / N30min
          vwxkl(i,k,l) = SUM(vwxkl(i,k,1:N30min)) / N30min
          wptxkl(i,k,l) = SUM(wptxkl(i,k,1:N30min)) / N30min
          wqvxkl(i,k,l) = SUM(wqvxkl(i,k,1:N30min)) / N30min
          wpolxkl(i,k,l) = SUM(wpolxkl(i,k,1:N30min)) / N30min

          u3xkl(i,k,l) = SUM(u3xkl(i,k,1:N30min)) / N30min
          v3xkl(i,k,l) = SUM(v3xkl(i,k,1:N30min)) / N30min
          w3xkl(i,k,l) = SUM(w3xkl(i,k,1:N30min)) / N30min
          pt3xkl(i,k,l) = SUM(pt3xkl(i,k,1:N30min)) / N30min
          qv3xkl(i,k,l) = SUM(qv3xkl(i,k,1:N30min)) / N30min
          pol3xkl(i,k,l) = SUM(pol3xkl(i,k,1:N30min)) / N30min

        ENDDO
      ENDDO
      
          WRITE(*,*)"Last step variances and fluxes ok"

DO i=2,nx-1
DO k=1,nzsoil-1
          tsoilxkl(i,k,l) = SUM(tsoilxkl(i,k,1:N30min)) / N30min
          qsoilxkl(i,k,l) = SUM(qsoilxkl(i,k,1:N30min)) / N30min
ENDDO
ENDDO
          WRITE(*,*)"Soil variables ok"

     	where (u2moytp.ne.0.) 
            u3moytp=u3moytp/(ABS(u2moytp)**(3/2.))
     		u4moytp=u4moytp/(ABS(u2moytp)**(4/2.))
        elsewhere
            u3moytp=-999.
            u4moytp=-999.
        end where
     	where (v2moytp.ne.0.) 
			v3moytp=v3moytp/(ABS(v2moytp)**(3/2.))
			v4moytp=v4moytp/(ABS(v2moytp)**(4/2.))
        elsewhere
            v3moytp=-999.
            v4moytp=-999.
        end where

     	where (w2moytp.ne.0.) 
			w3moytp=w3moytp/(ABS(w2moytp)**(3/2.))
			w4moytp=w4moytp/(ABS(w2moytp)**(4/2.))
        elsewhere
            w3moytp=-999.
            w4moytp=-999.
        end where

        !print *,'pt3,pt2,skt=',pt3moytp(1:7,1),pt2moytp(1:7,1),pt3moytp(1:7,1)/(ABS(pt2moytp(1:7,1))**(3/2.))

     	where (pt2moytp.ne.0.) 
			pt3moytp=pt3moytp/(ABS(pt2moytp)**(3/2.))
			pt4moytp=pt4moytp/(ABS(pt2moytp)**(4/2.))
        elsewhere
            pt3moytp=-999.
            pt4moytp=-999.
        end where
        
     	where (qv2moytp.ne.0.) 
			qv3moytp=qv3moytp/(ABS(qv2moytp)**(3/2.))
			qv4moytp=qv4moytp/(ABS(qv2moytp)**(4/2.))
        elsewhere
            qv3moytp=-999.
            qv4moytp=-999.
        end where

     	where (pol2moytp.ne.0.) 
			pol3moytp=pol3moytp/(ABS(pol2moytp)**(3/2.))
			pol4moytp=pol4moytp/(ABS(pol2moytp)**(4/2.))
        elsewhere
            pol3moytp=-999.
            pol4moytp=-999.
        end where
        
        !where (abs(u3moytp).gt.1000) u3moytp=-999.
        !where (abs(v3moytp).gt.1000) v3moytp=-999.
        !where (abs(w3moytp).gt.1000) w3moytp=-999.
        !where (abs(pt3moytp).gt.1000) pt3moytp=-999.
        !where (abs(qv3moytp).gt.1000) qv3moytp=-999.
        !where (abs(pol3moytp).gt.1000) pol3moytp=-999.

        !where (abs(u4moytp).gt.1000) u4moytp=-999.
        !where (abs(v4moytp).gt.1000) v4moytp=-999.
        !where (abs(w4moytp).gt.1000) w4moytp=-999.
        !where (abs(pt4moytp).gt.1000) pt4moytp=-999.
        !where (abs(qv4moytp).gt.1000) qv4moytp=-999.
        !where (abs(pol4moytp).gt.1000) pol4moytp=-999.

        ! Replace Infinity values
        where (abs(u3moytp)>HUGE(abs(u3moytp))) u3moytp=-999.
        where (abs(v3moytp)>HUGE(abs(v3moytp))) v3moytp=-999.
        where (abs(w3moytp)>HUGE(abs(w3moytp))) w3moytp=-999.
        where (abs(pt3moytp)>HUGE(abs(pt3moytp))) pt3moytp=-999.
        where (abs(qv3moytp)>HUGE(abs(qv3moytp))) qv3moytp=-999.
        where (abs(pol3moytp)>HUGE(abs(pol3moytp))) pol3moytp=-999.

        where (abs(u4moytp)>HUGE(abs(u4moytp))) u4moytp=-999.
        where (abs(v4moytp)>HUGE(abs(v4moytp))) v4moytp=-999.
        where (abs(w4moytp)>HUGE(abs(w4moytp))) w4moytp=-999.
        where (abs(pt4moytp)>HUGE(abs(pt4moytp))) pt4moytp=-999.
        where (abs(qv4moytp)>HUGE(abs(qv4moytp))) qv4moytp=-999.
        where (abs(pol4moytp)>HUGE(abs(pol4moytp))) pol4moytp=-999.

        ! Replace nan values
        where (ieee_is_nan(u3moytp)) u3moytp=-999.
        where (ieee_is_nan(v3moytp)) v3moytp=-999.
        where (ieee_is_nan(w3moytp)) w3moytp=-999.
        where (ieee_is_nan(pt3moytp)) pt3moytp=-999.
        where (ieee_is_nan(qv3moytp)) qv3moytp=-999.
        where (ieee_is_nan(pol3moytp)) pol3moytp=-999.

        where (ieee_is_nan(u4moytp)) u4moytp=-999.
        where (ieee_is_nan(v4moytp)) v4moytp=-999.
        where (ieee_is_nan(w4moytp)) w4moytp=-999.
        where (ieee_is_nan(pt4moytp)) pt4moytp=-999.
        where (ieee_is_nan(qv4moytp)) qv4moytp=-999.
        where (ieee_is_nan(pol4moytp)) pol4moytp=-999.

	    DO k=1,nz-1

		IF (k.eq.1) THEN
		shflx_vent_moytp(k,:) = shflx_vent_moytp(k,:) - shflxmoytp(k,:,1)*ventmoytp(2,:)
		shflx_w_moytp(k,:) = shflx_w_moytp(k,:) - shflxmoytp(k,:,1)*wmoytp(2,:)
		shflx_pt_moytp(k,:) = shflx_pt_moytp(k,:) - shflxmoytp(k,:,1)*ptmoytp(2,:)
		shflx_qv_moytp(k,:) = shflx_qv_moytp(k,:) - shflxmoytp(k,:,1)*qvmoytp(2,:)
		shflx_pol_moytp(k,:) = shflx_pol_moytp(k,:) - shflxmoytp(k,:,1)*polmoytp(2,:)
	    shflx_TsC_moytp(k,:) = shflx_TsC_moytp(k,:) - shflxmoytp(k,:,1)*TsCmoytp(2,:,1)
		ELSE
		shflx_vent_moytp(k,:) = shflx_vent_moytp(k,:) - shflxmoytp(k,:,1)*ventmoytp(k,:)
		shflx_w_moytp(k,:) = shflx_w_moytp(k,:) - shflxmoytp(k,:,1)*wmoytp(k,:)
		shflx_pt_moytp(k,:) = shflx_pt_moytp(k,:) - shflxmoytp(k,:,1)*ptmoytp(k,:)
		shflx_qv_moytp(k,:) = shflx_qv_moytp(k,:) - shflxmoytp(k,:,1)*qvmoytp(k,:)
		shflx_pol_moytp(k,:) = shflx_pol_moytp(k,:) - shflxmoytp(k,:,1)*polmoytp(k,:)
	    shflx_TsC_moytp(k,:) = shflx_TsC_moytp(k,:) - shflxmoytp(k,:,1)*TsCmoytp(k,:,1)
		ENDIF
		shflx_tsoil_moytp(k,:) = shflx_tsoil_moytp(k,:) - shflxmoytp(k,:,1)*tsoilmoytp(1,:)
		shflx_qsoil_moytp(k,:) = shflx_qsoil_moytp(k,:) - shflxmoytp(k,:,1)*qsoilmoytp(1,:)

		IF (k.eq.1) THEN
		latflx_vent_moytp(k,:) = latflx_vent_moytp(k,:) - latflxmoytp(k,:,1)*ventmoytp(2,:)
		latflx_w_moytp(k,:) = latflx_w_moytp(k,:) - latflxmoytp(k,:,1)*wmoytp(2,:)
		latflx_pt_moytp(k,:) = latflx_pt_moytp(k,:) - latflxmoytp(k,:,1)*ptmoytp(2,:)
		latflx_qv_moytp(k,:) = latflx_qv_moytp(k,:) - latflxmoytp(k,:,1)*qvmoytp(2,:)
		latflx_pol_moytp(k,:) = latflx_pol_moytp(k,:) - latflxmoytp(k,:,1)*polmoytp(2,:)
	    latflx_TsC_moytp(k,:) = latflx_TsC_moytp(k,:) - latflxmoytp(k,:,1)*TsCmoytp(2,:,1)
		ELSE
		latflx_vent_moytp(k,:) = latflx_vent_moytp(k,:) - latflxmoytp(k,:,1)*ventmoytp(k,:)
		latflx_w_moytp(k,:) = latflx_w_moytp(k,:) - latflxmoytp(k,:,1)*wmoytp(k,:)
		latflx_pt_moytp(k,:) = latflx_pt_moytp(k,:) - latflxmoytp(k,:,1)*ptmoytp(k,:)
		latflx_qv_moytp(k,:) = latflx_qv_moytp(k,:) - latflxmoytp(k,:,1)*qvmoytp(k,:)
		latflx_pol_moytp(k,:) = latflx_pol_moytp(k,:) - latflxmoytp(k,:,1)*polmoytp(k,:)
	    latflx_TsC_moytp(k,:) = latflx_TsC_moytp(k,:) - latflxmoytp(k,:,1)*TsCmoytp(k,:,1)
		ENDIF
		latflx_tsoil_moytp(k,:) = latflx_tsoil_moytp(k,:) - latflxmoytp(k,:,1)*tsoilmoytp(1,:)
		latflx_qsoil_moytp(k,:) = latflx_qsoil_moytp(k,:) - latflxmoytp(k,:,1)*qsoilmoytp(1,:)

		IF (k.eq.1) THEN
		co2flx_vent_moytp(k,:) = co2flx_vent_moytp(k,:) - co2flxmoytp(k,:,1)*ventmoytp(2,:)
		co2flx_w_moytp(k,:) = co2flx_w_moytp(k,:) - co2flxmoytp(k,:,1)*wmoytp(2,:)
		co2flx_pt_moytp(k,:) = co2flx_pt_moytp(k,:) - co2flxmoytp(k,:,1)*ptmoytp(2,:)
		co2flx_qv_moytp(k,:) = co2flx_qv_moytp(k,:) - co2flxmoytp(k,:,1)*qvmoytp(2,:)
		co2flx_pol_moytp(k,:) = co2flx_pol_moytp(k,:) - co2flxmoytp(k,:,1)*polmoytp(2,:)
	    co2flx_TsC_moytp(k,:) = co2flx_TsC_moytp(k,:) - co2flxmoytp(k,:,1)*TsCmoytp(2,:,1)
		ELSE
		co2flx_vent_moytp(k,:) = co2flx_vent_moytp(k,:) - co2flxmoytp(k,:,1)*ventmoytp(k,:)
		co2flx_w_moytp(k,:) = co2flx_w_moytp(k,:) - co2flxmoytp(k,:,1)*wmoytp(k,:)
		co2flx_pt_moytp(k,:) = co2flx_pt_moytp(k,:) - co2flxmoytp(k,:,1)*ptmoytp(k,:)
		co2flx_qv_moytp(k,:) = co2flx_qv_moytp(k,:) - co2flxmoytp(k,:,1)*qvmoytp(k,:)
		co2flx_pol_moytp(k,:) = co2flx_pol_moytp(k,:) - co2flxmoytp(k,:,1)*polmoytp(k,:)
	    co2flx_TsC_moytp(k,:) = co2flx_TsC_moytp(k,:) - co2flxmoytp(k,:,1)*TsCmoytp(k,:,1)
		ENDIF
		co2flx_tsoil_moytp(k,:) = co2flx_tsoil_moytp(k,:) - co2flxmoytp(k,:,1)*tsoilmoytp(1,:)
		co2flx_qsoil_moytp(k,:) = co2flx_qsoil_moytp(k,:) - co2flxmoytp(k,:,1)*qsoilmoytp(1,:)

		IF (k.eq.1) THEN
		TsC_vent_moytp(k,:) = TsC_vent_moytp(k,:) - TsCmoytp(2,:,1)*ventmoytp(2,:)
		TsC_w_moytp(k,:) = TsC_w_moytp(k,:) - TsCmoytp(2,:,1)*wmoytp(2,:)
		TsC_pt_moytp(k,:) = TsC_pt_moytp(k,:) - TsCmoytp(2,:,1)*ptmoytp(2,:)
		TsC_qv_moytp(k,:) = TsC_qv_moytp(k,:) - TsCmoytp(2,:,1)*qvmoytp(2,:)
		TsC_pol_moytp(k,:) = TsC_pol_moytp(k,:) - TsCmoytp(2,:,1)*polmoytp(2,:)
	    TsC_TsC_moytp(k,:) = TsC_TsC_moytp(k,:) - TsCmoytp(2,:,1)*TsCmoytp(2,:,1)
		TsC_tsoil_moytp(k,:) = TsC_tsoil_moytp(k,:) - tsoilmoytp(1,:)*TsCmoytp(2,:,1)
		TsC_qsoil_moytp(k,:) = TsC_qsoil_moytp(k,:) - qsoilmoytp(1,:)*TsCmoytp(2,:,1)
		ELSE
		TsC_vent_moytp(k,:) = TsC_vent_moytp(k,:) - TsCmoytp(k,:,1)*ventmoytp(k,:)
		TsC_w_moytp(k,:) = TsC_w_moytp(k,:) - TsCmoytp(k,:,1)*wmoytp(k,:)
		TsC_pt_moytp(k,:) = TsC_pt_moytp(k,:) - TsCmoytp(k,:,1)*ptmoytp(k,:)
		TsC_qv_moytp(k,:) = TsC_qv_moytp(k,:) - TsCmoytp(k,:,1)*qvmoytp(k,:)
		TsC_pol_moytp(k,:) = TsC_pol_moytp(k,:) - TsCmoytp(k,:,1)*polmoytp(k,:)
	    TsC_TsC_moytp(k,:) = TsC_TsC_moytp(k,:) - TsCmoytp(k,:,1)*TsCmoytp(k,:,1)
		TsC_tsoil_moytp(k,:) = TsC_tsoil_moytp(k,:) - TsCmoytp(k,:,1)*tsoilmoytp(1,:)
		TsC_qsoil_moytp(k,:) = TsC_qsoil_moytp(k,:) - TsCmoytp(k,:,1)*qsoilmoytp(1,:)
		ENDIF

		ENDDO

	    	rnflx2moytp		= rnflx2moytp - rnflxmoytp(:,:,1)*rnflxmoytp(:,:,1)

	    	shflx2moytp		= shflx2moytp - shflxmoytp(:,:,1)*shflxmoytp(:,:,1)

	    	latflx2moytp	= latflx2moytp - latflxmoytp(:,:,1)*latflxmoytp(:,:,1)

	    	co2flx2moytp	= co2flx2moytp - co2flxmoytp(:,:,1)*co2flxmoytp(:,:,1)

	    	TsC2moytp		= TsC2moytp - TsCmoytp(:,:,1)*TsCmoytp(:,:,1)
	    	TsCsun2moytp		= TsCsun2moytp - TsCsunmoytp*TsCsunmoytp
	    	TsCshade2moytp		= TsCshade2moytp - TsCshademoytp*TsCshademoytp

	    DO k=1,nzsoil
	    	tsoil2moytp(k,:)		= tsoil2moytp(k,:)	- tsoilmoytp(k,:)*tsoilmoytp(k,:)
	    	qsoil2moytp(k,:)		= qsoil2moytp(k,:)	- qsoilmoytp(k,:)*qsoilmoytp(k,:)
	    ENDDO

!-----------------------------------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------------------------------
!-----------------------------------------------------------------------------------------------------------------

			print *,'---------------------------------------------------------'

			!print *,'ustar, wstar, thetavstar',ustar,wstar,thetavstar

			!Lobuk(l) = -ustar(l)**3/(0.40*9.81*((shflxmoytp_can(l)+shflxmoytp(1,l))/(Cpair*rho00)+0.608*(latflxmoytp_can(l)+latflxmoytp(1,l))/(Lvapr*rho00)))

			!print *,'Lobuk, -Zi/Lobuk',Lobuk,-pbldpth_moytp/Lobuk

			!print *,'---------------------------------------------------------'
!-----------------------------------------------------------------------------------------------------------------
	        CALL max_gradient(1,1,nz,ptbar(1,1,:)+ptmoytp(:,l),j3,dx,dy,dz,&
	                      max_ptgrad(l),&
	                      tem1,tem2,tem3,tem4)
	        CALL max_gradient(1,1,nz,qvbar(1,1,:)+qvmoytp(:,l),j3,dx,dy,dz,&
	                      max_qvgrad(l),&
	                      tem1,tem2,tem3,tem4)
	        CALL max_gradient(1,1,nz,polbar(1,1,:)+polmoytp(:,l),j3,dx,dy,dz,&
	                      max_polgrad(l),&
	                      tem1,tem2,tem3,tem4)

			!print *,'gradient max pt, qv, pol',max_ptgrad,max_qvgrad,max_polgrad
            
            CALL vert_gradient(1,1,nz,ptbar(1,1,:)+ptmoytp(:,l),j3,dx,dy,dz,&
	                      ptgrad(:,l),&
	                      tem1,tem2,tem3,tem4)



            !print *,'ustar,wstar,pbl=',ustar(1),wstar(1),pbldpth_moytp(1)
      deallocate ( j3 )
      deallocate(tem1)
      deallocate(tem2)
      deallocate(tem3)
      deallocate(tem4)
      deallocate(tem5)
!-----------------------------------------------------------------------------------------------------------------

      
   IF (nb_fil == 1) THEN

        CALL FOURIERTEC(coupe,nx,ny,nz,nzsoil,nt,x,y,zp,z,zpsoil,nb_fil,&
   		       uscal,vscal,wscal,pt,p,tke,pol,qv,&
        	   curtim,Hcanopee,wstarm,thetastar,qvstar,polstar,Cpair,Lvapr,rho00,&
               rnflx_3d,shflx_3d,latflx_3d,co2flx_3d,Tsc,tsoil,qsoil)

   ENDIF

!	  deallocate(zpsoil)
      DEALLOCATE (co2flx_3d)
      DEALLOCATE (shflx_3d)
      DEALLOCATE (latflx_3d)
      DEALLOCATE (rnflx_3d)
      DEALLOCATE (dragflx_3d)
      DEALLOCATE (TsC,TsC_sun,TsC_shade)
      DEALLOCATE (tsoil_arps)
      DEALLOCATE (qsoil_arps)
      DEALLOCATE (tsoil)
      DEALLOCATE (qsoil)


!_sortie Tecplot


        CALL SORTIDYNTEC(nb_fil,nx,ny,nz,rotation,curtim,x,y,z,zp,time_arps,time_arps2,&
		
		    ubar,vbar,rhobar,pbar,ptbar,qvbar,polbar,&

     		umoytp,vmoytp,wmoytp,pmoytp,ptmoytp,qvmoytp,polmoytp,&

     		u2moytp,v2moytp,w2moytp,p2moytp,pt2moytp,qv2moytp,pol2moytp,&
			
			uwmoytp,vwmoytp,uvmoytp,wpmoytp,wptmoytp,wqvmoytp,wpolmoytp,&

     		tkemoytp,&

			u3moytp,v3moytp,w3moytp,pt3moytp,qv3moytp,pol3moytp,&

			u4moytp,v4moytp,w4moytp,pt4moytp,qv4moytp,pol4moytp,&
			
			Hcanopee,pbldpth_moytp,shflxmoytp_can(:,1)+shflxmoytp(1,:,1),latflxmoytp_can(:,1)+latflxmoytp(1,:,1),co2flxmoytp_can(:,1)+co2flxmoytp(1,:,1),&

			uwsousmoytp,vwsousmoytp,wptsousmoytp,wqvsousmoytp,wpolsousmoytp,&
			
			kref,zLobuk,wstar,wstarm,ustar,thetastar,thetavstar,qvstar,polstar,thetamoycts,ptgrad,&

                 shflxmoytp,latflxmoytp,co2flxmoytp,rho00,&
              
            uwI,uwII,uwIII,uwIV,uwInb,uwIInb,uwIIInb,uwIVnb,&
               uwIm,uwIIm,uwIIIm,uwIVm,uwInbm,uwIInbm,uwIIInbm,uwIVnbm,&
               wtI,wtII,wtIII,wtIV,wtInb,wtIInb,wtIIInb,wtIVnb,&
               wtIm,wtIIm,wtIIIm,wtIVm,wtInbm,wtIInbm,wtIIInbm,wtIVnbm,&
               wqI,wqII,wqIII,wqIV,wqInb,wqIInb,wqIIInb,wqIVnb,&
               wqIm,wqIIm,wqIIIm,wqIVm,wqInbm,wqIInbm,wqIIInbm,wqIVnbm,&
               wcI,wcII,wcIII,wcIV,wcInb,wcIInb,wcIIInb,wcIVnb,&
               wcIm,wcIIm,wcIIIm,wcIVm,wcInbm,wcIInbm,wcIIInbm,wcIVnbm,&
                TsCmoytp,TsCsunmoytp,TsCshademoytp&
        )


!-----------------------------------------------------------------------
      !do k=1,kref+5
      !print *,'rn=',zpscal(1,1,k),rnflxmoytp(k,58)
      !enddo

    IF (MUSICA.EQ.1) THEN

      OPEN(95,file='Flux_time.plt',form='formatted')

      WRITE(95,*)' TITLE="TITLE"'
      WRITE(95,'(a)')'VARIABLES= "time" "z/L" "zi" "ustar" "Rn_soil" "Hens_soil" "LE_soil" "CO2_soil"&
	           "Rn_can" "Hsens_can" "LE_can" "CO2_can" "Rn_mai" "Hsens_mai" "LE_mai" "CO2_mai" "Rn_tot" "Hsens_tot" "LE_tot" "CO2_tot"&
                   "Pt_cantop" "radsw" "-(z-zd)/L" "wstar" "wstarm" "radlwin"'
     
      WRITE(95,*) 'ZONE T="CHATS_ARPS", I=',nb_fil
	   
      DO l=1,nb_fil
	     WRITE(95,*)time_arps(l),zLobuk(kref,l),pbldpth_moytp(l),&
		        ustar(l),rnflxmoytp(1,l,1),shflxmoytp(1,l,1),latflxmoytp(1,l,1),co2flxmoytp(1,l,1),&
                rnflxmoytp_can(l,2),shflxmoytp_can(l,2),latflxmoytp_can(l,2),co2flxmoytp_can(l,2),&
                rnflxmoytp_can(l,3),shflxmoytp_can(l,3),latflxmoytp_can(l,3),co2flxmoytp_can(l,3),&
                rnflxmoytp_can(l,1)+rnflxmoytp(1,l,1),shflxmoytp_can(l,1)+shflxmoytp(1,l,1),&
                latflxmoytp_can(l,1)+latflxmoytp(1,l,1),co2flxmoytp_can(l,1)+co2flxmoytp(1,l,1),&
                (ptbar(1,1,kref)+ptmoytp(kref,l)),radsw_musica(l),-0.3*zLobuk(kref,l),&
                wstar(l),wstarm(l),radlwin_musica(l)
      ENDDO
	
	  CLOSE(95)

IF (HETEROGENY.EQ.1) THEN

    WRITE(*,*)"Beginning of writing"
    OPEN(95,file='Flux_time_y.plt',form='formatted')

    WRITE(95,*)' TITLE="TITLE"'
    WRITE(95,'(a)')'VARIABLES= "time"&
           "Rn_soil_can" "Hens_soil_can" "LE_soil_can" "CO2_soil_can"&
           "Rn_soil_mai" "Hens_soil_mai" "LE_soil_mai" "CO2_soil_mai"&
           "Rn_can" "Hsens_can" "LE_can" "CO2_can"&
           "Rn_mai" "Hsens_mai" "LE_mai" "CO2_mai"&
           "CO2_k2_can" "CO2_k3_can"&
           "Rn_tot_can" "Hsens_tot_can" "LE_tot_can" "CO2_tot_can"&
           "Rn_tot_mai" "Hsens_tot_mai" "LE_tot_mai" "CO2_tot_mai"&
           "uw_can" "H_turb_can" "LE_turb_can" "wpol_can"&
           "uw_mai" "H_turb_mai" "LE_turb_mai" "wpol_mai"&
           "radsw_mus" "radlwin_mus" "tsoil_mus" "qsoil_mus"&
           "Tsurf_low_mean_can" "Tsurf_mean_mai" "Tsurf_mid_pct_can" "Tsurf_top_pct_can" "Tsurf_pct_mai"&
           "Rn_local_soil_can" "Rn_local_soil_mai" "Rn_local_mid_can" "Rn_local_mid_mai"'
   
    WRITE(95,*) 'ZONE T="CHATS_ARPS", I=',nb_fil
   
    DO l=1,nb_fil
     WRITE(95,*)time_arps(l),&
              rnflxmoytp(1,l,2),shflxmoytp(1,l,2),latflxmoytp(1,l,2),co2flxmoytp(1,l,2),&
              rnflxmoytp(1,l,3),shflxmoytp(1,l,3),latflxmoytp(1,l,3),co2flxmoytp(1,l,3),&
              rnflxmoytp_can(l,2),shflxmoytp_can(l,2),latflxmoytp_can(l,2),co2flxmoytp_can(l,2),&
              rnflxmoytp_can(l,3),shflxmoytp_can(l,3),latflxmoytp_can(l,3),co2flxmoytp_can(l,3),&
              co2flxmoytp(2,l,2),co2flxmoytp(3,l,2),&
              rnflxmoytp_can(l,2)+rnflxmoytp(1,l,2),shflxmoytp_can(l,2)+shflxmoytp(1,l,2),&
              latflxmoytp_can(l,2)+latflxmoytp(1,l,2),co2flxmoytp_can(l,2)+co2flxmoytp(1,l,2),&
              rnflxmoytp_can(l,3)+rnflxmoytp(1,l,3),shflxmoytp_can(l,3)+shflxmoytp(1,l,3),&
              latflxmoytp_can(l,3)+latflxmoytp(1,l,3),co2flxmoytp_can(l,3)+co2flxmoytp(1,l,3),&
              uwxkl(txtraces(Nxtraces),12,l)+uwsousxkl(txtraces(Nxtraces),12,l),&
              rhobar(5,5,12)*cpair*(wptxkl(txtraces(Nxtraces),12,l)+wptsousxkl(txtraces(Nxtraces),12,l)),&
              rhobar(5,5,12)*Lvapr*(wqvxkl(txtraces(Nxtraces),12,l)+wqvsousxkl(txtraces(Nxtraces),12,l)),&
              wpolxkl(txtraces(Nxtraces),12,l)+wpolsousxkl(txtraces(Nxtraces),12,l),&
              uwxkl(txtraces(1),3,l)+uwsousxkl(txtraces(1),3,l),&
              rhobar(5,5,3)*cpair*(wptxkl(txtraces(1),3,l)+wptsousxkl(txtraces(1),3,l)),&
              rhobar(5,5,3)*Lvapr*(wqvxkl(txtraces(1),3,l)+wqvsousxkl(txtraces(1),3,l)),&
              wpolxkl(txtraces(1),3,l)+wpolsousxkl(txtraces(1),3,l),&
              radsw_musica(l),radlwin_musica(l),&
              tsoil_musica(3,l),qsoil_musica(3,l),&
              TsCmoytp(2,l,2), TsCmoytp(2,l,3), TsCmoytp(6,l,4), TsCmoytp(11,l,4), TsCmoytp(2,l,5),&
              rnflxmoytp(1,l,4),rnflxmoytp(1,l,5),rnflxmoytp(6,l,4),rnflxmoytp(2,l,5)
    ENDDO

  CLOSE(95)

ENDIF


       DEALLOCATE(radsw_musica,radlwin_musica)
       DEALLOCATE(tsoil_musica,qsoil_musica)

    ENDIF !MUSICA

      
      !-------------------------------------------------
      OPEN(95,file='Profil_correlation.plt',form='formatted')

      WRITE(95,*)' TITLE="TITLE"'
      WRITE(95,'(a)')'VARIABLES= "z" "flux_vent_moytp" "flux_w_moytp" "flux_pt_moytp" "flux_qv_moytp" "flux_pol_moytp"&
	           "flux_TsC_moytp" "flux_tsoil_moytp" "flux_qsoil_moytp"'
     
      WRITE(95,*) 'ZONE T="Hsens", I=',nz-1,'J=',nb_fil
	   
      DO l=1,nb_fil
      k=1
	     WRITE(95,*)0.,&
		        shflx_vent_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(vent2moytp(2,l)))),&
		        shflx_w_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(w2moytp(2,l)))),&
				shflx_pt_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(pt2moytp(2,l)))),&
				shflx_qv_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(qv2moytp(2,l)))),&
				shflx_pol_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(pol2moytp(2,l)))),&
	            shflx_TsC_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(TsC2moytp(2,l)))),&
				shflx_tsoil_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(tsoil2moytp(k,l)))),&
				shflx_qsoil_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(qsoil2moytp(k,l))))
	  DO k=2,nz-1
	     WRITE(95,*)zpscal(1,1,k),&
		        shflx_vent_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(vent2moytp(k,l)))),&
		        shflx_w_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(w2moytp(k,l)))),&
				shflx_pt_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(pt2moytp(k,l)))),&
				shflx_qv_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(qv2moytp(k,l)))),&
				shflx_pol_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(pol2moytp(k,l)))),&
	            shflx_TsC_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(TsC2moytp(k,l)))),&
				shflx_tsoil_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(tsoil2moytp(1,l)))),&
				shflx_qsoil_moytp(k,l)/MAX(0.000000001,(SQRT(shflx2moytp(k,l))*SQRT(qsoil2moytp(1,l))))
      ENDDO
      ENDDO
	
      WRITE(95,*) 'ZONE T="Latente", I=',nz-2,'J=',nb_fil

      DO l=1,nb_fil
      k=1
	     WRITE(95,*)0.,&
		        latflx_vent_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(vent2moytp(2,l)))),&
		        latflx_w_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(w2moytp(2,l)))),&
				latflx_pt_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(pt2moytp(2,l)))),&
				latflx_qv_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(qv2moytp(2,l)))),&
				latflx_pol_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(pol2moytp(2,l)))),&
	            latflx_TsC_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(TsC2moytp(2,l)))),&
				latflx_tsoil_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(tsoil2moytp(k,l)))),&
				latflx_qsoil_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(qsoil2moytp(k,l))))
	  DO k=2,nz-1
	     WRITE(95,*)zpscal(1,1,k),&
		        latflx_vent_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(vent2moytp(k,l)))),&
		        latflx_w_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(w2moytp(k,l)))),&
				latflx_pt_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(pt2moytp(k,l)))),&
				latflx_qv_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(qv2moytp(k,l)))),&
				latflx_pol_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(pol2moytp(k,l)))),&
	            latflx_TsC_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(TsC2moytp(k,l)))),&
				latflx_tsoil_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(tsoil2moytp(1,l)))),&
				latflx_qsoil_moytp(k,l)/MAX(0.000000001,(SQRT(latflx2moytp(k,l))*SQRT(qsoil2moytp(1,l))))
      ENDDO
      ENDDO
	
      WRITE(95,*) 'ZONE T="CO2flux", I=',nz-2,'J=',nb_fil

      DO l=1,nb_fil      
      k=1
	     WRITE(95,*)0.,&
		        co2flx_vent_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(vent2moytp(2,l)))),&
		        co2flx_w_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(w2moytp(2,l)))),&
				co2flx_pt_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(pt2moytp(2,l)))),&
				co2flx_qv_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(qv2moytp(2,l)))),&
				co2flx_pol_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(pol2moytp(2,l)))),&
	            co2flx_TsC_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(TsC2moytp(2,l)))),&
				co2flx_tsoil_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(tsoil2moytp(k,l)))),&
				co2flx_qsoil_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(qsoil2moytp(k,l))))
	  DO k=2,nz-1
	     WRITE(95,*)zpscal(1,1,k),&
		        co2flx_vent_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(vent2moytp(k,l)))),&
		        co2flx_w_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(w2moytp(k,l)))),&
				co2flx_pt_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(pt2moytp(k,l)))),&
				co2flx_qv_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(qv2moytp(k,l)))),&
				co2flx_pol_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(pol2moytp(k,l)))),&
	            co2flx_TsC_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(TsC2moytp(k,l)))),&
				co2flx_tsoil_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(tsoil2moytp(1,l)))),&
				co2flx_qsoil_moytp(k,l)/MAX(0.000000001,(SQRT(co2flx2moytp(k,l))*SQRT(qsoil2moytp(1,l))))
      ENDDO
      ENDDO
	
      WRITE(95,*) 'ZONE T="TsC", I=',nz-2,'J=',nb_fil

      DO l=1,nb_fil
      k=1
	     WRITE(95,*)0.,&
		        TsC_vent_moytp(k,l)/MAX(0.000000001,(SQRT(tsoil2moytp(k,l))*SQRT(vent2moytp(2,l)))),&
		        TsC_w_moytp(k,l)/MAX(0.000000001,(SQRT(tsoil2moytp(k,l))*SQRT(w2moytp(2,l)))),&
				TsC_pt_moytp(k,l)/MAX(0.000000001,(SQRT(tsoil2moytp(k,l))*SQRT(pt2moytp(2,l)))),&
				TsC_qv_moytp(k,l)/MAX(0.000000001,(SQRT(tsoil2moytp(k,l))*SQRT(qv2moytp(2,l)))),&
				TsC_pol_moytp(k,l)/MAX(0.000000001,(SQRT(tsoil2moytp(k,l))*SQRT(pol2moytp(2,l)))),&
	            TsC_TsC_moytp(k,l)/MAX(0.000000001,(SQRT(tsoil2moytp(k,l))*SQRT(TsC2moytp(2,l)))),&
				TsC_tsoil_moytp(k,l)/MAX(0.000000001,(SQRT(tsoil2moytp(k,l))*SQRT(tsoil2moytp(k,l)))),&
				TsC_qsoil_moytp(k,l)/MAX(0.000000001,(SQRT(tsoil2moytp(k,l))*SQRT(qsoil2moytp(k,l))))
	  DO k=2,nz-1
	     WRITE(95,*)zpscal(1,1,k),&
		        TsC_vent_moytp(k,l)/MAX(0.000000001,(SQRT(TsC2moytp(k,l))*SQRT(vent2moytp(k,l)))),&
		        TsC_w_moytp(k,l)/MAX(0.000000001,(SQRT(TsC2moytp(k,l))*SQRT(w2moytp(k,l)))),&
				TsC_pt_moytp(k,l)/MAX(0.000000001,(SQRT(TsC2moytp(k,l))*SQRT(pt2moytp(k,l)))),&
				TsC_qv_moytp(k,l)/MAX(0.000000001,(SQRT(TsC2moytp(k,l))*SQRT(qv2moytp(k,l)))),&
				TsC_pol_moytp(k,l)/MAX(0.000000001,(SQRT(TsC2moytp(k,l))*SQRT(pol2moytp(k,l)))),&
	            TsC_TsC_moytp(k,l)/MAX(0.000000001,(SQRT(TsC2moytp(k,l))*SQRT(TsC2moytp(k,l)))),&
				TsC_tsoil_moytp(k,l)/MAX(0.000000001,(SQRT(TsC2moytp(k,l))*SQRT(tsoil2moytp(1,l)))),&
				TsC_qsoil_moytp(k,l)/MAX(0.000000001,(SQRT(TsC2moytp(k,l))*SQRT(qsoil2moytp(1,l))))
      ENDDO
      ENDDO
	
	  CLOSE(95)


!----------------------------------------------------------------------!
!
!            MYRTILLE : création fichiers moyennes sur y               !
!
!----------------------------------------------------------------------!

! paramètres utilisés : Cpair = 1010, Lvapr = 2.50078E6, rho00 = rhobar(5,5,kref)

IF (HETEROGENY.EQ.1) THEN
    

        
        
    WRITE(*,*)"Beginning of writing Champs"

    OPEN(95, FILE='Champs_y.plt', FORM='formatted', STATUS='unknown', IOSTAT=istat)
    WRITE(95,*)' TITLE="Grandeurs moyennees sur y pour les champs 2D"'
    WRITE(95,'(a)')'VARIABLES= "x" "z" "u" "v" "w" &
                    "unorm" "vnorm" "wnorm" &
                    "p" "pt" "qv" "pol" &
                    "ucart" "vcart" "zLobuk" "zi" "z_zi" &
                    "pttot" "qvtot" "poltot" &
                    "ptot_nonnorm" "pttot_nonnorm" "qvtot_nonnorm" "poltot_nonnorm" &
                    "Tair" "RH" "vpd" &
                    "Tair2" "RH2" &
                    "ubar" "wbar" "pbar" "ptbar" "qvbar" "polbar" &
                    "TKE" "TKE_nonnorm" "winddir" &
                    "ustar" "wstar" "wstarm" "thetastar" "qstar" "polstar" &
                    "u2" "v2" "w2" "pt2" "qv2" "pol2" &
                    "u2_nonnorm" "v2_nonnorm" "w2_nonnorm" &
                    "pt2_nonnorm" "qv2_nonnorm" "pol2_nonnorm" &
                    "u3norm" "v3norm"  "w3norm" "pt3norm" "qv3norm" "pol3norm" &
                    "uw" "wpt" "wqv" "wpol" &
                    "uw_nonnorm" "wpt_nonnorm" "wqv_nonnorm" "wpol_nonnorm" &
                    "ruw" "rwt" "rwq" "rwc" &
                    "CO2flxmus" "LEflxmus" "Hflxmus" "Rnflxmus" "Dragflxmus" &
                    "TsC" "TsCsun" "TsCshade" "w_u"'

    !fph=INT( 3600 / tintv_dmpin )

    !DO l=fph+1, nb_fil, fph !on fait la moyenne toutes les heures des fichiers de sortie qui composent l’heure
    !DO l = 1, Nttraces !Parcourir tous les t d’intérêt
        !WRITE(95,*) 'ZONE T="temps=',time_arps(tttraces(l)),'", I=',nx-2,'J=',nz-1
        WRITE(95,*) 'ZONE T="temps=',0,'", I=',nx-3,'J=',nz-2
        l=tttraces(Nttraces)
        DO k=2, nz-1
          DO i=2, nx-2
          
            if (uxkl(i,k,l).ne.0.) then
               wuratio=wxkl(i,k,l)/uxkl(i,k,l)
            else
               wuratio=-999.
            endif
            !ici, on écrit les résultats de la moyenne en y pour chaque t d’intérêt défini dans ttttraces
            !Recalcul de xscal au vol puisqu’il a été deallocate avant
            !TKE: 1/2(u2+v2+w2), la tke de sous-maille est déjà inclue pour un tiers à chaque fois dans chacune des variances.
            WRITE(95,*)0.5*(x(i)+x(i+1)),0.5*(zpscal(i,1,k)+zpscal(i+1,1,k)),&
            
            uxkl(i,k,l),vxkl(i,k,l),wxkl(i,k,l),&
            uxkl(i,k,l)/wstarm(l),vxkl(i,k,l)/wstarm(l),(wxkl(i,k,l)+wbar(1,1,k))/wstarm(l),&
            (pxkl(i,k,l)+pbar(1,1,k)-pbar(1,1,kref)-SUM(pmoytp(kref,tttraces(:)))/Nttraces),&            
            (ptxkl(i,k,l)+ptbar(1,1,k)-ptbar(1,1,kref)-SUM(ptmoytp(kref,tttraces(:)))/Nttraces)/thetastar(l),&
            (qvxkl(i,k,l)+qvbar(1,1,k)-qvbar(1,1,kref)-SUM(qvmoytp(kref,tttraces(:)))/Nttraces)/qvstar(l),&
            (polxkl(i,k,l)+polbar(1,1,k)-polbar(1,1,kref)-SUM(polmoytp(kref,tttraces(:)))/Nttraces)/polstar(l),&
            
            ucartxkl(i,k,l),vcartxkl(i,k,l),&
            SUM(zLobuk(k,tttraces(:)))/Nttraces,SUM(pbldpth_moytp(tttraces(:)))/Nttraces,SUM(zpscal(1,1,k)/pbldpth_moytp(tttraces(:)))/Nttraces,&

            ptxkl(i,k,l)+ptbar(1,1,k)-ptbar(1,1,kref)-SUM(ptmoytp(kref,tttraces(:)))/Nttraces,&
            qvxkl(i,k,l)+qvbar(1,1,k)-qvbar(1,1,kref)-SUM(qvmoytp(kref,tttraces(:)))/Nttraces,&
            polxkl(i,k,l)+polbar(1,1,k)-polbar(1,1,kref)-SUM(polmoytp(kref,tttraces(:)))/Nttraces,&
            
            pxkl(i,k,l)+pbar(1,1,k),&
            ptxkl(i,k,l)+ptbar(1,1,k),&
            qvxkl(i,k,l)+qvbar(1,1,k),&
            polxkl(i,k,l)+polbar(1,1,k),&
            
            txkl(i,k,l),rhxkl(i,k,l),vpdxkl(i,k,l),&
            t2xkl(i,k,l),rh2xkl(i,k,l),&
            ubar(1,1,k)/wstarm(l),wbar(1,1,k)/wstarm(l),pbar(1,1,k),ptbar(1,1,k)/thetastar(l),qvbar(1,1,k)/qvstar(l),polbar(1,1,k)/polstar(l),&
            
            (0.5*(u2xkl(i,k,l)+v2xkl(i,k,l)+w2xkl(i,k,l))+tkemoyxkl(i,k,l))/wstarm(l)**2,&
            (0.5*(u2xkl(i,k,l)+v2xkl(i,k,l)+w2xkl(i,k,l))+tkemoyxkl(i,k,l)),&
            thetaxkl(i,k,l),ustar(l),wstar(l),wstarm(l),&
            thetavstar(l),qvstar(l),polstar(l),&
            SQRT(u2xkl(i,k,l)+2/3*tkemoyxkl(i,k,l))/wstarm(l),&
            SQRT(v2xkl(i,k,l)+2/3*tkemoyxkl(i,k,l))/wstarm(l),&
            SQRT(w2xkl(i,k,l)+2/3*tkemoyxkl(i,k,l))/wstarm(l),&
            SQRT(pt2xkl(i,k,l))/thetastar(l),&
            SQRT(qv2xkl(i,k,l))/qvstar(l),&
            SQRT(pol2xkl(i,k,l))/polstar(l),&
            
            SQRT(u2xkl(i,k,l)+2/3*tkemoyxkl(i,k,l)),&
            SQRT(v2xkl(i,k,l)+2/3*tkemoyxkl(i,k,l)),&
            SQRT(w2xkl(i,k,l)+2/3*tkemoyxkl(i,k,l)),&
            SQRT(pt2xkl(i,k,l)),SQRT(qv2xkl(i,k,l)),SQRT(pol2xkl(i,k,l)),&
            
            u3xkl(i,k,l),v3xkl(i,k,l),w3xkl(i,k,l),&
            pt3xkl(i,k,l),qv3xkl(i,k,l),pol3xkl(i,k,l),&
            
            (uwxkl(i,k,l)+uwsousxkl(i,k,l))/wstarm(l)/wstarm(l),&
            (wptxkl(i,k,l)+wptsousxkl(i,k,l))/wstarm(l)/thetastar(l),&
            (wqvxkl(i,k,l)+wqvsousxkl(i,k,l))/wstarm(l)/qvstar(l),&
            (wpolxkl(i,k,l)+wpolsousxkl(i,k,l))/wstarm(l)/polstar(l),&
            
            uwxkl(i,k,l)+uwsousxkl(i,k,l),&
            wptxkl(i,k,l)+wptsousxkl(i,k,l),&
            wqvxkl(i,k,l)+wqvsousxkl(i,k,l),&
            wpolxkl(i,k,l)+wpolsousxkl(i,k,l),&
            
            SUM(ruwxkl(i,k,tttraces(:)))/Nttraces,SUM(rwptxkl(i,k,tttraces(:)))/Nttraces,SUM(rwqvxkl(i,k,tttraces(:)))/Nttraces,SUM(rwpolxkl(i,k,tttraces(:)))/Nttraces,&
            co2flxmoyxkl(i,k,l),latflxmoyxkl(i,k,l),shflxmoyxkl(i,k,l),rnflxmoyxkl(i,k,l),dragflxmoyxkl(i,k,l),&
            TsCxkl(i,k,l),TsCsunxkl(i,k,l),TsCshadexkl(i,k,l),&
            wuratio
            ENDDO
        ENDDO


    CLOSE(95)

    write(*,*) 'Écriture du fichier champs_y.plt réussie'


    OPEN(95, FILE='Champs_y_soil.plt', FORM='formatted', STATUS='unknown', IOSTAT=istat)
    WRITE(95,*)' TITLE="Grandeurs moyennees sur y pour les profils verticaux"'
    WRITE(95,'(a)')'VARIABLES= "x" "z" "tsoil" "qsoil"'

    DO l = 1, Nttraces !Parcourir tous les t d’intérêt
        WRITE(95,*) 'ZONE T="temps=',time_arps(tttraces(l)),'", I=',nx-2,'J=',nzsoil
        DO k=1, nzsoil
          DO i=1, nx-2
            WRITE(95,*)0.5*(x(i)+x(i+1)),zpsoil(i,1,k),&
                    tsoilxkl(i,k,tttraces(l)),qsoilxkl(i,k,tttraces(l))
          ENDDO
        ENDDO
    ENDDO
    CLOSE(95)



    OPEN(95, FILE='Profil_moy_y.plt', FORM='formatted', STATUS='unknown', IOSTAT=istat)
    WRITE(95,*)' TITLE="Grandeurs moyennees sur y pour les profils verticaux"'
    WRITE(95,'(a)')'VARIABLES= "z" "time" "u" "w" "pt" "qv" "pol" &
                    "ubar" "wbar" "ptbar" "qvbar" "polbar" &
                    "winddir" &
                    "ustar" "wstarm" "thetastar" "qvstar" "polstar" &
                    "u2" "w2" "pt2" "qv2" "pol2" &
                    "u3norm" "w3norm" "pt3norm" "qv3norm" "pol3norm" &
                    "uw" "wpt" "wqv" "wpol" "zsurl"'
                    
      DO i=1, Nxtraces
        !uxkl contient tous les indices de x. Ici, on consulte seulement les indices contenus dans txtraces.
        WRITE(95,*) 'ZONE T="x=',txtraces(i),'", I=',nz-1,'J=',nb_fil
        DO l=1, nb_fil
          DO k=1, nz-1
            WRITE(95,*)zpscal(txtraces(i),1,k),time_arps(l),&
            uxkl(txtraces(i),k,l),wxkl(txtraces(i),k,l),&
            ptxkl(txtraces(i),k,l),qvxkl(txtraces(i),k,l),polxkl(txtraces(i),k,l),&
            ubar(1,1,k),wbar(1,1,k),ptbar(1,1,k),qvbar(1,1,k),polbar(1,1,k),&
            thetaxkl(txtraces(i),k,l),&
            ustar(l),wstarm(l),thetastar(l),qvstar(l),polstar(l),&
            u2xkl(txtraces(i),k,l),w2xkl(txtraces(i),k,l),&
            pt2xkl(txtraces(i),k,l),qv2xkl(txtraces(i),k,l),pol2xkl(txtraces(i),k,l),&
            u3xkl(txtraces(i),k,l),w3xkl(txtraces(i),k,l),&
            pt3xkl(txtraces(i),k,l),qv3xkl(txtraces(i),k,l),pol3xkl(txtraces(i),k,l),&
            uwxkl(txtraces(i),k,l)+uwsousxkl(txtraces(i),k,l),wptxkl(txtraces(i),k,l)+wptsousxkl(txtraces(i),k,l),&
            wqvxkl(txtraces(i),k,l)+wqvsousxkl(txtraces(i),k,l),wpolxkl(txtraces(i),k,l)+wpolsousxkl(txtraces(i),k,l),zsurlxkl(txtraces(i),k,l)
          ENDDO
        ENDDO
      ENDDO

      CLOSE(95)
      
      write(*,*) 'Écriture du fichier profil_moy_y.plt réussie'
ENDIF !HETEROGENY

IF (AUTOCORREL.EQ.1) THEN
    nyinv = 1./(ny-2)
    OPEN(95, FILE='Autocorrelation.plt', FORM='formatted', STATUS='unknown', IOSTAT=istat)
    WRITE(95,*)' TITLE="Autocorrel moy sur y et t attention recentrage"'
    WRITE(95,'(a)')'VARIABLES= "x" "z" "center" "itcorrel" "ktcorrel" "Ruu" "Rww"'! "Rpp" "Rwu" "Rtt" "Rwt"'! "Ruul" "Rwwl" "Rttl"'
      DO center=1,Ncenters
        WRITE(*,*)"center",center,centers(center)
        DO it=1,Nxcorrel
          itcorrel = centers(center)+txcorrel(it)
          IF (itcorrel.lt.0) THEN
            itcorrel=nx-3-itcorrel
          ENDIF
          DO kt=1,Nkcorrel
            ktcorrel = kkcorrel(kt)
            WRITE(95,*) 'ZONE T="itcorrel=',itcorrel,'", I=',(2*demi_largeur_zone+1),'J=',height_max-1
            DO k=2, height_max
                DO i=centers(center)-demi_largeur_zone,centers(center)+demi_largeur_zone
                    WRITE(95,*)0.5*(x(i)+x(i+1)),zpscal(i,1,k),centers(center),itcorrel,ktcorrel,&
                    SUM(Ruu2d(i,2:ny-1,k,center,it,kt))*nyinv,SUM(Rww2d(i,2:ny-1,k,center,it,kt))*nyinv
                    !SUM(Rpp2d(i,2:ny-1,k,center,it,kt))*nyinv,SUM(Rwu2d(i,2:ny-1,k,center,it,kt))*nyinv,&
                    !SUM(Rtt2d(i,2:ny-1,k,center,it,kt))*nyinv,SUM(Rwt2d(i,2:ny-1,k,center,it,kt))*nyinv!,&
                    !SUM(Ruul(i,1:ny-1,k,center,it,kt))*nyinv,SUM(Rwwl(i,1:ny-1,k,center,it,kt))*nyinv,&
                    !SUM(Rttl(i,1:ny-1,k,center,it,kt))*nyinv
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
    CLOSE(95)
ENDIF

!-----------------------------------------------------------------------
!_Desallocation
      
      deallocate(ustar)
      deallocate(wstar)
      deallocate(wstarm)
      deallocate(thetastar)
      deallocate(thetavstar)
      deallocate(qvstar)
      deallocate(polstar)
      deallocate(max_ptgrad)
      deallocate(max_qvgrad)
      deallocate(max_polgrad)
      deallocate(ptgrad)


	  DEALLOCATE ( zpscal)
      deallocate ( x)
      deallocate ( y)
      deallocate ( zp )
      deallocate ( ubar )	! Base state u-velocity (m/s))
      deallocate ( vbar )	! Base state v-velocity (m/s))
      deallocate ( ptbar )	! Base state potential temperature (K))
      deallocate ( pbar )	! Base state pressure (Pascal))
      deallocate ( qvbar )	! Base state water vapor specific humidity (kg/kg))
      deallocate ( polbar )	! Base state water vapor specific humidity (kg/kg))
      deallocate ( u )	! Total u-velocity (m/s))
      deallocate ( v )	! Total v-velocity (m/s))
      deallocate ( w )	! Total w-velocity (m/s))
      deallocate ( ptprt )	! Perturbation potential temperature (K))
      deallocate ( pprt )	! Perturbation pressure (Pascal))
      deallocate ( uscal )	! Total u-velocity (m/s))
      deallocate ( vscal )	! Total v-velocity (m/s))
      deallocate ( wscal )	! Total w-velocity (m/s))
      deallocate ( V_total )	! Total horizontal-velocity (m/s))
      deallocate ( ventmoytp)		! 
      deallocate ( vent2moytp)		! 
      deallocate ( umoytp)		! 
      deallocate ( vmoytp)		! 
      deallocate ( wmoytp)		!
      deallocate ( u2moytp)		! 
      deallocate ( v2moytp)		! 
      deallocate ( w2moytp)		!
      deallocate ( p2moytp)		! 
      deallocate ( pt2moytp)		! 
      deallocate ( qv2moytp)		! 
      deallocate ( pol2moytp)		! 
      deallocate ( wpmoytp)		! 
      deallocate ( u3moytp)		! 
      deallocate ( v3moytp)		! 
      deallocate ( w3moytp)		!
      deallocate ( pt3moytp)		!
      deallocate ( qv3moytp)		!
      deallocate ( pol3moytp)		!
      deallocate ( u4moytp)		! 
      deallocate ( v4moytp)		! 
      deallocate ( w4moytp)		!
      deallocate ( pt4moytp)		!
      deallocate ( qv4moytp)		!
      deallocate ( pol4moytp)		!
      deallocate ( uvmoytp)		! 
      deallocate ( uwmoytp)		! 
      deallocate ( vwmoytp)		!
      deallocate ( wptmoytp)		!       
      deallocate ( wqvmoytp)		!       
      deallocate ( wpolmoytp)		!       
      deallocate ( tkemoytp)		!       
      deallocate ( qvmoytp)		!       
      deallocate ( polmoytp)		!       
      deallocate ( uwsousmoytp)		!       
      deallocate ( vwsousmoytp)		!       
      deallocate ( wptsousmoytp)		!       
      deallocate ( wqvsousmoytp)		!       
      deallocate ( wpolsousmoytp)		!       
      deallocate ( rnflxmoytp)		!       
      deallocate ( shflxmoytp)		!       
      deallocate ( latflxmoytp)		!       
      deallocate ( co2flxmoytp)		!       
      deallocate ( TsCmoytp,TsCsunmoytp,TsCshademoytp)		!       
      deallocate ( rnflx2moytp)		!       
      deallocate ( shflx2moytp)		!       
      deallocate ( latflx2moytp)		!       
      deallocate ( co2flx2moytp)		!       
      deallocate ( TsC2moytp,TsCsun2moytp,TsCshade2moytp)		!       
      deallocate ( tsoil2moytp)		!       
      deallocate ( qsoil2moytp)		!       
      deallocate ( qv )	! Water vapor specific humidity (kg/kg))
      deallocate ( pol )	
      deallocate ( pol_source )	
      deallocate ( pol_sed )	
      deallocate ( pol_imp )	
      deallocate ( pol_surf )	
      deallocate ( tke )	! Turbulent Kinetic Energy ((m/s))**2))
      deallocate ( kmv)
      deallocate ( kmh)	
      deallocate ( soiltyp )  ! Soil type
      deallocate ( vegtyp )	! Vegetation type
      deallocate ( roufns )	! Surface roughness
      deallocate ( veg )	        ! vegetation fraction
      deallocate ( qvsfc )	! Effective S. H. at the surface (kg/kg))
      deallocate ( wetcanp )	! Canopy water amount
      deallocate ( usflx )
      deallocate ( vsflx )
      deallocate ( ptsflx )
      deallocate ( qvsflx )
      deallocate ( polsflx )
      deallocate ( polsflx_3d )
     ! deallocate ( kkcorrel )
      deallocate ( zpsoil )


IF (HETEROGENY.EQ.1) THEN
      deallocate ( uxkl )
      deallocate (ucartxkl)
      deallocate (vcartxkl)
      deallocate ( vxkl )
      deallocate ( wxkl )
      deallocate ( pxkl )
      deallocate ( ptxkl )
      deallocate ( qvxkl )
      deallocate ( txkl )
      deallocate ( rhxkl )
      deallocate ( vpdxkl )
      deallocate ( t_3dmyr )
      deallocate ( rh_3dmyr )
      deallocate ( polxkl )
      deallocate ( thetaxkl )
      deallocate ( pt2xkl )
      deallocate ( qv2xkl )
      deallocate ( pol2xkl )
      deallocate ( u2xkl )
      deallocate ( v2xkl )
      deallocate ( w2xkl )
      deallocate ( u3xkl )
      deallocate ( v3xkl )
      deallocate ( w3xkl )
      deallocate ( pt3xkl )
      deallocate ( qv3xkl )
      deallocate ( pol3xkl )
      !deallocate ( u4xkl )
      !deallocate ( v4xkl )
      !deallocate ( w4xkl )
      deallocate ( uwsousxkl )
      deallocate ( wptsousxkl )
      deallocate ( wqvsousxkl )
      deallocate ( wpolsousxkl )
      deallocate ( uwxkl )
      deallocate ( wptxkl )
      deallocate ( wqvxkl )
      deallocate ( wpolxkl )
      deallocate ( ruwxkl )
      deallocate ( rwptxkl )
      deallocate ( rwqvxkl )
      deallocate ( rwpolxkl )
      deallocate ( shflxmoyxkl )
      deallocate ( latflxmoyxkl )
      deallocate ( co2flxmoyxkl )
      deallocate ( rnflxmoyxkl )
      deallocate ( dragflxmoyxkl )
      deallocate ( tkemoyxkl )
      deallocate ( zsurlxkl )
      deallocate ( TsCxkl )
      deallocate ( TsCsunxkl )
      deallocate ( TsCshadexkl )
      deallocate ( tsoilxkl )
      deallocate ( qsoilxkl )
      deallocate ( txtraces )
      deallocate ( txcorrel )
      deallocate ( tttraces )
ENDIF

IF (AUTOCORREL.EQ.1) THEN
      deallocate(Ruu2d)
      deallocate(Rww2d)
      !deallocate(Rpp2d)
      !deallocate(Rwu2d)
      !deallocate(Rtt2d)
      !deallocate(Rwt2d)
      !deallocate(Ruul)
      !deallocate(Rwwl)
      !deallocate(Rttl)
      deallocate(ufull)
      deallocate(wfull)
      !deallocate(pfull)
      !deallocate(ptfull)
      deallocate(umoyt)
      deallocate(wmoyt)
      !deallocate(pprtmoyt)
      !deallocate(ptprtmoyt)
      deallocate(uprime2)
      deallocate(wprime2)
      !deallocate(pprime2)
      !deallocate(ptprime2)
ENDIF
!      deallocate ( xscal )

!-----------------------------------------------------------------------
      deallocate(uprt)
      deallocate(vprt)
      deallocate(wprt)
      deallocate(wbar)
      deallocate(rhobar)

      deallocate(pt)
      deallocate(p)
      deallocate(ptmoytp)
      deallocate(pmoytp)

      deallocate(umoycts)
      deallocate(vmoycts)
      deallocate(thetamoycts)
      deallocate(time_arps,time_arps2)
!-----------------------------------------------------------------------

      deallocate (shflx_vent_moytp,shflx_w_moytp,shflx_pt_moytp,shflx_qv_moytp,shflx_pol_moytp,&
	            shflx_TsC_moytp,shflx_tsoil_moytp,shflx_qsoil_moytp)

      deallocate (latflx_vent_moytp,latflx_w_moytp,latflx_pt_moytp,latflx_qv_moytp,latflx_pol_moytp,&
	            latflx_TsC_moytp,latflx_tsoil_moytp,latflx_qsoil_moytp)

      deallocate (co2flx_vent_moytp,co2flx_w_moytp,co2flx_pt_moytp,co2flx_qv_moytp,co2flx_pol_moytp,&
	            co2flx_TsC_moytp,co2flx_tsoil_moytp,co2flx_qsoil_moytp)

      deallocate (TsC_vent_moytp,TsC_w_moytp,TsC_pt_moytp,TsC_qv_moytp,TsC_pol_moytp,&
	            TsC_TsC_moytp,TsC_tsoil_moytp,TsC_qsoil_moytp)

      deallocate (uwI,uwII,uwIII,uwIV,uwInb,uwIInb,uwIIInb,uwIVnb,&
               uwIm,uwIIm,uwIIIm,uwIVm,uwInbm,uwIInbm,uwIIInbm,uwIVnbm,&
               wtI,wtII,wtIII,wtIV,wtInb,wtIInb,wtIIInb,wtIVnb,&
               wtIm,wtIIm,wtIIIm,wtIVm,wtInbm,wtIInbm,wtIIInbm,wtIVnbm,&
               wqI,wqII,wqIII,wqIV,wqInb,wqIInb,wqIIInb,wqIVnb,&
               wqIm,wqIIm,wqIIIm,wqIVm,wqInbm,wqIInbm,wqIIInbm,wqIVnbm,&
               wcI,wcII,wcIII,wcIV,wcInb,wcIInb,wcIIInb,wcIVnb,&
               wcIm,wcIIm,wcIIIm,wcIVm,wcInbm,wcIInbm,wcIIInbm,wcIVnbm)


        STOP

	END


	
!*****************************************************************************
!
!
!
!*****************************************************************************



	SUBROUTINE FOURIERTEC(coupe,nx,ny,nz,nzsoil,nt,x,y,zp,z,zpsoil,nb_fil,&
		       U_time,V_time,W_time,PT_time,P_time,TKE_time,POL_time,qv_time,&
			   curtim,Hcanopee,wstarm,thetastar,qvstar,polstar,Cpair,Lvapr,rho00,&
               rnflx_3d,shflx_3d,latflx_3d,co2flx_3d,Tsc,tsoil,qsoil)


! PURPOSE :

! Ecriture au format tecplot des resultats temporels dans le fichier:

! FOURTECnnnnnn.plt pour la dynamique (3D) au temps nnnnnn

      USE I_TECIO
      USE tecio_m999        ! NaN/Inf -> -999 dans les .plt binaires

      IMPLICIT none


	  INTEGER nx,ny,nz,nzsoil,nt,nb_fil,coupe

	  REAL curtim,Hcanopee,Cpair,Lvapr,rho00

      REAL x(nx),y(ny),z(nz),zp(nx,ny,nz),zpsoil(nx,ny,nzsoil),wstarm(nb_fil),thetastar(nb_fil),qvstar(nb_fil),polstar(nb_fil),&


      U_time( nx, ny, nz, nb_fil),&		! Instantaneous u-velocity (m/s)

      V_time( nx, ny, nz, nb_fil),&		! Instantaneous v-velocity (m/s)

      W_time( nx, ny, nz, nb_fil),&		! Instantaneous w-velocity (m/s)

      PT_time( nx, ny, nz, nb_fil),&		! Instantaneous potential temperature (K)

      P_time( nx, ny, nz, nb_fil),&		! Instantaneous pressure (Pa)

      TKE_time( nx, ny, nz, nb_fil),&		! Instantaneous TKE

      POL_time( nx, ny, nz, nb_fil),&		! Instantaneous TKE

      qv_time( nx, ny, nz, nb_fil),&

      rnflx_3d( nx, ny, nz, nb_fil),shflx_3d( nx, ny, nz, nb_fil),latflx_3d( nx, ny, nz, nb_fil),co2flx_3d( nx, ny, nz, nb_fil),Tsc( nx, ny, nz, nb_fil),&
      tsoil( nx, ny, nzsoil, nb_fil),qsoil( nx, ny, nzsoil, nb_fil)


	REAL, ALLOCATABLE ::	xscal(:),&

                yscal(:),&

     						zpscal(:,:,:)


      INTEGER i,j,k,t,ldyn,ldyn2,istat

      CHARACTER ficdyn*6, tecout*17,tecout2*20

      CHARACTER *6 timsnd	! string contain time in second format.

	  CHARACTER *4 typ

      PARAMETER (ficdyn='FOURMO' )

      PARAMETER (ldyn=16,ldyn2=19)
      
      REAL umean,vmean,wmean,ptmean,qvmean,polmean,rnmean,hsensmean,lemean,co2mean,tsmean,tsoilmean,qsoilmean
      REAL uwmean,wptmean,wqvmean,wpolmean,rnmean2,hsensmean2,lemean2,co2mean2,tsmean2,uwmean2,wptmean2,wqvmean2,wpolmean2

!-----------------------------------------------------------------------
!
!  TECPLOT
!
!-----------------------------------------------------------------------
      INTEGER*4   Debug,III,NPts,NElm,DIsDouble,VIsDouble,ShareConnectivity
      INTEGER*4   IMax,JMax,KMax   
      CHARACTER*1 NULCHAR
      INTEGER*4   Zero
      POINTER     (NullPtr,Null)
      INTEGER*4   Null(*)
      INTEGER*4   StrandID,ParentZn
      INTEGER*4   SharingZone(3)
      REAL*8      SolTime
      INTEGER*4,allocatable,dimension(:,:) :: NM  
      CHARACTER*80 title_zone,zone_nb,filename
      INTEGER ii,jj,kk
      
      real, allocatable,dimension(:,:)::temm1,temm2,temm3,temm4,temm5,temm6,temm7,temm8

      integer, allocatable,dimension(:)::k_coupe,k_coupe2,k_coupe3
      
      integer :: istatus

! SUBROUTINE CALLED:


      EXTERNAL avgx

      EXTERNAL avgy

      EXTERNAL avgz


!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!                                                 -- fouriertec.1
!
!--------------------------------------- Beginning of executable code...
!
!
!-----------------------------------------------------------------------
!
!                                                 -- fouriertec.2
!
!--------------------------------- Get a name for the tecplot data file.


	ALLOCATE ( xscal(nx))

	ALLOCATE ( yscal(ny))

	ALLOCATE ( zpscal( nx,ny,nz))


!-----------------------------------------------------------------------
!
!                                                 -- fouriertec.4
!
!------------------------------------------- Write out the restart data:
	DO i=1,nx-1

      xscal(i)=(x(i)+x(i+1))*0.5

	ENDDO

	DO j=1,ny-1

	   yscal(j)=(y(j)+y(j+1))*0.5

	ENDDO

	CALL avgz (zp,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,zpscal)

    
!--------------------------------------------------

      WRITE ( UNIT = timsnd, FMT = '(i6.6)') Nint( curtim)
      
      print *,'dans Fourier'

  IF (coupe.eq.-1) THEN

      WRITE ( UNIT = tecout, FMT = '(a,a)') ficdyn // timsnd, '.plt'


      OPEN ( 12, FILE = tecout( 1 : ldyn),&

          FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)


      IF ( istat .NE. 0 ) THEN


        WRITE ( UNIT = 6, FMT = '(/a,i2,/a/)')&

             ' Error occured when opening tecplot output file '&

             // tecout( 1 : ldyn) // '  Program stopped in FOURIETEC.'

   	   READ(*,*)

        STOP


      END IF


      WRITE ( UNIT = 6,&

      FMT = &

      '('' Dumping out tecplot file at time '',F8.2, ''(s) in file '','&

      // 'A,'' using fortran channel no '', I2)')&

      curtim, tecout( 1 : 17)
  

	WRITE (12,*)'TITLE = "',tecout( 1 : ldyn),'"'


	WRITE (12,'(a)')'VARIABLES="X","Y","Z","U_time",&
	     "V_time","W_time" , "POL", "pt_time" , "qv_time"'

    DO t=1,nb_fil


    WRITE (12,*)'ZONE T="CHAMPS", I=', nx-1, 'J=', ny-1, 'K=', nz-2

	  do k=2,nz-1
	  do j=1,ny-1
	  do i=1,nx-1

         write(12,*) xscal(i),yscal(j),&
		     zpscal(i,j,k),&
		     U_time(i,j,k,t),V_time(i,j,k,t),&
			 W_time(i,j,k,t),POL_time(i,j,k,t),PT_time(i,j,k,t),qv_time(i,j,k,t)

	  enddo
	  enddo
	  enddo

	ENDDO

!	V_total = SQRT(U_time*U_time+V_time*V_time)

!	do j=1,ny-1
!    write(80,803) V_total(1:nx-1,j,4,1) 
!    write(80,803) V_total(1:nx-1,j,7,1) 
!    write(80,803) V_total(1:nx-1,j,9,1) 
!    write(80,803) V_total(1:nx-1,j,11,1) 
!    write(80,803) V_total(1:nx-1,j,16,1) 
!    write(80,803) V_total(1:nx-1,j,21,1) 
!    write(82,803) w_time(1:nx-1,j,4,1) 
!    write(82,803) w_time(1:nx-1,j,7,1) 
!    write(82,803) w_time(1:nx-1,j,9,1) 
!    write(82,803) w_time(1:nx-1,j,11,1) 
!    write(82,803) w_time(1:nx-1,j,16,1) 
!    write(82,803) w_time(1:nx-1,j,21,1) 
!	enddo
!803     format(99(1X,F6.3))

      CLOSE(12)

  ELSEIF (coupe.eq.1) THEN
      
      allocate (temm1(nx,ny),stat=istatus)
      allocate (temm2(nx,ny),stat=istatus)
      allocate (temm3(nx,ny),stat=istatus)
      allocate (temm4(nx,ny),stat=istatus)
      allocate (temm5(nx,ny),stat=istatus)
      allocate (temm6(nx,ny),stat=istatus)
      allocate (temm7(nx,ny),stat=istatus)
      allocate (temm8(nx,ny),stat=istatus)

      temm1=0.
      temm2=0.
      temm3=0.
      temm4=0.
      temm5=0.
      temm6=0.
      temm7=0.
      temm8=0.
      
      Debug=0
      
      filename = ficdyn // timsnd // '_xy.plt'//NULCHAR

      I = TECINI112('Champs2D'//NULCHAR, &
                    'x/h y/h u/wstarm v/wstarm w/wstarm t qv co2'//NULCHAR, &
                    filename, &
                    '.'//NULCHAR, &
                     0, &
                     Debug, &
                     VIsDouble)
!  
!  Make sure writing to file #1.
!  
      III = 1
      I = TECFIL112(III)
!  
!  Write the zone header information for the finite-element zone.
!  
      KMax      = 1
      SolTime   = 0.
      StrandID  = 0
      ParentZn = 0
      ShareConnectivity = 0
      
      allocate(k_coupe(5))
      k_coupe(1)=5
      k_coupe(2)=12
      k_coupe(3)=32
      k_coupe(4)=45
      k_coupe(5)=56
      
    DO kk=1,5

      write(zone_nb,'(I3)')int(zpscal(5,5,k_coupe(kk)))
      title_zone = 'Zone '//trim(zone_nb)
      
      I = TECZNE112(trim(title_zone)//NULCHAR, &
                    0, &  ! FEORDERED
                    nx-1, & !
                    ny-1, & !
                    KMax, &
                    0, &
                    0, &
                    0, &
                    SolTime, &
                    StrandID, &
                    ParentZn, &
                    1, &
                    0, &
                    0, &
                    0, &
                    0, &
                    0, &
                    Null, &
                    Null, &
                    Null, &
                    ShareConnectivity)
      
      t=1
      
      ptmean=SUM(PT_time(1:nx-1,1:ny-1,k_coupe(kk),t))/((nx-1)*(ny-1))
      qvmean=SUM(qv_time(1:nx-1,1:ny-1,k_coupe(kk),t))/((nx-1)*(ny-1))
      polmean=SUM(pol_time(1:nx-1,1:ny-1,k_coupe(kk),t))/((nx-1)*(ny-1))
      
      do ii=1,nx-1
      do jj=1,ny-1
         temm1(ii,jj)=xscal(ii)/Hcanopee
         temm2(ii,jj)=yscal(jj)/Hcanopee
         !temm3(ii,jj)=U_time(ii,jj,k_coupe(kk),t)
         temm3(ii,jj)=U_time(ii,jj,k_coupe(kk),t)/wstarm(t)
         !temm4(ii,jj)=V_time(ii,jj,k_coupe(kk),t)
         temm4(ii,jj)=V_time(ii,jj,k_coupe(kk),t)/wstarm(t)
         !temm5(ii,jj)=W_time(ii,jj,k_coupe(kk),t)
         temm5(ii,jj)=W_time(ii,jj,k_coupe(kk),t)/wstarm(t)
         !temm6(ii,jj)=PT_time(ii,jj,k_coupe(kk),t)-ptmean
         !temm7(ii,jj)=qv_time(ii,jj,k_coupe(kk),t)-qvmean
         !temm8(ii,jj)=pol_time(ii,jj,k_coupe(kk),t)-polmean
         temm6(ii,jj)=(PT_time(ii,jj,k_coupe(kk),t)-ptmean)/abs(thetastar(t))
         temm7(ii,jj)=(qv_time(ii,jj,k_coupe(kk),t)-qvmean)/abs(qvstar(t))
         temm8(ii,jj)=(pol_time(ii,jj,k_coupe(kk),t)-polmean)/abs(polstar(t))
      enddo
      enddo

      III       = (nx-1)*(ny-1)
      DIsDouble = 0

      I    = TECDAT_M999(III,temm1(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm2(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm3(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm4(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm5(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm6(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm7(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm8(1:nx-1,1:ny-1),DIsDouble)

    enddo

      I = TECEND112() 
      
      
      
      !flux file

      temm1=0.
      temm2=0.
      temm3=0.
      temm4=0.
      temm5=0.
      temm6=0.
      temm7=0.
      temm8=0.
      
      filename = ficdyn // timsnd // '_flux_xy.plt'//NULCHAR

      I = TECINI112('Champs2D'//NULCHAR, &
                    'x/h y/h uw wt wq wc'//NULCHAR, &
                    filename, &
                    '.'//NULCHAR, &
                     0, &
                     Debug, &
                     VIsDouble)
!  
!  Make sure writing to file #1.
!  
      III = 1
      I = TECFIL112(III)
!  
!  Write the zone header information for the finite-element zone.
!  
      KMax      = 1
      SolTime   = 0.
      StrandID  = 0
      ParentZn = 0
      ShareConnectivity = 0
      
    DO kk=1,5

      write(zone_nb,'(I3)')int(zpscal(5,5,k_coupe(kk)))
      title_zone = 'Zone '//trim(zone_nb)
      
      I = TECZNE112(trim(title_zone)//NULCHAR, &
                    0, &  ! FEORDERED
                    nx-1, & !
                    ny-1, & !
                    KMax, &
                    0, &
                    0, &
                    0, &
                    SolTime, &
                    StrandID, &
                    ParentZn, &
                    1, &
                    0, &
                    0, &
                    0, &
                    0, &
                    0, &
                    Null, &
                    Null, &
                    Null, &
                    ShareConnectivity)
      
      t=1
      
      umean=SUM(U_time(1:nx-1,1:ny-1,k_coupe(kk),t))/((nx-1)*(ny-1))
      wmean=SUM(W_time(1:nx-1,1:ny-1,k_coupe(kk),t))/((nx-1)*(ny-1))
      ptmean=SUM(PT_time(1:nx-1,1:ny-1,k_coupe(kk),t))/((nx-1)*(ny-1))
      qvmean=SUM(qv_time(1:nx-1,1:ny-1,k_coupe(kk),t))/((nx-1)*(ny-1))
      polmean=SUM(pol_time(1:nx-1,1:ny-1,k_coupe(kk),t))/((nx-1)*(ny-1))

      uwmean=SUM((W_time(1:nx-1,1:ny-1,k_coupe(kk),t)-wmean)*(U_time(1:nx-1,1:ny-1,k_coupe(kk),t)-umean))/((nx-1)*(ny-1))
      wptmean=SUM((PT_time(1:nx-1,1:ny-1,k_coupe(kk),t)-ptmean)*(W_time(1:nx-1,1:ny-1,k_coupe(kk),t)-wmean))/((nx-1)*(ny-1))
      wqvmean=SUM((qv_time(1:nx-1,1:ny-1,k_coupe(kk),t)-qvmean)*(W_time(1:nx-1,1:ny-1,k_coupe(kk),t)-wmean))/((nx-1)*(ny-1))
      wpolmean=SUM((pol_time(1:nx-1,1:ny-1,k_coupe(kk),t)-polmean)*(W_time(1:nx-1,1:ny-1,k_coupe(kk),t)-wmean))/((nx-1)*(ny-1))

      uwmean2=SQRT(SUM(((W_time(1:nx-1,1:ny-1,k_coupe(kk),t)-wmean)*(U_time(1:nx-1,1:ny-1,k_coupe(kk),t)-umean)-uwmean)**2))/((nx-1)*(ny-1))
      wptmean2=SQRT(SUM(((PT_time(1:nx-1,1:ny-1,k_coupe(kk),t)-ptmean)*(W_time(1:nx-1,1:ny-1,k_coupe(kk),t)-wmean)-wptmean)**2))/((nx-1)*(ny-1))
      wqvmean2=SQRT(SUM(((qv_time(1:nx-1,1:ny-1,k_coupe(kk),t)-qvmean)*(W_time(1:nx-1,1:ny-1,k_coupe(kk),t)-wmean)-wqvmean)**2))/((nx-1)*(ny-1))
      wpolmean2=SQRT(SUM(((pol_time(1:nx-1,1:ny-1,k_coupe(kk),t)-polmean)*(W_time(1:nx-1,1:ny-1,k_coupe(kk),t)-wmean)-wpolmean)**2))/((nx-1)*(ny-1))

      do ii=1,nx-1
      do jj=1,ny-1
         temm1(ii,jj)=xscal(ii)/Hcanopee
         temm2(ii,jj)=yscal(jj)/Hcanopee
         !temm3(ii,jj)=((U_time(ii,jj,k_coupe(kk),t)-umean)*(W_time(ii,jj,k_coupe(kk),t)-wmean)-uwmean)/uwmean2
         !temm4(ii,jj)=((W_time(ii,jj,k_coupe(kk),t)-wmean)*(PT_time(ii,jj,k_coupe(kk),t)-ptmean)-wptmean)/wptmean2
         !temm5(ii,jj)=((W_time(ii,jj,k_coupe(kk),t)-wmean)*(qv_time(ii,jj,k_coupe(kk),t)-qvmean)-wqvmean)/wqvmean2
         !temm6(ii,jj)=((W_time(ii,jj,k_coupe(kk),t)-wmean)*(pol_time(ii,jj,k_coupe(kk),t)-polmean)-wpolmean)/wpolmean2
         temm3(ii,jj)=((U_time(ii,jj,k_coupe(kk),t)-umean)*(W_time(ii,jj,k_coupe(kk),t)-wmean))/wstarm(t)**2
         temm4(ii,jj)=((W_time(ii,jj,k_coupe(kk),t)-wmean)*(PT_time(ii,jj,k_coupe(kk),t)-ptmean))/abs(wstarm(t)*thetastar(t))
         temm5(ii,jj)=((W_time(ii,jj,k_coupe(kk),t)-wmean)*(qv_time(ii,jj,k_coupe(kk),t)-qvmean))/abs(wstarm(t)*qvstar(t))
         temm6(ii,jj)=((W_time(ii,jj,k_coupe(kk),t)-wmean)*(pol_time(ii,jj,k_coupe(kk),t)-polmean))/abs(wstarm(t)*polstar(t))
      enddo
      enddo

      III       = (nx-1)*(ny-1)
      DIsDouble = 0

      I    = TECDAT_M999(III,temm1(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm2(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm3(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm4(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm5(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm6(1:nx-1,1:ny-1),DIsDouble)

    enddo

      I = TECEND112() 
      
      
      ! canopy source

      temm1=0.
      temm2=0.
      temm3=0.
      temm4=0.
      temm5=0.
      temm6=0.
      temm7=0.
      temm8=0.
      
      filename = ficdyn // timsnd // '_source_xy.plt'//NULCHAR

      I = TECINI112('Champs2D'//NULCHAR, &
                    'x/h y/h rn hsens le co2 Tsc'//NULCHAR, &
                    filename, &
                    '.'//NULCHAR, &
                     0, &
                     Debug, &
                     VIsDouble)
!  
!  Make sure writing to file #1.
!  
      III = 1
      I = TECFIL112(III)
!  
!  Write the zone header information for the finite-element zone.
!  
      KMax      = 1
      SolTime   = 0.
      StrandID  = 0
      ParentZn = 0
      ShareConnectivity = 0

      allocate(k_coupe2(3))
      k_coupe2(1)=1
      k_coupe2(2)=7
      k_coupe2(3)=9

    DO kk=1,3

      write(zone_nb,'(I3)')int(zpscal(5,5,k_coupe2(kk)))
      title_zone = 'Zone '//trim(zone_nb)
      
      I = TECZNE112(trim(title_zone)//NULCHAR, &
                    0, &  ! FEORDERED
                    nx-1, & !
                    ny-1, & !
                    KMax, &
                    0, &
                    0, &
                    0, &
                    SolTime, &
                    StrandID, &
                    ParentZn, &
                    1, &
                    0, &
                    0, &
                    0, &
                    0, &
                    0, &
                    Null, &
                    Null, &
                    Null, &
                    ShareConnectivity)
      
      t=1
      
      rnmean=SUM(rnflx_3d(1:nx-1,1:ny-1,k_coupe2(kk),t))/((nx-1)*(ny-1))
      hsensmean=SUM(shflx_3d(1:nx-1,1:ny-1,k_coupe2(kk),t))/((nx-1)*(ny-1))
      lemean=SUM(latflx_3d(1:nx-1,1:ny-1,k_coupe2(kk),t))/((nx-1)*(ny-1))
      co2mean=SUM(co2flx_3d(1:nx-1,1:ny-1,k_coupe2(kk),t))/((nx-1)*(ny-1))
      tsmean=SUM(Tsc(1:nx-1,1:ny-1,k_coupe2(kk),t))/((nx-1)*(ny-1))
      
      rnmean2=SQRT(SUM((rnflx_3d(1:nx-1,1:ny-1,k_coupe2(kk),t)-rnmean)**2)/((nx-1)*(ny-1)))
      hsensmean2=SQRT(SUM((shflx_3d(1:nx-1,1:ny-1,k_coupe2(kk),t)-hsensmean)**2)/((nx-1)*(ny-1)))
      lemean2=SQRT(SUM((latflx_3d(1:nx-1,1:ny-1,k_coupe2(kk),t)-lemean)**2)/((nx-1)*(ny-1)))
      co2mean2=SQRT(SUM((co2flx_3d(1:nx-1,1:ny-1,k_coupe2(kk),t)-co2mean)**2)/((nx-1)*(ny-1)))
      tsmean2=SQRT(SUM((Tsc(1:nx-1,1:ny-1,k_coupe2(kk),t)-tsmean)**2)/((nx-1)*(ny-1)))
      
      do ii=1,nx-1
      do jj=1,ny-1
         temm1(ii,jj)=xscal(ii)/Hcanopee
         temm2(ii,jj)=yscal(jj)/Hcanopee
         temm3(ii,jj)=(rnflx_3d(ii,jj,k_coupe2(kk),t)-rnmean)/rnmean2
         !temm4(ii,jj)=(shflx_3d(ii,jj,k_coupe2(kk),t)-hsensmean)/hsensmean2
         !temm5(ii,jj)=(latflx_3d(ii,jj,k_coupe2(kk),t)-lemean)/lemean2
         !temm6(ii,jj)=(co2flx_3d(ii,jj,k_coupe2(kk),t)-co2mean)/co2mean2
         temm4(ii,jj)=(shflx_3d(ii,jj,k_coupe2(kk),t)-hsensmean)/abs(Cpair*rho00*wstarm(t)*thetastar(t))
         temm5(ii,jj)=(latflx_3d(ii,jj,k_coupe2(kk),t)-lemean)/abs(rho00*wstarm(t)*Lvapr*qvstar(t))
         temm6(ii,jj)=(co2flx_3d(ii,jj,k_coupe2(kk),t)-co2mean)/abs(rho00*wstarm(t)*polstar(t))
         temm7(ii,jj)=(Tsc(ii,jj,k_coupe2(kk),t)-tsmean)/tsmean2
      enddo
      enddo

      III       = (nx-1)*(ny-1)
      DIsDouble = 0

      I    = TECDAT_M999(III,temm1(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm2(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm3(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm4(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm5(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm6(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm7(1:nx-1,1:ny-1),DIsDouble)

    enddo

      I = TECEND112() 
      
      
      ! soil

      temm1=0.
      temm2=0.
      temm3=0.
      temm4=0.
      temm5=0.
      temm6=0.
      temm7=0.
      temm8=0.
      
      filename = ficdyn // timsnd // '_soil_xy.plt'//NULCHAR

      I = TECINI112('Champs2D'//NULCHAR, &
                    'x/h y/h tsoil qsoil'//NULCHAR, &
                    filename, &
                    '.'//NULCHAR, &
                     0, &
                     Debug, &
                     VIsDouble)
!  
!  Make sure writing to file #1.
!  
      III = 1
      I = TECFIL112(III)
!  
!  Write the zone header information for the finite-element zone.
!  
      KMax      = 1
      SolTime   = 0.
      StrandID  = 0
      ParentZn = 0
      ShareConnectivity = 0

      allocate(k_coupe3(2))
      k_coupe3(1)=1
      k_coupe3(2)=5
      
    DO kk=1,2

      write(zone_nb,'(I3)')int(zpsoil(5,5,k_coupe3(kk)))
      title_zone = 'Zone '//trim(zone_nb)
      
      I = TECZNE112(trim(title_zone)//NULCHAR, &
                    0, &  ! FEORDERED
                    nx-1, & !
                    ny-1, & !
                    KMax, &
                    0, &
                    0, &
                    0, &
                    SolTime, &
                    StrandID, &
                    ParentZn, &
                    1, &
                    0, &
                    0, &
                    0, &
                    0, &
                    0, &
                    Null, &
                    Null, &
                    Null, &
                    ShareConnectivity)
      
      t=1
      
      tsoilmean=SUM(tsoil(1:nx-1,1:ny-1,k_coupe3(kk),t))/((nx-1)*(ny-1))
      qsoilmean=SUM(qsoil(1:nx-1,1:ny-1,k_coupe3(kk),t))/((nx-1)*(ny-1))
      
      do ii=1,nx-1
      do jj=1,ny-1
         temm1(ii,jj)=xscal(ii)/Hcanopee
         temm2(ii,jj)=yscal(jj)/Hcanopee
         temm3(ii,jj)=(tsoil(ii,jj,k_coupe3(kk),t)-tsoilmean)
         temm4(ii,jj)=(qsoil(ii,jj,k_coupe3(kk),t)-qsoilmean)
      enddo
      enddo

      III       = (nx-1)*(ny-1)
      DIsDouble = 0

      I    = TECDAT_M999(III,temm1(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm2(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm3(1:nx-1,1:ny-1),DIsDouble)
      I    = TECDAT_M999(III,temm4(1:nx-1,1:ny-1),DIsDouble)

    enddo

      I = TECEND112() 
      
      
      
      DEALLOCATE (temm1)
      DEALLOCATE (temm2)
      DEALLOCATE (temm3)
      DEALLOCATE (temm4)
      DEALLOCATE (temm5)
      DEALLOCATE (temm6)
      DEALLOCATE (temm7)
      DEALLOCATE (temm8)
      
      deallocate(k_coupe,k_coupe2,k_coupe3)



        WRITE ( UNIT = tecout2, FMT = '(a,a)') ficdyn // timsnd, '_xz.plt'


        OPEN ( 12, FILE = tecout2( 1 : ldyn2), FORM = 'formatted')

	    WRITE (12,*)'TITLE = "',tecout2( 1 : ldyn2),'"'


	    WRITE (12,'(a)')'VARIABLES="X","Z","U_time",&
	     "V_time","W_time" , "pt_time" , "qv_time", "POL"&
        "uw","wt","wq","wc"'

	    !j=50
        
		WRITE (12,*)'ZONE T="CHAMPS y=',yscal(j),'", I=', nx-1, 'J=', nz-2

	    do k=2,nz-1
            
      umean=SUM(U_time(1:nx-1,1:ny-1,k,t))/((nx-1)*(ny-1))
      vmean=SUM(V_time(1:nx-1,1:ny-1,k,t))/((nx-1)*(ny-1))
      wmean=SUM(W_time(1:nx-1,1:ny-1,k,t))/((nx-1)*(ny-1))
      ptmean=SUM(PT_time(1:nx-1,1:ny-1,k,t))/((nx-1)*(ny-1))
      qvmean=SUM(qv_time(1:nx-1,1:ny-1,k,t))/((nx-1)*(ny-1))
      polmean=SUM(pol_time(1:nx-1,1:ny-1,k,t))/((nx-1)*(ny-1))

	    do i=1,nx-1
          j=i;
         write(12,*) xscal(i)*sqrt(2.),&
		     zpscal(i,j,k),&
		     (U_time(i,j,k,t)-umean)/wstarm(t),&
             (V_time(i,j,k,t)-vmean)/wstarm(t),&
			       (W_time(i,j,k,t)-wmean)/wstarm(t),&
             (PT_time(i,j,k,t)-ptmean)/abs(thetastar(t)),&
             (qv_time(i,j,k,t)-qvmean)/abs(qvstar(t)),&
             (pol_time(i,j,k,t)-polmean)/abs(polstar(t)),&
             (U_time(i,j,k,t)-umean)*(W_time(i,j,k,t)-wmean),&
             (W_time(i,j,k,t)-wmean)*(PT_time(i,j,k,t)-ptmean),&
             (W_time(i,j,k,t)-wmean)*(qv_time(i,j,k,t)-qvmean),&
             (W_time(i,j,k,t)-wmean)*(pol_time(i,j,k,t)-polmean)


	    enddo
	    enddo

        CLOSE(12)

	  ENDIF
!-------------------------------------------------------------------------------




	DEALLOCATE ( xscal)

	DEALLOCATE ( yscal)

	DEALLOCATE ( zpscal)


      RETURN

      END



!*****************************************************************************
!
!
!
!*****************************************************************************



	SUBROUTINE SORTIDYNTEC(nb_fil,nx,ny,nz,rotation,curtim,x,y,z,zp,time_arps,time_arps2,&
		
		    ubar,vbar,rhobar,pbar,ptbar,qvbar,polbar,&

     		umoytp,vmoytp,wmoytp,pmoytp,ptmoytp,qvmoytp,polmoytp,&

     		u2moytp,v2moytp,w2moytp,p2moytp,pt2moytp,qv2moytp,pol2moytp,&
			
			uwmoytp,vwmoytp,uvmoytp,wpmoytp,wptmoytp,wqvmoytp,wpolmoytp,&

     		tkemoytp,&

			u3moytp,v3moytp,w3moytp,pt3moytp,qv3moytp,pol3moytp,&

			u4moytp,v4moytp,w4moytp,pt4moytp,qv4moytp,pol4moytp,&
			
			Hcanopee,pbldpth_moytp,shflx_totmoytp,latflx_totmoytp,co2flx_totmoytp,&
			
			uwsousmoytp,vwsousmoytp,wptsousmoytp,wqvsousmoytp,wpolsousmoytp,&
			
			kref,zLobuk,wstar,wstarm,ustar,thetastar,thetavstar,qvstar,polstar,thetamoycts,ptgrad,&

                 shflxmoytp,latflxmoytp,co2flxmoytp,rho00,&
        
                       uwI,uwII,uwIII,uwIV,uwInb,uwIInb,uwIIInb,uwIVnb,&
               uwIm,uwIIm,uwIIIm,uwIVm,uwInbm,uwIInbm,uwIIInbm,uwIVnbm,&
               wtI,wtII,wtIII,wtIV,wtInb,wtIInb,wtIIInb,wtIVnb,&
               wtIm,wtIIm,wtIIIm,wtIVm,wtInbm,wtIInbm,wtIIInbm,wtIVnbm,&
               wqI,wqII,wqIII,wqIV,wqInb,wqIInb,wqIIInb,wqIVnb,&
               wqIm,wqIIm,wqIIIm,wqIVm,wqInbm,wqIInbm,wqIIInbm,wqIVnbm,&
               wcI,wcII,wcIII,wcIV,wcInb,wcIInb,wcIIInb,wcIVnb,&
               wcIm,wcIIm,wcIIIm,wcIVm,wcInbm,wcIInbm,wcIIInbm,wcIVnbm, &
                TsCmoytp,TsCsunmoytp,TsCshademoytp&
             )

! PURPOSE :

! Ecriture au format tecplot des resultats dans le fichier:

! DYNTECnnnnnn.plt pour la dynamique (3D) au temps nnnnnn

      use ieee_arithmetic
      
      IMPLICIT none


      REAL Cpair,Lvapr,Md,rho00

	  PARAMETER(Cpair=1010., Lvapr=2.50078E6, Md=0.028966)

	  INTEGER nb_fil,nx,ny,nz,rotation

	  REAL curtim,time_arps(nb_fil),time_arps2(nb_fil)

      REAL x(nx),y(ny),zp(nx,ny,nz),&

      dz,&

      ubar( nx, ny, nz),vbar( nx, ny, nz),ptbar( nx, ny, nz),&
      
      qvbar( nx, ny, nz),polbar( nx, ny, nz),pbar( nx, ny, nz),rhobar(nx,ny,nz),&

      umoytp(nz,nb_fil),vmoytp(nz,nb_fil),wmoytp(nz,nb_fil),qvmoytp(nz,nb_fil),polmoytp(nz,nb_fil),ptmoytp(nz,nb_fil),pmoytp(nz,nb_fil),&

      u2moytp(nz,nb_fil),v2moytp(nz,nb_fil),w2moytp(nz,nb_fil),p2moytp(nz,nb_fil),pt2moytp(nz,nb_fil),qv2moytp(nz,nb_fil),pol2moytp(nz,nb_fil),&

      u3moytp(nz,nb_fil),v3moytp(nz,nb_fil),w3moytp(nz,nb_fil),pt3moytp(nz,nb_fil),qv3moytp(nz,nb_fil),pol3moytp(nz,nb_fil),&

      u4moytp(nz,nb_fil),v4moytp(nz,nb_fil),w4moytp(nz,nb_fil),pt4moytp(nz,nb_fil),qv4moytp(nz,nb_fil),pol4moytp(nz,nb_fil),&

      uwmoytp(nz,nb_fil),vwmoytp(nz,nb_fil),uvmoytp(nz,nb_fil),wpmoytp(nz,nb_fil),wptmoytp(nz,nb_fil),wqvmoytp(nz,nb_fil),wpolmoytp(nz,nb_fil),&

	  uwsousmoytp(nz,nb_fil),vwsousmoytp(nz,nb_fil),wptsousmoytp(nz,nb_fil),wqvsousmoytp(nz,nb_fil),wpolsousmoytp(nz,nb_fil),&

      tkemoytp(nz,nb_fil),thetamoycts(nz,nb_fil),ptgrad(nz,nb_fil),&	! <w'pt'> (m**2/s**2)

      z(nz),shflxmoytp(nz,nb_fil),latflxmoytp(nz,nb_fil),co2flxmoytp(nz,nb_fil),TsCmoytp(nz,nb_fil),TsCsunmoytp(nz,nb_fil),TsCshademoytp(nz,nb_fil)

      
      REAL     uwI(nx,nz,nb_fil),uwII(nx,nz,nb_fil),uwIII(nx,nz,nb_fil),uwIV(nx,nz,nb_fil),uwInb(nx,nz,nb_fil),uwIInb(nx,nz,nb_fil),uwIIInb(nx,nz,nb_fil),uwIVnb(nx,nz,nb_fil),&
               uwIm(nx,nz,nb_fil),uwIIm(nx,nz,nb_fil),uwIIIm(nx,nz,nb_fil),uwIVm(nx,nz,nb_fil),uwInbm(nx,nz,nb_fil),uwIInbm(nx,nz,nb_fil),uwIIInbm(nx,nz,nb_fil),uwIVnbm(nx,nz,nb_fil),&
               wtI(nx,nz,nb_fil),wtII(nx,nz,nb_fil),wtIII(nx,nz,nb_fil),wtIV(nx,nz,nb_fil),wtInb(nx,nz,nb_fil),wtIInb(nx,nz,nb_fil),wtIIInb(nx,nz,nb_fil),wtIVnb(nx,nz,nb_fil),&
               wtIm(nx,nz,nb_fil),wtIIm(nx,nz,nb_fil),wtIIIm(nx,nz,nb_fil),wtIVm(nx,nz,nb_fil),wtInbm(nx,nz,nb_fil),wtIInbm(nx,nz,nb_fil),wtIIInbm(nx,nz,nb_fil),wtIVnbm(nx,nz,nb_fil),&
               wqI(nx,nz,nb_fil),wqII(nx,nz,nb_fil),wqIII(nx,nz,nb_fil),wqIV(nx,nz,nb_fil),wqInb(nx,nz,nb_fil),wqIInb(nx,nz,nb_fil),wqIIInb(nx,nz,nb_fil),wqIVnb(nx,nz,nb_fil),&
               wqIm(nx,nz,nb_fil),wqIIm(nx,nz,nb_fil),wqIIIm(nx,nz,nb_fil),wqIVm(nx,nz,nb_fil),wqInbm(nx,nz,nb_fil),wqIInbm(nx,nz,nb_fil),wqIIInbm(nx,nz,nb_fil),wqIVnbm(nx,nz,nb_fil),&
               wcI(nx,nz,nb_fil),wcII(nx,nz,nb_fil),wcIII(nx,nz,nb_fil),wcIV(nx,nz,nb_fil),wcInb(nx,nz,nb_fil),wcIInb(nx,nz,nb_fil),wcIIInb(nx,nz,nb_fil),wcIVnb(nx,nz,nb_fil),&
               wcIm(nx,nz,nb_fil),wcIIm(nx,nz,nb_fil),wcIIIm(nx,nz,nb_fil),wcIVm(nx,nz,nb_fil),wcInbm(nx,nz,nb_fil),wcIInbm(nx,nz,nb_fil),wcIIInbm(nx,nz,nb_fil),wcIVnbm(nx,nz,nb_fil)


      REAL, ALLOCATABLE :: xscal(:),yscal(:),zpscal(:,:,:),zc(:),zm(:,:,:),umoy(:),ugradz(:)
      
      INTEGER, ALLOCATABLE :: correl_max(:)
	  	
      REAL Hcanopee
	  
      REAL pbldpth_moytp(nb_fil),shflx_totmoytp(nb_fil),latflx_totmoytp(nb_fil),co2flx_totmoytp(nb_fil),wstar(nb_fil),wstarm(nb_fil),ustar(nb_fil),thetastar(nb_fil),thetavstar(nb_fil),qvstar(nb_fil),polstar(nb_fil),zLobuk(nz,nb_fil)
	  
      REAL, ALLOCATABLE :: ustarcanopee(:), tkecanopee(:), ucanopee(:)
      
      INTEGER i,j,k,ldyn,lsoil,istat,nxny

      CHARACTER ficdyn*6,ficmail*6, tecout*17, tecout2*25

      CHARACTER *6 timsnd	! string contain time in second format.

      CHARACTER *4 typ

      PARAMETER (ficdyn='DYNMOY',ficmail='MAILTC' )

      PARAMETER (ldyn=16)


!_Sylvain

      REAL, ALLOCATABLE ::  upprime2(:)
      REAL moyenne,somme,Ls,max_uw,zmax_uw,deplacement
      
      INTEGER kref,kref2,l
	  
	  REAL pi	

	  REAL point_mesure
      REAL, ALLOCATABLE :: uref(:),ustarref(:),thetaref(:),thetastarref(:),qvref(:),qvstarref(:),polref(:),polstarref(:),Lobukref(:)

	  REAL norm_u,norm_uw,norm_theta,norm_wt,norm_qv,norm_wqv,norm_pol,norm_wpol
      
      REAL ruw,rwt,rwq,rwc

! SUBROUTINE CALLED:


      EXTERNAL avgx

      EXTERNAL avgy

      EXTERNAL avgz


!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!                                                 -- sortitec.1
!
!--------------------------------------- Beginning of executable code...
!
!
!-----------------------------------------------------------------------
!
!                                                 -- sortitec.2
!
!--------------------------------- Get a name for the tecplot data file.


      ALLOCATE(xscal(nx),yscal(ny),zpscal(nx,ny,nz),zc(nz),zm(nx,ny,nz),umoy(nz),ugradz(nz))
      ALLOCATE(correl_max(nx))
      ALLOCATE(upprime2(nx))
      ALLOCATE(ustarcanopee(nb_fil), tkecanopee(nb_fil), ucanopee(nb_fil), Lobukref(nb_fil))


      WRITE ( UNIT = timsnd, FMT = '(i6.6)') Nint( curtim)

      WRITE ( UNIT = tecout, FMT = '(a,a)') ficdyn // timsnd, '.plt'


      !OPEN ( 11, FILE = tecout( 1 : ldyn),&
      OPEN ( 11, FILE = 'Profile_time.plt',&

          FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)


      IF ( istat .NE. 0 ) THEN


        WRITE ( UNIT = 6, FMT = '(/a,i2,/a/)')&

             ' Error occured when opening tecplot output file '&

             // tecout( 1 : ldyn) // '  Program stopped in SORTITEC.'

   	   READ(*,*)

        STOP


      END IF
    

	CALL avgz (zp,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,zpscal)



	DO i=1,nx-1

	   xscal(i)=(x(i)+x(i+1))*0.5

	ENDDO

	DO j=1,ny-1

	   yscal(j)=(y(j)+y(j+1))*0.5

	ENDDO



!-----------------------------------------------------------------------
!
!                                                 -- sortitec.3
!
!------------------------------------------- Write out the restart data:

!   kref2 = 10 !couvert continu
   kref2 = 23 !couvert continu
!   kref2 = 18 !couvert continu

!-------------------------------------------------------------------------
! Calcul de ustar au-dessus de la canopee, moyenne de u'w' entre h et 2h
!-------------------------------------------------------------------------

DO l=1,nb_fil
       
       
    somme = 0.

	DO k=kref+1,kref+10

	 somme = somme + SQRT(ABS(uwmoytp(k,l)))

	ENDDO

	ustarcanopee(l) = ABS(somme) / 11

!-------------------------------------------------------------------------
! Calcul de TKE total au sommet du couvert
!-------------------------------------------------------------------------
    tkecanopee(l) = 0.5*(&
	             0.5*(ABS(u2moytp(kref,l))+ ABS(v2moytp(kref,l))+ ABS(w2moytp(kref,l)))+&
                 0.5*(ABS(u2moytp(kref+1,l))+ ABS(v2moytp(kref+1,l))+ ABS(w2moytp(kref+1,l)))&
				 )
!-------------------------------------------------------------------------
! Calcul de la vitesse U au sommet du couvert
!-------------------------------------------------------------------------
    ucanopee(l) = 0.5*(umoytp(kref,l)+umoytp(kref+1,l))
!-------------------------------------------------------------------------
! Calcul de la vitesse U sur la face sup�rieure
!-------------------------------------------------------------------------
   do k=2,nz-1
    umoy(k) = 0.5*(umoytp(k,l)+umoytp(k-1,l))
   enddo
   do k=2,nz-1
    ugradz(k) = (umoy(k+1)-umoy(k))/2.
   enddo
!-------------------------------------------------------------------------
! Calcul de la hauteur de d�placement
!-------------------------------------------------------------------------
   	zmax_uw = MAXLOC(-uwmoytp(2:50,l),1)+1
	!print *,'zmax de uw=',zmax_uw
	max_uw=-uwmoytp(zmax_uw,l)
	!print *,'max_uw=',max_uw

    deplacement=0.
	do k=2,zmax_uw
	  deplacement=deplacement+ (1./max_uw) * (max_uw + uwmoytp(k,l)) * (zp(2,2,k+1) - zp(2,2,k))
	enddo
    
	!print *,'hauteur de deplacement=',deplacement

!--------------------------------------------------
    
    Ls = ucanopee(l) / ( (umoytp(kref+1,l)-umoytp(kref,l))/(zp(1,1,kref+1)-zp(1,1,kref)) )
    
    !print *,'ucanopee=',ucanopee
    
    !print *,'Ls=',Ls
    
    !print *,'ustarcanopee=',ustarcanopee
    
ENDDO !l
!-------------------------------------------------------------------------------

    ALLOCATE (uref(nb_fil),ustarref(nb_fil),thetaref(nb_fil),thetastarref(nb_fil),qvref(nb_fil),qvstarref(nb_fil),polref(nb_fil),polstarref(nb_fil))
    
    point_mesure = Hcanopee

    zLobuk=0.

DO l=1,nb_fil
	DO k=2,nz-1
	   IF ((zpscal(1,1,k).ge.point_mesure).AND.(zpscal(1,1,k-1).lt.point_mesure)) THEN
	      uref(l) = ((zpscal(1,1,k)-point_mesure)*SQRT(umoytp(k-1,l)**2+vmoytp(k-1,l)**2) + (point_mesure-zpscal(1,1,k-1))*SQRT(umoytp(k,l)**2+vmoytp(k,l)**2))/(zpscal(1,1,k)-zpscal(1,1,k-1))
	      ustarref(l) = ((zpscal(1,1,k)-point_mesure)*SQRT((uwmoytp(k-1,l)+uwsousmoytp(k-1,l))**2+(vwmoytp(k-1,l)+vwsousmoytp(k-1,l))**2) + (point_mesure-zpscal(1,1,k-1))*SQRT((uwmoytp(k,l)+uwsousmoytp(k,l))**2+(vwmoytp(k,l)+vwsousmoytp(k,l))**2))/(zpscal(1,1,k)-zpscal(1,1,k-1))
	      thetaref(l) = ((zpscal(1,1,k)-point_mesure)*(ptbar(1,1,k-1)+ptmoytp(k-1,l)) + (point_mesure-zpscal(1,1,k-1))*(ptbar(1,1,k)+ptmoytp(k,l)))/(zpscal(1,1,k)-zpscal(1,1,k-1))
	      thetastarref(l) = ((zpscal(1,1,k)-point_mesure)*(wptmoytp(k-1,l)+wptsousmoytp(k-1,l)) + (point_mesure-zpscal(1,1,k-1))*(wptmoytp(k,l)+wptsousmoytp(k,l)))/(zpscal(1,1,k)-zpscal(1,1,k-1))
	      qvref(l) = ((zpscal(1,1,k)-point_mesure)*(qvbar(1,1,k-1)+qvmoytp(k-1,l)) + (point_mesure-zpscal(1,1,k-1))*(qvbar(1,1,k)+qvmoytp(k,l)))/(zpscal(1,1,k)-zpscal(1,1,k-1))
	      qvstarref(l) = ((zpscal(1,1,k)-point_mesure)*(wqvmoytp(k-1,l)+wqvsousmoytp(k-1,l)) + (point_mesure-zpscal(1,1,k-1))*(wqvmoytp(k,l)+wqvsousmoytp(k,l)))/(zpscal(1,1,k)-zpscal(1,1,k-1))
	      polref(l) = ((zpscal(1,1,k)-point_mesure)*(polbar(1,1,k-1)+polmoytp(k-1,l)) + (point_mesure-zpscal(1,1,k-1))*(polbar(1,1,k)+polmoytp(k,l)))/(zpscal(1,1,k)-zpscal(1,1,k-1))
	      polstarref(l) = ((zpscal(1,1,k)-point_mesure)*(wpolmoytp(k-1,l)+wpolsousmoytp(k-1,l)) + (point_mesure-zpscal(1,1,k-1))*(wpolmoytp(k,l)+wpolsousmoytp(k,l)))/(zpscal(1,1,k)-zpscal(1,1,k-1))
		  ustarref(l) = SQRT(ABS(ustarref(l)))
		  thetastarref(l) = SQRT(ABS(thetastarref(l)))
		  qvstarref(l) = SQRT(ABS(qvstarref(l)))
		  polstarref(l) = SQRT(ABS(polstarref(l)))

		  Lobukref(l) = -SQRT(SQRT(uwmoytp(k,l)**2+vwmoytp(k,l)**2))**3*(ptbar(1,1,k)+ptmoytp(k,l))*(1+0.608*qvmoytp(k,l))/(0.40*9.81*(wptmoytp(k,l)+wptsousmoytp(k,l)))
		  !print *,'h/Lobuk at 41.5 m = ',22./Lobuk

	   ENDIF
           !zLobuk(k,l) = -SQRT(SQRT(uwmoytp(k,l)**2+vwmoytp(k,l)**2))**3*(ptbar(1,1,k)+ptmoytp(k,l)) / (0.40*9.81*(wptmoytp(k,l)+wptsousmoytp(k,l)))
           zLobuk(k,l) = zpscal(1,1,k)/(-SQRT(SQRT(uwmoytp(k,l)**2+vwmoytp(k,l)**2))**3*(ptbar(1,1,k)+ptmoytp(k,l))*(1+0.608*qvmoytp(k,l))/(0.40*9.81*(wptmoytp(k,l)+wptsousmoytp(k,l)+0.608*wqvmoytp(k,l)+0.608*wqvsousmoytp(k,l))))

    ENDDO
ENDDO !l


!where (abs(zLobuk).gt.1e6) zLobuk=-9999999999.
where (abs(zLobuk)>HUGE(abs(zLobuk))) zLobuk=-9999999999. !if value is infinity
!-------------------------------------------------------------------------------
    
	pi = 3.14159265

	WRITE (11,*)'TITLE = "',tecout( 1 : ldyn),'"'


	WRITE (11,'(a)')'VARIABLES="z/h","time (h)","log10(z/h)","z/zi","z",&

       "Umoy","Vmoy","Wmoy","VENTmoy","PTmoy","PTvmoy","Pmoy","qv","pol",&

       "Ubar","Vbar","TPbar","QVBAR","polbar",&
	   
	   "U2/ustar2","V2/ustar2","W2/ustar2","u2","w2",&
           "tke/ustar2","U2tot/ustar2","V2tot/ustar2","W2tot/ustar2","tke_tot/ustar2",&
	   "pt2","qv2","pol2",&
	   "P2moy/ustar2","pt2/thetavstar","qv2/qvstar","pol2/polstar",&

	   "UV/wstar2","UW/wstar2","VW/wstar2","UWtot/wstar2","VWtot/wstar2",&
	   
	   "WPTmoy/hsens","WQVmoy/LE","WPOLmoy/Co2flx","WPTmoy/wptref","WQVmoy/wqvref","WPOLmoy/wpolref","TKEsous/TKEtot",&

	   "U3moy","V3moy","W3moy","pt3moy","qv3moy","pol3moy","TKEtot/TKEh","U4moy","V4moy","W4moy","pt4moy","qv4moy","pol4moy",&
	   
       "ruw" "rwt" "rwq" "rwc" "wp" "sigmapt/pt" "sigmaqv/qv" "sigmapol/pol" "zLobuk" "wind_dir1" "wind_dir2" "ptgrad"&

       "ustar_a/wm" "Hsens_cum" "LE_cum" "CO2flux_cum" "Hsens" "LE" "CO2flux"&
       "wpt" "wqv" "wpol"&
	"TsC" "TsC_sun" "TsC_shade" &
        "ustar" "wstar" "wstarm" "thetastar" "qvstar" "polstar" &
	   '


 ucanopee = 1. !ATTENTION #######################################
 ustarcanopee = 1. !ATTENTION #######################################
 tkecanopee = 1. !ATTENTION #######################################

        WRITE (11,*)'ZONE T="norm Dupont", I=', nz-3,'J=',nb_fil
      do l=1,nb_fil
           norm_u = uref(l)
 norm_theta = thetaref(l)
 norm_qv = qvref(l)
 norm_pol = polref(l)
 
 norm_uw = ustarref(l)
 norm_wt = thetastarref(l)
 norm_wqv = qvstarref(l)
 norm_wpol = polstarref(l)
 
	  do k=2,nz-2
          
          ruw=(uwmoytp(k,l)+uwsousmoytp(k,l))/(SQRT(ABS(u2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwt=(wptmoytp(k,l)+wptsousmoytp(k,l))/(SQRT(ABS(pt2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwq=(wqvmoytp(k,l)+wqvsousmoytp(k,l))/(SQRT(ABS(qv2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwc=(wpolmoytp(k,l)+wpolsousmoytp(k,l))/(SQRT(ABS(pol2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          if (abs(ruw)>HUGE(abs(ruw)).OR.ieee_is_nan(ruw)) ruw=-999.
          if (abs(rwt)>HUGE(abs(rwt)).OR.ieee_is_nan(rwt)) rwt=-999.
          if (abs(rwq)>HUGE(abs(rwq)).OR.ieee_is_nan(rwq)) rwq=-999.
          if (abs(rwc)>HUGE(abs(rwc)).OR.ieee_is_nan(rwc)) rwc=-999.

          write(11,*) zpscal(1,1,k)/Hcanopee,time_arps(l),log10(zpscal(1,1,k)/Hcanopee),zpscal(1,1,k)/pbldpth_moytp(l),zpscal(1,1,k),&

     	    umoytp(k,l)/norm_u, vmoytp(k,l)/norm_u, wmoytp(k,l)/norm_u,&

     		sqrt(umoytp(k,l)**2+vmoytp(k,l)**2)/norm_u,&

            (ptbar(1,1,k)+ptmoytp(k,l))/norm_theta,(ptbar(1,1,k)+ptmoytp(k,l))*(1.0E5/(pbar(1,1,k)+pmoytp(k,l)*rhobar(1,1,k)))**(-287./1004.)/norm_theta,&

     		pmoytp(k,l),qvmoytp(k,l)/norm_qv,polmoytp(k,l)/norm_pol,&

			ubar(1,1,k), vbar(1,1,k), ptbar(1,1,k),qvbar(1,1,k),polbar(1,1,k),&

     		SQRT(ABS(u2moytp(k,l)))/norm_uw,SQRT(ABS(v2moytp(k,l)))/norm_uw,SQRT(ABS(w2moytp(k,l)))/norm_uw,&
            u2moytp(k,l),w2moytp(k,l),&
            0.5*(u2moytp(k,l)+v2moytp(k,l)+w2moytp(k,l))/norm_uw**2,&

     		SQRT(ABS(u2moytp(k,l)+2./3.*tkemoytp(k,l)))/norm_uw,SQRT(ABS(v2moytp(k,l)+2./3.*tkemoytp(k,l)))/norm_uw,SQRT(ABS(w2moytp(k,l)+2./3.*tkemoytp(k,l)))/norm_uw,&
            0.5*(u2moytp(k,l)+v2moytp(k,l)+w2moytp(k,l)+tkemoytp(k,l))/norm_uw**2,&

                        pt2moytp(k,l),qv2moytp(k,l),pol2moytp(k,l),&
     	    SQRT(ABS(p2moytp(k,l)))/ustarcanopee(l)**2,&

			SQRT(ABS(pt2moytp(k,l)))/norm_theta,&

			SQRT(ABS(qv2moytp(k,l)))/norm_qv,SQRT(ABS(pol2moytp(k,l)))/norm_pol,&

			uvmoytp(k,l)/norm_uw**2,uwmoytp(k,l)/norm_uw**2,vwmoytp(k,l)/norm_uw**2,&

			(uwmoytp(k,l)+uwsousmoytp(k,l))/norm_uw**2,(vwmoytp(k,l)+vwsousmoytp(k,l))/norm_uw**2,&

			rhobar(5,5,K)*cpair*(wptmoytp(k,l)+wptsousmoytp(k,l))/ABS(shflx_totmoytp(l)),&

			rhobar(5,5,k)*Lvapr*(wqvmoytp(k,l)+wqvsousmoytp(k,l))/ABS(latflx_totmoytp(l)),&
			
			(rhobar(5,5,k)/Md)*(wpolmoytp(k,l)+wpolsousmoytp(k,l))/ABS(co2flx_totmoytp(l)),&

			(wptmoytp(k,l)+wptsousmoytp(k,l))/norm_wt**2,&

			(wqvmoytp(k,l)+wqvsousmoytp(k,l))/norm_wqv**2,&
			
			(wpolmoytp(k,l)+wpolsousmoytp(k,l))/norm_wpol**2,&

			tkemoytp(k,l)/(0.5*(ABS(u2moytp(k,l))+ABS(v2moytp(k,l))+ABS(w2moytp(k,l)))),&

     		u3moytp(k,l),v3moytp(k,l),w3moytp(k,l),pt3moytp(k,l),qv3moytp(k,l),pol3moytp(k,l),&

			0.5*(ABS(u2moytp(k,l))+ABS(v2moytp(k,l))+ABS(w2moytp(k,l)))/norm_u**2,&

     		u4moytp(k,l),v4moytp(k,l),w4moytp(k,l),pt4moytp(k,l),qv4moytp(k,l),pol4moytp(k,l),&
			
	        ruw,rwt,rwq,rwc,&

     	    wpmoytp(k,l)/ustarcanopee(l)**3,&

            SQRT(ABS(pt2moytp(k,l)))/(ptbar(1,1,k)+ptmoytp(k,l)),SQRT(ABS(qv2moytp(k,l)))/(qvbar(1,1,k)+qvmoytp(k,l)),&

			SQRT(ABS(pol2moytp(k,l)))/(polbar(1,1,k)+polmoytp(k,l)),zLobuk(k,l),&

             thetamoycts(k,l)*180/3.14,ATAN(vbar(1,1,k)/ubar(1,1,k))*180/3.14,ptgrad(k,l),&

             SQRT(SQRT((uwmoytp(k,l)+uwsousmoytp(k,l))**2+(vwmoytp(k,l)+vwsousmoytp(k,l))**2))/norm_uw,&

             SUM(shflxmoytp(1:k,l)),SUM(latflxmoytp(1:k,l)),SUM(co2flxmoytp(1:k,l)),&

             shflxmoytp(k,l),latflxmoytp(k,l),co2flxmoytp(k,l),&
             wptmoytp(k,l)+wptsousmoytp(k,l), wqvmoytp(k,l)+wqvsousmoytp(k,l), wpolmoytp(k,l)+wpolsousmoytp(k,l),&
              TsCmoytp(k,l),TsCsunmoytp(k,l),TsCshademoytp(k,l),&
              ustar(l),wstar(l),wstarm(l),thetastar(l),qvstar(l),polstar(l)

      enddo
      enddo
	   

        WRITE (11,*)'ZONE T="norm Patton", I=', nz-3,'J=',nb_fil

!print *,'theta',wstarm(1)*thetastar(1),(wptmoytp(kref,1)+wptsousmoytp(kref,1))

      do l=1,nb_fil
 norm_u = wstarm(l)
 norm_theta = abs(thetastar(l))
 norm_qv = abs(qvstar(l))
 norm_pol = abs(polstar(l))
 norm_uw = wstarm(l)**2
 norm_wt = wstarm(l)*abs(thetastar(l))
 norm_wqv = wstarm(l)*abs(qvstar(l))
 norm_wpol = wstarm(l)*abs(polstar(l))
	  do k=2,nz-2

          ruw=(uwmoytp(k,l)+uwsousmoytp(k,l))/(SQRT(ABS(u2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwt=(wptmoytp(k,l)+wptsousmoytp(k,l))/(SQRT(ABS(pt2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwq=(wqvmoytp(k,l)+wqvsousmoytp(k,l))/(SQRT(ABS(qv2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwc=(wpolmoytp(k,l)+wpolsousmoytp(k,l))/(SQRT(ABS(pol2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          if (abs(ruw)>HUGE(abs(ruw)).OR.ieee_is_nan(ruw)) ruw=-999.
          if (abs(rwt)>HUGE(abs(rwt)).OR.ieee_is_nan(rwt)) rwt=-999.
          if (abs(rwq)>HUGE(abs(rwq)).OR.ieee_is_nan(rwq)) rwq=-999.
          if (abs(rwc)>HUGE(abs(rwc)).OR.ieee_is_nan(rwc)) rwc=-999.

          write(11,*)zpscal(1,1,k)/Hcanopee,time_arps(l),log10(zpscal(1,1,k)/Hcanopee),zpscal(1,1,k)/pbldpth_moytp(l),zpscal(1,1,k),&

     	    umoytp(k,l)/norm_u, vmoytp(k,l)/norm_u, wmoytp(k,l)/norm_u,&

     		sqrt(umoytp(k,l)**2+vmoytp(k,l)**2)/norm_u,&

            (ptbar(1,1,k)+ptmoytp(k,l)-ptbar(1,1,kref)-ptmoytp(kref,l))/norm_theta,(ptbar(1,1,k)+ptmoytp(k,l)-thetaref(l))*(1.0E5/(pbar(1,1,k)+pmoytp(k,l)*rhobar(1,1,k)))**(-287./1004.)/norm_theta,&

     		pmoytp(k,l),(qvmoytp(k,l)-qvmoytp(kref,l))/norm_qv,(polmoytp(k,l)-polmoytp(kref,l))/norm_pol,&

			ubar(1,1,k), vbar(1,1,k), ptbar(1,1,k),qvbar(1,1,k),polbar(1,1,k),&

     		SQRT(ABS(u2moytp(k,l))/norm_uw),SQRT(ABS(v2moytp(k,l))/norm_uw),SQRT(ABS(w2moytp(k,l))/norm_uw),&
            0.5*(u2moytp(k,l)+v2moytp(k,l)+w2moytp(k,l))/norm_uw,&
            u2moytp(k,l),w2moytp(k,l),&   
     		SQRT(ABS(u2moytp(k,l)+2./3.*tkemoytp(k,l))/norm_uw),SQRT(ABS(v2moytp(k,l)+2./3.*tkemoytp(k,l))/norm_uw),SQRT(ABS(w2moytp(k,l)+2./3.*tkemoytp(k,l))/norm_uw),&
            0.5*(u2moytp(k,l)+v2moytp(k,l)+w2moytp(k,l)+tkemoytp(k,l))/norm_uw,&

                        pt2moytp(k,l),qv2moytp(k,l),pol2moytp(k,l),&
     	    SQRT(ABS(p2moytp(k,l)))/ustarcanopee(l)**2,&

			SQRT(ABS(pt2moytp(k,l)))/norm_theta,&

			SQRT(ABS(qv2moytp(k,l)))/norm_qv,SQRT(ABS(pol2moytp(k,l)))/norm_pol,&

			uvmoytp(k,l)/norm_uw,uwmoytp(k,l)/norm_uw,vwmoytp(k,l)/norm_uw,&

			(uwmoytp(k,l)+uwsousmoytp(k,l))/norm_uw,(vwmoytp(k,l)+vwsousmoytp(k,l))/norm_uw,&

			rhobar(5,5,K)*cpair*(wptmoytp(k,l)+wptsousmoytp(k,l))/ABS(shflx_totmoytp(l)),&

			rhobar(5,5,k)*Lvapr*(wqvmoytp(k,l)+wqvsousmoytp(k,l))/ABS(latflx_totmoytp(l)),&
			
			(rhobar(5,5,k)/Md)*(wpolmoytp(k,l)+wpolsousmoytp(k,l))/ABS(co2flx_totmoytp(l)),&

			(wptmoytp(k,l)+wptsousmoytp(k,l))/norm_wt,&

			(wqvmoytp(k,l)+wqvsousmoytp(k,l))/norm_wqv,&
			
			(wpolmoytp(k,l)+wpolsousmoytp(k,l))/norm_wpol,&

			tkemoytp(k,l)/(0.5*(ABS(u2moytp(k,l))+ABS(v2moytp(k,l))+ABS(w2moytp(k,l)))),&

     		u3moytp(k,l),v3moytp(k,l),w3moytp(k,l),pt3moytp(k,l),qv3moytp(k,l),pol3moytp(k,l),&

			0.5*(ABS(u2moytp(k,l))+ABS(v2moytp(k,l))+ABS(w2moytp(k,l)))/norm_u**2,&

     		u4moytp(k,l),v4moytp(k,l),w4moytp(k,l),pt4moytp(k,l),qv4moytp(k,l),pol4moytp(k,l),&
			
	        ruw,rwt,rwq,rwc,&

     	    wpmoytp(k,l)/ustarcanopee(l)**3,&

            SQRT(ABS(pt2moytp(k,l)))/(ptbar(1,1,k)+ptmoytp(k,l)),SQRT(ABS(qv2moytp(k,l)))/(qvbar(1,1,k)+qvmoytp(k,l)),&

			SQRT(ABS(pol2moytp(k,l)))/(polbar(1,1,k)+polmoytp(k,l)),zLobuk(k,l),&

             thetamoycts(k,l)*180/3.14,ATAN(vbar(1,1,k)/ubar(1,1,k))*180/3.14,ptgrad(k,l),&

             SQRT(SQRT((uwmoytp(k,l)+uwsousmoytp(k,l))**2+(vwmoytp(k,l)+vwsousmoytp(k,l))**2))/wstarm(l),&

             SUM(shflxmoytp(1:k,l)),SUM(latflxmoytp(1:k,l)),SUM(co2flxmoytp(1:k,l)),&

             shflxmoytp(k,l),latflxmoytp(k,l),co2flxmoytp(k,l),&
             wptmoytp(k,l)+wptsousmoytp(k,l), wqvmoytp(k,l)+wqvsousmoytp(k,l), wpolmoytp(k,l)+wpolsousmoytp(k,l),&
              TsCmoytp(k,l),TsCsunmoytp(k,l),TsCshademoytp(k,l),&
              ustar(l),wstar(l),wstarm(l),thetastar(l),qvstar(l),polstar(l)




      enddo
      enddo
      
      
        WRITE (11,*)'ZONE T="PBL pas norm", I=', nz-3,'J=',nb_fil
      do l=1,nb_fil
           norm_u = 1.
 norm_uw = 1.
 norm_theta = 1.
 norm_qv = 1.
 norm_pol = 1.
 
 norm_wt = 1.
 norm_wqv = 1.
 norm_wpol = 1.
 
	  do k=2,nz-2
          
          ruw=(uwmoytp(k,l)+uwsousmoytp(k,l))/(SQRT(ABS(u2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwt=(wptmoytp(k,l)+wptsousmoytp(k,l))/(SQRT(ABS(pt2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwq=(wqvmoytp(k,l)+wqvsousmoytp(k,l))/(SQRT(ABS(qv2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          rwc=(wpolmoytp(k,l)+wpolsousmoytp(k,l))/(SQRT(ABS(pol2moytp(k,l)))*SQRT(ABS(w2moytp(k,l))))
          if (abs(ruw)>HUGE(abs(ruw)).OR.ieee_is_nan(ruw)) ruw=-999.
          if (abs(rwt)>HUGE(abs(rwt)).OR.ieee_is_nan(rwt)) rwt=-999.
          if (abs(rwq)>HUGE(abs(rwq)).OR.ieee_is_nan(rwq)) rwq=-999.
          if (abs(rwc)>HUGE(abs(rwc)).OR.ieee_is_nan(rwc)) rwc=-999.

!          write(11,222) zpscal(1,1,k)/Hcanopee,&
          write(11,*) zpscal(1,1,k)/Hcanopee,time_arps(l),log10(zpscal(1,1,k)/Hcanopee),zpscal(1,1,k)/pbldpth_moytp(l),zpscal(1,1,k),&

!     	    (ubar(1,1,k)+umoytp(k,l))/norm_u, (vbar(1,1,k)+vmoytp(k,l))/norm_u, wmoytp(k,l)/norm_u,&

!     		sqrt((ubar(1,1,k)+umoytp(k,l))**2+(vbar(1,1,k)+vmoytp(k,l))**2)/norm_u,&

     	    umoytp(k,l), vmoytp(k,l), wmoytp(k,l),&

!     		sqrt(umoytp(k,l)**2+vmoytp(k,l)**2)/norm_u,&
     		sqrt(umoytp(k,l)**2+vmoytp(k,l)**2),&

            (ptbar(1,1,k)+ptmoytp(k,l)),(ptbar(1,1,k)+ptmoytp(k,l))*(1.0E5/(pbar(1,1,k)+pmoytp(k,l)*rhobar(1,1,k)))**(-287./1004.),&

     		pmoytp(k,l),qvmoytp(k,l)+qvbar(1,1,k),polmoytp(k,l)+polbar(1,1,k),&

			ubar(1,1,k), vbar(1,1,k), ptbar(1,1,k),qvbar(1,1,k),polbar(1,1,k),&

     		ABS(u2moytp(k,l))/norm_uw**2,ABS(v2moytp(k,l))/norm_uw**2,ABS(w2moytp(k,l))/norm_uw**2,&
            0.5*(u2moytp(k,l)+v2moytp(k,l)+w2moytp(k,l))/norm_uw**2,&
            u2moytp(k,l),w2moytp(k,l),&   
     		ABS(u2moytp(k,l)+2./3.*tkemoytp(k,l))/norm_uw**2,ABS(v2moytp(k,l)+2./3.*tkemoytp(k,l))/norm_uw**2,ABS(w2moytp(k,l)+2./3.*tkemoytp(k,l))/norm_uw**2,&
            0.5*(u2moytp(k,l)+v2moytp(k,l)+w2moytp(k,l)+tkemoytp(k,l))/norm_uw**2,&

                        pt2moytp(k,l),qv2moytp(k,l),pol2moytp(k,l),&
     	    SQRT(ABS(p2moytp(k,l)))/ustarcanopee(l)**2,&

			ABS(pt2moytp(k,l))/norm_theta**2,&

			ABS(qv2moytp(k,l))/norm_qv**2,ABS(pol2moytp(k,l))/norm_pol**2,&

			uvmoytp(k,l)/norm_uw**2,uwmoytp(k,l)/norm_uw**2,vwmoytp(k,l)/norm_uw**2,&

			(uwmoytp(k,l)+uwsousmoytp(k,l))/norm_uw**2,(vwmoytp(k,l)+vwsousmoytp(k,l))/norm_uw**2,&

			rhobar(5,5,K)*cpair*(wptmoytp(k,l)+wptsousmoytp(k,l))/ABS(shflx_totmoytp(l)),&

			rhobar(5,5,k)*Lvapr*(wqvmoytp(k,l)+wqvsousmoytp(k,l))/ABS(latflx_totmoytp(l)),&
			
			(rhobar(5,5,k)/Md)*(wpolmoytp(k,l)+wpolsousmoytp(k,l))/ABS(co2flx_totmoytp(l)),&

			rhobar(5,5,K)*cpair*(wptmoytp(k,l)+wptsousmoytp(k,l))/norm_wt**2,&

			rhobar(5,5,k)*Lvapr*(wqvmoytp(k,l)+wqvsousmoytp(k,l))/norm_wqv**2,&
			
			(rhobar(5,5,k)/Md)*(wpolmoytp(k,l)+wpolsousmoytp(k,l))/norm_wpol**2,&

			tkemoytp(k,l)/(0.5*(ABS(u2moytp(k,l))+ABS(v2moytp(k,l))+ABS(w2moytp(k,l)))),&

     		u3moytp(k,l),v3moytp(k,l),w3moytp(k,l),pt3moytp(k,l),qv3moytp(k,l),pol3moytp(k,l),&

			0.5*(ABS(u2moytp(k,l))+ABS(v2moytp(k,l))+ABS(w2moytp(k,l)))/norm_u**2,&

     		u4moytp(k,l),v4moytp(k,l),w4moytp(k,l),pt4moytp(k,l),qv4moytp(k,l),pol4moytp(k,l),&
			
	        ruw,rwt,rwq,rwc,&

     	    wpmoytp(k,l)/ustarcanopee(l)**3,&

            SQRT(ABS(pt2moytp(k,l)))/(ptbar(1,1,k)+ptmoytp(k,l)),SQRT(ABS(qv2moytp(k,l)))/(qvbar(1,1,k)+qvmoytp(k,l)),&

			SQRT(ABS(pol2moytp(k,l)))/(polbar(1,1,k)+polmoytp(k,l)),zLobuk(k,l),&

             thetamoycts(k,l)*180/3.14,ATAN(vbar(1,1,k)/ubar(1,1,k))*180/3.14,ptgrad(k,l),&

             SQRT(SQRT((uwmoytp(k,l)+uwsousmoytp(k,l))**2+(vwmoytp(k,l)+vwsousmoytp(k,l))**2)),&

             SUM(shflxmoytp(1:k,l)),SUM(latflxmoytp(1:k,l)),SUM(co2flxmoytp(1:k,l)),&

             shflxmoytp(k,l),latflxmoytp(k,l),co2flxmoytp(k,l),&
             wptmoytp(k,l)+wptsousmoytp(k,l), wqvmoytp(k,l)+wqvsousmoytp(k,l), wpolmoytp(k,l)+wpolsousmoytp(k,l),&
              TsCmoytp(k,l),TsCsunmoytp(k,l),TsCshademoytp(k,l),&
              ustar(l),wstar(l),wstarm(l),thetastar(l),qvstar(l),polstar(l)

      enddo
      enddo
	   
      CLOSE(11)
      
222   FORMAT(37(1X,F14.4))	   

     !print *,'rhobar=',rhobar(5,5,10)
      
      
      
      
    OPEN ( 11, FILE = 'Quadrant_time.plt',FORM = 'formatted', STATUS = 'unknown', IOSTAT = istat)
	WRITE (11,*)'TITLE = "',tecout( 1 : ldyn),'"'
	WRITE (11,'(a)')'VARIABLES="x" "z" "z/h","log10(z/h)","z/zi","z",&
               "uwI","uwII","uwIII","uwIV","uwInb","uwIInb","uwIIInb","uwIVnb",&
               "uwIm","uwIIm","uwIIIm","uwIVm","uwInbm","uwIInbm","uwIIInbm","uwIVnbm",&
               "wtI","wtII","wtIII","wtIV","wtInb","wtIInb","wtIIInb","wtIVnb",&
               "wtIm","wtIIm","wtIIIm","wtIVm","wtInbm","wtIInbm","wtIIInbm","wtIVnbm",&
               "wqI","wqII","wqIII","wqIV","wqInb","wqIInb","wqIIInb","wqIVnb",&
               "wqIm","wqIIm","wqIIIm","wqIVm","wqInbm","wqIInbm","wqIIInbm","wqIVnbm",&
               "wcI","wcII","wcIII","wcIV","wcInb","wcIInb","wcIIInb","wcIVnb",&
               "wcIm","wcIIm","wcIIIm","wcIVm","wcInbm","wcIInbm","wcIIInbm","wcIVnbm",&
               "uwIVII","uwIVIIm","uwIVIInb","uwIVIInbm"&
	   '

    WRITE (11,*)'ZONE T="norm Dupont", I=', nx-2, 'J=',nz-1
    do k=1,nz-1
        do i=2,nx-1

            ! z/zi avec le zi moyen sur les fichiers (l valait nb_fil+1 ici : hors bornes)
            write(11,*) xscal(i),zpscal(1,1,k),zpscal(1,1,k)/Hcanopee,log10(zpscal(1,1,k)/Hcanopee),zpscal(1,1,k)/(SUM(pbldpth_moytp)/nb_fil),zpscal(1,1,k),&
               SUM(uwI(i,k,:))/nb_fil,SUM(uwII(i,k,:))/nb_fil,SUM(uwIII(i,k,:))/nb_fil,SUM(uwIV(i,k,:))/nb_fil,SUM(uwInb(i,k,:))/nb_fil,SUM(uwIInb(i,k,:))/nb_fil,SUM(uwIIInb(i,k,:))/nb_fil,SUM(uwIVnb(i,k,:))/nb_fil,&
               SUM(uwIm(i,k,:))/nb_fil,SUM(uwIIm(i,k,:))/nb_fil,SUM(uwIIIm(i,k,:))/nb_fil,SUM(uwIVm(i,k,:))/nb_fil,SUM(uwInbm(i,k,:))/nb_fil,SUM(uwIInbm(i,k,:))/nb_fil,SUM(uwIIInbm(i,k,:))/nb_fil,SUM(uwIVnbm(i,k,:))/nb_fil,&
               SUM(wtI(i,k,:))/nb_fil,SUM(wtII(i,k,:))/nb_fil,SUM(wtIII(i,k,:))/nb_fil,SUM(wtIV(i,k,:))/nb_fil,SUM(wtInb(i,k,:))/nb_fil,SUM(wtIInb(i,k,:))/nb_fil,SUM(wtIIInb(i,k,:))/nb_fil,SUM(wtIVnb(i,k,:))/nb_fil,&
               SUM(wtIm(i,k,:))/nb_fil,SUM(wtIIm(i,k,:))/nb_fil,SUM(wtIIIm(i,k,:))/nb_fil,SUM(wtIVm(i,k,:))/nb_fil,SUM(wtInbm(i,k,:))/nb_fil,SUM(wtIInbm(i,k,:))/nb_fil,SUM(wtIIInbm(i,k,:))/nb_fil,SUM(wtIVnbm(i,k,:))/nb_fil,&
               SUM(wqI(i,k,:))/nb_fil,SUM(wqII(i,k,:))/nb_fil,SUM(wqIII(i,k,:))/nb_fil,SUM(wqIV(i,k,:))/nb_fil,SUM(wqInb(i,k,:))/nb_fil,SUM(wqIInb(i,k,:))/nb_fil,SUM(wqIIInb(i,k,:))/nb_fil,SUM(wqIVnb(i,k,:))/nb_fil,&
               SUM(wqIm(i,k,:))/nb_fil,SUM(wqIIm(i,k,:))/nb_fil,SUM(wqIIIm(i,k,:))/nb_fil,SUM(wqIVm(i,k,:))/nb_fil,SUM(wqInbm(i,k,:))/nb_fil,SUM(wqIInbm(i,k,:))/nb_fil,SUM(wqIIInbm(i,k,:))/nb_fil,SUM(wqIVnbm(i,k,:))/nb_fil,&
               SUM(wcI(i,k,:))/nb_fil,SUM(wcII(i,k,:))/nb_fil,SUM(wcIII(i,k,:))/nb_fil,SUM(wcIV(i,k,:))/nb_fil,SUM(wcInb(i,k,:))/nb_fil,SUM(wcIInb(i,k,:))/nb_fil,SUM(wcIIInb(i,k,:))/nb_fil,SUM(wcIVnb(i,k,:))/nb_fil,&
               SUM(wcIm(i,k,:))/nb_fil,SUM(wcIIm(i,k,:))/nb_fil,SUM(wcIIIm(i,k,:))/nb_fil,SUM(wcIVm(i,k,:))/nb_fil,SUM(wcInbm(i,k,:))/nb_fil,SUM(wcIInbm(i,k,:))/nb_fil,SUM(wcIIInbm(i,k,:))/nb_fil,SUM(wcIVnbm(i,k,:))/nb_fil,&
               SUM(uwIV(i,k,:)/uwII(i,k,:))/nb_fil,SUM(uwIVm(i,k,:)/uwIIm(i,k,:))/nb_fil,&
               SUM(uwIVnb(i,k,:)/uwIInb(i,k,:))/nb_fil,SUM(uwIVnbm(i,k,:)/uwIInbm(i,k,:))/nb_fil

       enddo
    enddo
    CLOSE(11)

!-------------------------------------------------------------------------------

    WRITE ( UNIT = timsnd, FMT = '(i6.6)') Nint( curtim)

    WRITE ( UNIT = tecout2, FMT = '(a,a)') 'STAT_BRAY_ARPS_'//timsnd//'.plt'


    OPEN (55, FILE = tecout2,FORM = 'formatted', STATUS = 'unknown')

	WRITE (55,*)'TITLE = "',tecout2,'"'


	WRITE(55,'(a)')'VARIABLES= "z" "time (h)" "u" "vent_dir" "w" "vent" &
	           "Sigmau" "Sigmav" "Sigmaw" "uw" &
			   "Sku" "Skv" "Skw" "tke" "Ktu" "Ktv" "Ktw"  &
			   "ecart_vent" "ecart_w" "ecart_sigmau" "ecart_sigmav" "ecart_sigmaw" &
			   "ecart_uw" "ecart_sku" "ecart_skv" "ecart_skw" &
			   "ecart_tke" "ecart_ktu" "ecart_ktv" "ecart_ktw"  &

               "temp" "qv" "c" "Sigmatemp" "Sigmaqv" "Sigmac" "wt" "wq" "wc" &
			   "Sktemp" "Skqv" "Skc" "Kttemp" "Ktqv" "Ktc" &
			   "ecart_temp" "ecart_qv" "ecart_c" &
			   "ecart_sigmatemp" "ecart_sigmaqv" "ecart_sigmac" "ecart_wt" "ecart_wq" "ecart_wc" &
			   "ecart_sktemp" "ecart_skqv" "ecart_skc" "ecart_kttemp" "ecart_ktqv" "ecart_ktc" &
						   '
	

        WRITE (55,*)'ZONE T="Canopee instable", I=', nz-3,'J=',nb_fil

        DO l=1,nb_fil
 norm_u = 1.
 norm_uw = 1.
 norm_theta = 1.
 norm_wt = 1.
 norm_qv = 1.
 norm_wqv = 1.
 norm_pol = 1.
 norm_wpol = 1.

! norm_u = uref(l)
! norm_uw = ustarref(l)
! norm_theta = thetaref(l)-273.15
! norm_wt = thetastarref(l)
! norm_qv = qvref(l)
! norm_wqv = qvstarref(l)
! norm_pol = polref(l)
! norm_wpol = polstarref(l)
	    DO k=2,nz-2

          write(55,*)zpscal(1,1,k),time_arps(l),&
		  
		    umoytp(k,l)/norm_u,0.,&

			wmoytp(k,l)/norm_u,sqrt(umoytp(k,l)**2+vmoytp(k,l)**2)/norm_u,&

            SQRT(ABS(u2moytp(k,l)+2./3.*tkemoytp(k,l)))/norm_u,SQRT(ABS(v2moytp(k,l)+2./3.*tkemoytp(k,l)))/norm_u,SQRT(ABS(w2moytp(k,l)+2./3.*tkemoytp(k,l)))/norm_u,&

            uwmoytp(k,l)/norm_uw**2,&

            u3moytp(k,l),v3moytp(k,l),w3moytp(k,l),&

            0.5*(ABS(u2moytp(k,l))+ABS(v2moytp(k,l))+ABS(w2moytp(k,l)))/norm_u**2,&

            u4moytp(k,l),v4moytp(k,l),w4moytp(k,l),&

            0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,&

            ((ptbar(1,1,k)+ptmoytp(k,l))*(1.0E5/(pbar(1,1,k)+pmoytp(k,l)*rhobar(1,1,k)))**(-287./1004.)-273.15)/norm_theta,&

            (qvbar(1,1,k)+qvmoytp(k,l))/norm_qv,(polbar(1,1,k)+polmoytp(k,l))/norm_pol,&

            SQRT(ABS(pt2moytp(k,l)))/norm_theta,SQRT(ABS(qv2moytp(k,l)))/norm_qv,SQRT(ABS(pol2moytp(k,l)))/norm_pol,&

            (wptmoytp(k,l)+wptsousmoytp(k,l))/norm_wt**2,(wqvmoytp(k,l)+wqvsousmoytp(k,l))/norm_wqv**2,(wpolmoytp(k,l)+wpolsousmoytp(k,l))/norm_wpol**2,&

            pt3moytp(k,l),qv3moytp(k,l),pol3moytp(k,l),&

			pt4moytp(k,l),qv4moytp(k,l),pol4moytp(k,l),&
			
            0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.

        enddo
        enddo
	   
	CLOSE(55)
    
    OPEN (55, FILE = 'PBL_height.dat',FORM = 'formatted', STATUS = 'unknown')

    DO l=1,nb_fil
      WRITE (55,*)time_arps2(l),time_arps(l),pbldpth_moytp(l)
    ENDDO
	CLOSE(55)

!-------------------------------------------------------------------------------

      DEALLOCATE(xscal,yscal,zpscal,zc,zm,umoy,ugradz)
      DEALLOCATE(correl_max)
      DEALLOCATE(upprime2)
      DEALLOCATE(ustarcanopee, tkecanopee, ucanopee, Lobukref)
      DEALLOCATE (uref,ustarref,thetaref,thetastarref,qvref,qvstarref,polref,polstarref)


      RETURN

      END

!*****************************************************************************
!
!
!
!*****************************************************************************

	SUBROUTINE STATISTIQUE(nx,ny,nz,nzsoil,uscal,vscal,wscal,&

!            !modification myrtille
!            l,nb_fil,Nttraces,time_arps,tttraces,&
              Nxtraces,txtraces,&
!            !fin modification

            p,pt,qv,pol,tke,shflx,latflx,co2flx,rnflx,&
	           TsC,TsC_sun,TsC_shade,tsoil,qsoil,&
	           uwsous,vwsous,wptsous,wqvsous,wpolsous,&
			   ventmoy,vent2moy,&
	           umoy,vmoy,wmoy,pmoy,ptmoy,qvmoy,polmoy,&
			   u2moy,v2moy,w2moy,p2moy,pt2moy,qv2moy,pol2moy,&
			   u3moy,v3moy,w3moy,pt3moy,qv3moy,pol3moy,&
			   u4moy,v4moy,w4moy,pt4moy,qv4moy,pol4moy,&
			   uvmoy,uwmoy,vwmoy,wpmoy,wptmoy,wqvmoy,wpolmoy,&
			   tkemoy,shflxmoy,latflxmoy,co2flxmoy,rnflxmoy,&
			   shflx2moy,latflx2moy,co2flx2moy,rnflx2moy,&
	           TsCmoy,TsCsunmoy,TsCshademoy,tsoilmoy,qsoilmoy,&
	           TsC2moy,TsCsun2moy,TsCshade2moy,tsoil2moy,qsoil2moy,&
			   uwsousmoy,vwsousmoy,wptsousmoy,wqvsousmoy,wpolsousmoy,&

			   shflx_vent_moytp,shflx_w_moytp,shflx_pt_moytp,shflx_qv_moytp,shflx_pol_moytp,&
	           shflx_TsC_moytp,shflx_tsoil_moytp,shflx_qsoil_moytp,&
			   
			   latflx_vent_moytp,latflx_w_moytp,latflx_pt_moytp,latflx_qv_moytp,latflx_pol_moytp,&
	           latflx_TsC_moytp,latflx_tsoil_moytp,latflx_qsoil_moytp,&
			   
			   co2flx_vent_moytp,co2flx_w_moytp,co2flx_pt_moytp,co2flx_qv_moytp,co2flx_pol_moytp,&
	           co2flx_TsC_moytp,co2flx_tsoil_moytp,co2flx_qsoil_moytp,&

			   TsC_vent_moytp,TsC_w_moytp,TsC_pt_moytp,TsC_qv_moytp,TsC_pol_moytp,&
	           TsC_TsC_moytp,TsC_tsoil_moytp,TsC_qsoil_moytp, &

               uwI,uwII,uwIII,uwIV,uwInb,uwIInb,uwIIInb,uwIVnb,&
               uwIm,uwIIm,uwIIIm,uwIVm,uwInbm,uwIInbm,uwIIInbm,uwIVnbm,&
               wtI,wtII,wtIII,wtIV,wtInb,wtIInb,wtIIInb,wtIVnb,&
               wtIm,wtIIm,wtIIIm,wtIVm,wtInbm,wtIInbm,wtIIInbm,wtIVnbm,&
               wqI,wqII,wqIII,wqIV,wqInb,wqIInb,wqIIInb,wqIVnb,&
               wqIm,wqIIm,wqIIIm,wqIVm,wqInbm,wqIInbm,wqIIInbm,wqIVnbm,&
               wcI,wcII,wcIII,wcIV,wcInb,wcIInb,wcIIInb,wcIVnb,&
               wcIm,wcIIm,wcIIIm,wcIVm,wcInbm,wcIInbm,wcIIInbm,wcIVnbm &
			   )

	IMPLICIT none

	INTEGER nx,ny,nz,nzsoil
  INTEGER Nxtraces

!  !modification myrtille
!  INTEGER l,nb_fil,Nttraces
!  REAL time_arps(nb_fil),tttraces(Nttraces)
!  !fin

	REAL uscal(nx,ny,nz),vscal(nx,ny,nz),wscal(nx,ny,nz),&
	     p(nx,ny,nz),pt(nx,ny,nz),qv(nx,ny,nz),pol(nx,ny,nz),tke(nx,ny,nz),&
         shflx(nx,ny,nz),latflx(nx,ny,nz),co2flx(nx,ny,nz),rnflx(nx,ny,nz),&
         uwsous(nx,ny,nz),vwsous(nx,ny,nz),wptsous(nx,ny,nz),wqvsous(nx,ny,nz),wpolsous(nx,ny,nz)

        INTEGER txtraces(Nxtraces)

	REAL TsC(nx,ny,nz),TsC_sun(nx,ny,nz),TsC_shade(nx,ny,nz),tsoil(nx,ny,nzsoil),qsoil(nx,ny,nzsoil)

	REAL ventmoy(nz),vent2moy(nz),umoy(nz),vmoy(nz),wmoy(nz),pmoy(nz),ptmoy(nz),qvmoy(nz),polmoy(nz),&
	     u2moy(nz),v2moy(nz),w2moy(nz),p2moy(nz),pt2moy(nz),qv2moy(nz),pol2moy(nz),&
		 u3moy(nz),v3moy(nz),w3moy(nz),pt3moy(nz),qv3moy(nz),pol3moy(nz),&
		 u4moy(nz),v4moy(nz),w4moy(nz),pt4moy(nz),qv4moy(nz),pol4moy(nz),&
		 uvmoy(nz),uwmoy(nz),vwmoy(nz),wpmoy(nz),wptmoy(nz),wqvmoy(nz),wpolmoy(nz),&
		 tkemoy(nz),&
         shflxmoy(nz,5),latflxmoy(nz,5),co2flxmoy(nz,5),rnflxmoy(nz,5),&
         shflx2moy(nz),latflx2moy(nz),co2flx2moy(nz),rnflx2moy(nz),&
         uwsousmoy(nz),vwsousmoy(nz),wptsousmoy(nz),wqvsousmoy(nz),wpolsousmoy(nz)
    
    REAL       uwI(nx,nz),uwII(nx,nz),uwIII(nx,nz),uwIV(nx,nz),uwInb(nx,nz),uwIInb(nx,nz),uwIIInb(nx,nz),uwIVnb(nx,nz),&
               uwIm(nx,nz),uwIIm(nx,nz),uwIIIm(nx,nz),uwIVm(nx,nz),uwInbm(nx,nz),uwIInbm(nx,nz),uwIIInbm(nx,nz),uwIVnbm(nx,nz),&
               wtI(nx,nz),wtII(nx,nz),wtIII(nx,nz),wtIV(nx,nz),wtInb(nx,nz),wtIInb(nx,nz),wtIIInb(nx,nz),wtIVnb(nx,nz),&
               wtIm(nx,nz),wtIIm(nx,nz),wtIIIm(nx,nz),wtIVm(nx,nz),wtInbm(nx,nz),wtIInbm(nx,nz),wtIIInbm(nx,nz),wtIVnbm(nx,nz),&
               wqI(nx,nz),wqII(nx,nz),wqIII(nx,nz),wqIV(nx,nz),wqInb(nx,nz),wqIInb(nx,nz),wqIIInb(nx,nz),wqIVnb(nx,nz),&
               wqIm(nx,nz),wqIIm(nx,nz),wqIIIm(nx,nz),wqIVm(nx,nz),wqInbm(nx,nz),wqIInbm(nx,nz),wqIIInbm(nx,nz),wqIVnbm(nx,nz),&
               wcI(nx,nz),wcII(nx,nz),wcIII(nx,nz),wcIV(nx,nz),wcInb(nx,nz),wcIInb(nx,nz),wcIIInb(nx,nz),wcIVnb(nx,nz),&
               wcIm(nx,nz),wcIIm(nx,nz),wcIIIm(nx,nz),wcIVm(nx,nz),wcInbm(nx,nz),wcIInbm(nx,nz),wcIIInbm(nx,nz),wcIVnbm(nx,nz)


	REAL TsCmoy(nz,5),TsCsunmoy(nz),TsCshademoy(nz),tsoilmoy(nzsoil),qsoilmoy(nzsoil)
	REAL TsC2moy(nz),TsCsun2moy(nz),TsCshade2moy(nz),tsoil2moy(nzsoil),qsoil2moy(nzsoil)

	REAL shflx_vent_moytp(nz),shflx_w_moytp(nz),shflx_pt_moytp(nz),shflx_qv_moytp(nz),shflx_pol_moytp(nz),&
	             shflx_TsC_moytp(nz),shflx_tsoil_moytp(nz),shflx_qsoil_moytp(nz)

	REAL latflx_vent_moytp(nz),latflx_w_moytp(nz),latflx_pt_moytp(nz),latflx_qv_moytp(nz),latflx_pol_moytp(nz),&
	             latflx_TsC_moytp(nz),latflx_tsoil_moytp(nz),latflx_qsoil_moytp(nz)

	REAL co2flx_vent_moytp(nz),co2flx_w_moytp(nz),co2flx_pt_moytp(nz),co2flx_qv_moytp(nz),co2flx_pol_moytp(nz),&
	             co2flx_TsC_moytp(nz),co2flx_tsoil_moytp(nz),co2flx_qsoil_moytp(nz)

	REAL TsC_vent_moytp(nz),TsC_w_moytp(nz),TsC_pt_moytp(nz),TsC_qv_moytp(nz),TsC_pol_moytp(nz),&
	             TsC_TsC_moytp(nz),TsC_tsoil_moytp(nz),TsC_qsoil_moytp(nz)

	INTEGER i,j,k
    REAL nxnyinv

    REAL, ALLOCATABLE :: tmp_vent2(:,:,:)
    
    !--------------------------------------------------------------------------------------------------------------------
    !--------------------------------------------------------------------------------------------------------------------
        
    !write(22,*)pt(2:nx-1,2:ny-1,6)

!    !Modification Myrtille : ajout de sorties x, y à t fixé
!
!    !Fin modification

    ALLOCATE(tmp_vent2(nx,ny,nz)) ![CARO]
    tmp_vent2=0.0

	 DO j=2,ny-1
	 DO i=2,nx-1
            DO k=1,nz-1
                  tmp_vent2(i,j,k) = uscal(i,j,k)**2+vscal(i,j,k)**2 ![CARO]
            ENDDO
    ENDDO
    ENDDO

     nxnyinv=1./((nx-2)*(ny-2))

  	 DO k=1,nzsoil
    tsoilmoy(k)    = SUM(tsoil(2:nx-1,2:ny-1,k))*nxnyinv ! tsoilmoy(k)        +tsoil(i,j,k)
    qsoilmoy(k)    = SUM(qsoil(2:nx-1,2:ny-1,k))*nxnyinv ! qsoilmoy(k)        +qsoil(i,j,k)
    tsoil2moy(k)    = SUM((tsoil(2:nx-1,2:ny-1,k)-tsoilmoy(k))**2)*nxnyinv ! tsoil2moy(k)        +tsoil(i,j,k)*tsoil(i,j,k)
    qsoil2moy(k)    = SUM((qsoil(2:nx-1,2:ny-1,k)-qsoilmoy(k))**2)*nxnyinv ! qsoil2moy(k)        +qsoil(i,j,k)*qsoil(i,j,k)
     ENDDO
     

  	 DO k=1,nz-1
         
         !moment order 1
    TsCmoy(k,1)    = SUM(TsC(2:nx-1,2:ny-1,k))*nxnyinv ! TsCmoy(k)        +TsC(i,j,k)
    TsCsunmoy(k)    = SUM(TsC_sun(2:nx-1,2:ny-1,k))*nxnyinv ! TsCmoy(k)        +TsC(i,j,k)
    TsCshademoy(k)    = SUM(TsC_shade(2:nx-1,2:ny-1,k))*nxnyinv ! TsCmoy(k)        +TsC(i,j,k)

    shflxmoy(k,1)    = SUM(shflx(2:nx-1,2:ny-1,k))*nxnyinv ! shflxmoy(k)        +shflx(i,j,k)

    latflxmoy(k,1)    = SUM(latflx(2:nx-1,2:ny-1,k))*nxnyinv ! latflxmoy(k)        +latflx(i,j,k)

    co2flxmoy(k,1)    = SUM(co2flx(2:nx-1,2:ny-1,k))*nxnyinv  ! co2flxmoy(k)        +co2flx(i,j,k)

    rnflxmoy(k,1)    = SUM(rnflx(2:nx-1,2:ny-1,k))*nxnyinv  ! rnflxmoy(k)        +rnflx(i,j,k)

    !Calcul sur la canopée maïs et la canopée forêt spécifiquement

    TsCmoy(k,2)    = SUM(TsC(txtraces(Nxtraces),2:ny-1,k))/(ny-2) ! TsCmoy(k)        +TsC(i,j,k)
    TsCmoy(k,3)    = SUM(TsC(txtraces(1),2:ny-1,k))/(ny-2) ! TsCmoy(k)        +TsC(i,j,k)
    TsCmoy(k,4)    = TsC(txtraces(Nxtraces),10,k) ! TsCmoy(k)        +TsC(i,j,k)
    TsCmoy(k,5)    = TsC(txtraces(1),10,k) ! TsCmoy(k)        +TsC(i,j,k)
    shflxmoy(k,2)    = SUM(shflx(txtraces(Nxtraces),2:ny-1,k))/(ny-2)
    latflxmoy(k,2)    = SUM(latflx(txtraces(Nxtraces),2:ny-1,k))/(ny-2)
    co2flxmoy(k,2)    = SUM(co2flx(txtraces(Nxtraces),2:ny-1,k))/(ny-2)
    rnflxmoy(k,2)    = SUM(rnflx(txtraces(Nxtraces),2:ny-1,k))/(ny-2)
    shflxmoy(k,3)    = SUM(shflx(txtraces(1),2:ny-1,k))/(ny-2)
    latflxmoy(k,3)    = SUM(latflx(txtraces(1),2:ny-1,k))/(ny-2)
    co2flxmoy(k,3)    = SUM(co2flx(txtraces(1),2:ny-1,k))/(ny-2)
    rnflxmoy(k,3)    = SUM(rnflx(txtraces(1),2:ny-1,k))/(ny-2)
    shflxmoy(k,4)    = shflx(txtraces(Nxtraces),10,k)
    latflxmoy(k,4)    = latflx(txtraces(Nxtraces),10,k)
    co2flxmoy(k,4)    = co2flx(txtraces(Nxtraces),10,k)
    rnflxmoy(k,4)    = rnflx(txtraces(Nxtraces),10,k)
    shflxmoy(k,5)    = shflx(txtraces(1),10,k)
    latflxmoy(k,5)    = latflx(txtraces(1),10,k)
    co2flxmoy(k,5)    = co2flx(txtraces(1),10,k)
    rnflxmoy(k,5)    = rnflx(txtraces(1),10,k)


    ventmoy(k)  = SUM(SQRT(tmp_vent2(2:nx-1,2:ny-1,k)))*nxnyinv  ! ventmoy(k)        +SQRT(uscal(i,j,k)**2+vscal(i,j,k)**2)

    vent2moy(k)        = SUM(tmp_vent2(2:nx-1,2:ny-1,k))*nxnyinv ! vent2moy(k)        +(uscal(i,j,k)**2+vscal(i,j,k)**2)

    umoy(k)        = SUM(uscal(2:nx-1,2:ny-1,k))*nxnyinv ! umoy(k)        +uscal(i,j,k)

    vmoy(k)        = SUM(vscal(2:nx-1,2:ny-1,k))*nxnyinv ! vmoy(k)        +vscal(i,j,k)

    wmoy(k)        = SUM(wscal(2:nx-1,2:ny-1,k))*nxnyinv ! wmoy(k)        +wscal(i,j,k)

    tkemoy(k)    = SUM(tke(2:nx-1,2:ny-1,k))*nxnyinv ! tkemoy(k)        +tke(i,j,k)

    ptmoy(k)        = SUM(pt(2:nx-1,2:ny-1,k))*nxnyinv ! ptmoy(k)        +pt(i,j,k)

    pmoy(k)        = SUM(p(2:nx-1,2:ny-1,k))*nxnyinv ! pmoy(k)        +p(i,j,k)

    qvmoy(k)        =  SUM(qv(2:nx-1,2:ny-1,k))*nxnyinv ! qvmoy(k)        + qv(i,j,k)

    polmoy(k)        = SUM(pol(2:nx-1,2:ny-1,k))*nxnyinv ! polmoy(k)        + pol(i,j,k)

    uwsousmoy(k)        = SUM(uwsous(2:nx-1,2:ny-1,k))*nxnyinv ! uwsousmoy(k)        + uwsous(i,j,k)

    vwsousmoy(k)        =  SUM(vwsous(2:nx-1,2:ny-1,k))*nxnyinv ! vwsousmoy(k)        + vwsous(i,j,k)

    wptsousmoy(k)        = SUM(wptsous(2:nx-1,2:ny-1,k))*nxnyinv ! wptsousmoy(k)        + wptsous(i,j,k)

    wqvsousmoy(k)        = SUM(wqvsous(2:nx-1,2:ny-1,k))*nxnyinv ! wqvsousmoy(k)        + wqvsous(i,j,k)

    wpolsousmoy(k)        = SUM(wpolsous(2:nx-1,2:ny-1,k))*nxnyinv ! wpolsousmoy(k)        + wpolsous(i,j,k)


!Moment order 2
    TsC2moy(k)    = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))**2)*nxnyinv ! TsC2moy(k)        +TsC(i,j,k)*TsC(i,j,k)
    TsCsun2moy(k)    = SUM((TsC_sun(2:nx-1,2:ny-1,k)-TsCsunmoy(k))**2)*nxnyinv ! TsC2moy(k)        +TsC(i,j,k)*TsC(i,j,k)
    TsCshade2moy(k)    = SUM((TsC_shade(2:nx-1,2:ny-1,k)-TsCshademoy(k))**2)*nxnyinv ! TsC2moy(k)        +TsC(i,j,k)*TsC(i,j,k)

    shflx2moy(k)    = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))**2)*nxnyinv ! shflx2moy(k)        +shflx(i,j,k)*shflx(i,j,k)

    latflx2moy(k)    = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))**2)*nxnyinv ! latflx2moy(k)        +latflx(i,j,k)*latflx(i,j,k)

    co2flx2moy(k)    = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))**2)*nxnyinv ! co2flx2moy(k)        +co2flx(i,j,k)*co2flx(i,j,k)

    rnflx2moy(k)    = SUM((rnflx(2:nx-1,2:ny-1,k)-rnflxmoy(k,1))**2)*nxnyinv ! rnflx2moy(k)        +rnflx(i,j,k)*rnflx(i,j,k)

    u2moy(k)    = SUM((uscal(2:nx-1,2:ny-1,k)-umoy(k))**2)*nxnyinv ! u2moy(k)        +uscal(i,j,k)*uscal(i,j,k)

    v2moy(k)    = SUM((vscal(2:nx-1,2:ny-1,k)-vmoy(k))**2)*nxnyinv ! v2moy(k)        +vscal(i,j,k)*vscal(i,j,k)

    w2moy(k)    = SUM((wscal(2:nx-1,2:ny-1,k)-wmoy(k))**2)*nxnyinv ! w2moy(k)        +wscal(i,j,k)*wscal(i,j,k)

    pt2moy(k)    = SUM((pt(2:nx-1,2:ny-1,k)-ptmoy(k))**2)*nxnyinv ! pt2moy(k)        +pt(i,j,k)*pt(i,j,k)

    qv2moy(k)    = SUM((qv(2:nx-1,2:ny-1,k)-qvmoy(k))**2)*nxnyinv ! qv2moy(k)        +qv(i,j,k)*qv(i,j,k)

    pol2moy(k)    = SUM((pol(2:nx-1,2:ny-1,k)-polmoy(k))**2)*nxnyinv ! pol2moy(k)        +pol(i,j,k)*pol(i,j,k)
    
    p2moy(k)    = SUM((p(2:nx-1,2:ny-1,k)-pmoy(k))**2)*nxnyinv ! p2moy(k)        +p(i,j,k)*p(i,j,k)

    wpmoy(k)    = SUM((wscal(2:nx-1,2:ny-1,k)-wmoy(k))*(p(2:nx-1,2:ny-1,k)-pmoy(k)))*nxnyinv ! wpmoy(k)        +wscal(i,j,k)*p(i,j,k)
		
    uvmoy(k)    = SUM((uscal(2:nx-1,2:ny-1,k)-umoy(k))*(vscal(2:nx-1,2:ny-1,k)-vmoy(k)))*nxnyinv ! uvmoy(k)        +uscal(i,j,k)*vscal(i,j,k)

    uwmoy(k)    = SUM((uscal(2:nx-1,2:ny-1,k)-umoy(k))*(wscal(2:nx-1,2:ny-1,k)-wmoy(k)))*nxnyinv ! uwmoy(k)        +uscal(i,j,k)*wscal(i,j,k)

    vwmoy(k)    = SUM((vscal(2:nx-1,2:ny-1,k)-vmoy(k))*(wscal(2:nx-1,2:ny-1,k)-wmoy(k)))*nxnyinv ! vwmoy(k)        +vscal(i,j,k)*wscal(i,j,k)

    wptmoy(k)    = SUM((wscal(2:nx-1,2:ny-1,k)-wmoy(k))*(pt(2:nx-1,2:ny-1,k)-ptmoy(k)))*nxnyinv ! wptmoy(k)        +wscal(i,j,k)*pt(i,j,k)

    wqvmoy(k)    = SUM((wscal(2:nx-1,2:ny-1,k)-wmoy(k))*(qv(2:nx-1,2:ny-1,k)-qvmoy(k)))*nxnyinv ! wqvmoy(k)        +wscal(i,j,k)*qv(i,j,k)

    wpolmoy(k)    = SUM((wscal(2:nx-1,2:ny-1,k)-wmoy(k))*(pol(2:nx-1,2:ny-1,k)-polmoy(k)))*nxnyinv ! wpolmoy(k)        +wscal(i,j,k)*pol(i,j,k)    

    shflx_tsoil_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(tsoil(2:nx-1,2:ny-1,1)-tsoilmoy(1)))*nxnyinv ! shflx_tsoil_moytp(k) + shflx(i,j,k)*tsoil(i,j,1)
    shflx_qsoil_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(qsoil(2:nx-1,2:ny-1,1)-qsoilmoy(1)))*nxnyinv ! shflx_qsoil_moytp(k) + shflx(i,j,k)*qsoil(i,j,1)
    latflx_tsoil_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(tsoil(2:nx-1,2:ny-1,1)-tsoilmoy(1)))*nxnyinv ! latflx_tsoil_moytp(k) + latflx(i,j,k)*tsoil(i,j,1)
    latflx_qsoil_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(qsoil(2:nx-1,2:ny-1,1)-qsoilmoy(1)))*nxnyinv ! latflx_qsoil_moytp(k) + latflx(i,j,k)*qsoil(i,j,1)
    co2flx_tsoil_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(tsoil(2:nx-1,2:ny-1,1)-tsoilmoy(1)))*nxnyinv ! co2flx_tsoil_moytp(k) + co2flx(i,j,k)*tsoil(i,j,1)
    co2flx_qsoil_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(qsoil(2:nx-1,2:ny-1,1)-qsoilmoy(1)))*nxnyinv ! co2flx_qsoil_moytp(k) + co2flx(i,j,k)*qsoil(i,j,1)

!IF ((k.eq.13).or.(k.eq.13+1)) THEN
!PRINT *,"umoy,wmoy,uwmoy,uwsousmoy"
!PRINT *,umoy(k),wmoy(k),uwmoy(k),uwsousmoy(k)
!PRINT *,"uscal"
!PRINT *,uscal(2:nx-1,2,k)
!PRINT *,"wscal"
!PRINT *,wscal(2:nx-1,2,k)
!ENDIF
    
!Moment order 3    

    u3moy(k)    =  SUM((uscal(2:nx-1,2:ny-1,k)-umoy(k))**3)*nxnyinv ! u3moy(k)        +uscal(i,j,k)*uscal(i,j,k)*uscal(i,j,k)

    v3moy(k)    = SUM((vscal(2:nx-1,2:ny-1,k)-vmoy(k))**3)*nxnyinv ! v3moy(k)        +vscal(i,j,k)*vscal(i,j,k)*vscal(i,j,k)

    w3moy(k)    = SUM((wscal(2:nx-1,2:ny-1,k)-wmoy(k))**3)*nxnyinv ! w3moy(k)        +wscal(i,j,k)*wscal(i,j,k)*wscal(i,j,k)

    pt3moy(k)    = SUM((pt(2:nx-1,2:ny-1,k)-ptmoy(k))**3)*nxnyinv ! pt3moy(k)        +pt(i,j,k)*pt(i,j,k)*pt(i,j,k)

    qv3moy(k)    = SUM((qv(2:nx-1,2:ny-1,k)-qvmoy(k))**3)*nxnyinv ! qv3moy(k)        +qv(i,j,k)*qv(i,j,k)*qv(i,j,k)

    pol3moy(k)    = SUM((pol(2:nx-1,2:ny-1,k)-polmoy(k))**3)*nxnyinv ! pol3moy(k)        +pol(i,j,k)*pol(i,j,k)*pol(i,j,k)
    
!Moment order 4    

    u4moy(k)    =  SUM((uscal(2:nx-1,2:ny-1,k)-umoy(k))**4)*nxnyinv ! u4moy(k)        +uscal(i,j,k)*uscal(i,j,k)*uscal(i,j,k)

    v4moy(k)    = SUM((vscal(2:nx-1,2:ny-1,k)-vmoy(k))**4)*nxnyinv ! v4moy(k)        +vscal(i,j,k)*vscal(i,j,k)*vscal(i,j,k)

    w4moy(k)    = SUM((wscal(2:nx-1,2:ny-1,k)-wmoy(k))**4)*nxnyinv ! w4moy(k)        +wscal(i,j,k)*wscal(i,j,k)*wscal(i,j,k)

    pt4moy(k)    = SUM((pt(2:nx-1,2:ny-1,k)-ptmoy(k))**4)*nxnyinv ! pt4moy(k)        +pt(i,j,k)*pt(i,j,k)*pt(i,j,k)

    qv4moy(k)    = SUM((qv(2:nx-1,2:ny-1,k)-qvmoy(k))**4)*nxnyinv ! qv4moy(k)        +qv(i,j,k)*qv(i,j,k)*qv(i,j,k)

    pol4moy(k)    = SUM((pol(2:nx-1,2:ny-1,k)-polmoy(k))**4)*nxnyinv ! pol4moy(k)        +pol(i,j,k)*pol(i,j,k)*pol(i,j,k)

     ENDDO 

      !print *,'u2moy',u2moy(1:7),umoy(1:7),nxnyinv

      k=1
      shflx_vent_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(SQRT(tmp_vent2(2:nx-1,2:ny-1,2))-ventmoy(2)))*nxnyinv
      shflx_w_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(wscal(2:nx-1,2:ny-1,2)-wmoy(2)))*nxnyinv
      shflx_pt_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(pt(2:nx-1,2:ny-1,2)-ptmoy(2)))*nxnyinv
      shflx_qv_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(qv(2:nx-1,2:ny-1,2)-qvmoy(2)))*nxnyinv
      shflx_pol_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(pol(2:nx-1,2:ny-1,2)-polmoy(2)))*nxnyinv
      shflx_TsC_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(TsC(2:nx-1,2:ny-1,2)-tsCmoy(2,1)))*nxnyinv

      latflx_vent_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(SQRT(tmp_vent2(2:nx-1,2:ny-1,2))-ventmoy(2)))*nxnyinv
      latflx_w_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(wscal(2:nx-1,2:ny-1,2)-wmoy(2)))*nxnyinv
      latflx_pt_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(pt(2:nx-1,2:ny-1,2)-ptmoy(2)))*nxnyinv
      latflx_qv_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(qv(2:nx-1,2:ny-1,2)-qvmoy(2)))*nxnyinv
      latflx_pol_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(pol(2:nx-1,2:ny-1,2)-polmoy(2)))*nxnyinv
      latflx_TsC_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(TsC(2:nx-1,2:ny-1,2)-tsCmoy(2,1)))*nxnyinv
  
      co2flx_vent_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(SQRT(tmp_vent2(2:nx-1,2:ny-1,2))-ventmoy(2)))*nxnyinv
      co2flx_w_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(wscal(2:nx-1,2:ny-1,2)-wmoy(2)))*nxnyinv
      co2flx_pt_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(pt(2:nx-1,2:ny-1,2)-ptmoy(2)))*nxnyinv
      co2flx_qv_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(qv(2:nx-1,2:ny-1,2)-qvmoy(2)))*nxnyinv
      co2flx_pol_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(pol(2:nx-1,2:ny-1,2)-polmoy(2)))*nxnyinv
      co2flx_TsC_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(TsC(2:nx-1,2:ny-1,2)-tsCmoy(2,1)))*nxnyinv

      TsC_vent_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,1)-TsCmoy(1,1))*(SQRT(tmp_vent2(2:nx-1,2:ny-1,2))-ventmoy(2)))*nxnyinv
      TsC_w_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,1)-TsCmoy(1,1))*(wscal(2:nx-1,2:ny-1,2)-wmoy(2)))*nxnyinv
      TsC_pt_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,1)-TsCmoy(1,1))*(pt(2:nx-1,2:ny-1,2)-ptmoy(2)))*nxnyinv
      TsC_qv_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,1)-TsCmoy(1,1))*(qv(2:nx-1,2:ny-1,2)-qvmoy(2)))*nxnyinv
      TsC_pol_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,1)-TsCmoy(1,1))*(pol(2:nx-1,2:ny-1,2)-polmoy(2)))*nxnyinv
      TsC_TsC_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,1)-TsCmoy(1,1))*(TsC(2:nx-1,2:ny-1,2)-TsCmoy(2,1)))*nxnyinv
      TsC_tsoil_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,1)-TsCmoy(1,1))*(tsoil(2:nx-1,2:ny-1,1)-tsoilmoy(1)))*nxnyinv
      TsC_qsoil_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,1)-TsCmoy(1,1))*(qsoil(2:nx-1,2:ny-1,1)-qsoilmoy(1)))*nxnyinv


      DO k=2,nz-1
      shflx_vent_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(SQRT(tmp_vent2(2:nx-1,2:ny-1,k))-ventmoy(k)))*nxnyinv
      shflx_w_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(wscal(2:nx-1,2:ny-1,k)-wmoy(k)))*nxnyinv
      shflx_pt_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(pt(2:nx-1,2:ny-1,k)-ptmoy(k)))*nxnyinv
      shflx_qv_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(qv(2:nx-1,2:ny-1,k)-qvmoy(k)))*nxnyinv
      shflx_pol_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(pol(2:nx-1,2:ny-1,k)-polmoy(k)))*nxnyinv
      shflx_TsC_moytp(k) = SUM((shflx(2:nx-1,2:ny-1,k)-shflxmoy(k,1))*(TsC(2:nx-1,2:ny-1,k)-tsCmoy(k,1)))*nxnyinv

      latflx_vent_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(SQRT(tmp_vent2(2:nx-1,2:ny-1,k))-ventmoy(k)))*nxnyinv
      latflx_w_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(wscal(2:nx-1,2:ny-1,k)-wmoy(k)))*nxnyinv
      latflx_pt_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(pt(2:nx-1,2:ny-1,k)-ptmoy(k)))*nxnyinv
      latflx_qv_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(qv(2:nx-1,2:ny-1,k)-qvmoy(k)))*nxnyinv
      latflx_pol_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(pol(2:nx-1,2:ny-1,k)-polmoy(k)))*nxnyinv
      latflx_TsC_moytp(k) = SUM((latflx(2:nx-1,2:ny-1,k)-latflxmoy(k,1))*(TsC(2:nx-1,2:ny-1,k)-tsCmoy(k,1)))*nxnyinv

      co2flx_vent_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(SQRT(tmp_vent2(2:nx-1,2:ny-1,k))-ventmoy(k)))*nxnyinv
      co2flx_w_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(wscal(2:nx-1,2:ny-1,k)-wmoy(k)))*nxnyinv
      co2flx_pt_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(pt(2:nx-1,2:ny-1,k)-ptmoy(k)))*nxnyinv
      co2flx_qv_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(qv(2:nx-1,2:ny-1,k)-qvmoy(k)))*nxnyinv
      co2flx_pol_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(pol(2:nx-1,2:ny-1,k)-polmoy(k)))*nxnyinv
      co2flx_TsC_moytp(k) = SUM((co2flx(2:nx-1,2:ny-1,k)-co2flxmoy(k,1))*(TsC(2:nx-1,2:ny-1,k)-tsCmoy(k,1)))*nxnyinv

      TsC_vent_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))*(SQRT(tmp_vent2(2:nx-1,2:ny-1,k))-ventmoy(k)))*nxnyinv
      TsC_w_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))*(wscal(2:nx-1,2:ny-1,k)-wmoy(k)))*nxnyinv
      TsC_pt_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))*(pt(2:nx-1,2:ny-1,k)-ptmoy(k)))*nxnyinv
      TsC_qv_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))*(qv(2:nx-1,2:ny-1,k)-qvmoy(k)))*nxnyinv
      TsC_pol_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))*(pol(2:nx-1,2:ny-1,k)-polmoy(k)))*nxnyinv
      TsC_TsC_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))*(TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1)))*nxnyinv
      TsC_tsoil_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))*(tsoil(2:nx-1,2:ny-1,1)-tsoilmoy(1)))*nxnyinv
      TsC_qsoil_moytp(k) = SUM((TsC(2:nx-1,2:ny-1,k)-TsCmoy(k,1))*(qsoil(2:nx-1,2:ny-1,1)-qsoilmoy(1)))*nxnyinv

      ENDDO
      
      CALL Quadrant(nx,ny,nz,uscal,wscal,umoy,wmoy,uwmoy,0.,&
	                    uwI,uwII,uwIII,uwIV,uwInb,uwIInb,uwIIInb,uwIVnb)
      CALL Quadrant(nx,ny,nz,pt,wscal,ptmoy,wmoy,wptmoy,0.,&
	                    wtI,wtII,wtIII,wtIV,wtInb,wtIInb,wtIIInb,wtIVnb)
      CALL Quadrant(nx,ny,nz,qv,wscal,qvmoy,wmoy,wqvmoy,0.,&
	                    wqI,wqII,wqIII,wqIV,wqInb,wqIInb,wqIIInb,wqIVnb)
      CALL Quadrant(nx,ny,nz,pol,wscal,polmoy,wmoy,wpolmoy,0.,&
	                    wcI,wcII,wcIII,wcIV,wcInb,wcIInb,wcIIInb,wcIVnb)

      CALL Quadrant(nx,ny,nz,uscal,wscal,umoy,wmoy,uwmoy,3.,&
	                    uwIm,uwIIm,uwIIIm,uwIVm,uwInbm,uwIInbm,uwIIInbm,uwIVnbm)
      CALL Quadrant(nx,ny,nz,pt,wscal,ptmoy,wmoy,wptmoy,3.,&
	                    wtIm,wtIIm,wtIIIm,wtIVm,wtInbm,wtIInbm,wtIIInbm,wtIVnbm)
      CALL Quadrant(nx,ny,nz,qv,wscal,qvmoy,wmoy,wqvmoy,3.,&
	                    wqIm,wqIIm,wqIIIm,wqIVm,wqInbm,wqIInbm,wqIIInbm,wqIVnbm)
      CALL Quadrant(nx,ny,nz,pol,wscal,polmoy,wmoy,wpolmoy,3.,&
	                    wcIm,wcIIm,wcIIIm,wcIVm,wcInbm,wcIInbm,wcIIInbm,wcIVnbm)

!-------------------------------------------------------------------------------
      DEALLOCATE(tmp_vent2)

      RETURN

    END

!*****************************************************************************
!
!*****************************************************************************

	SUBROUTINE Quadrant(nx,ny,nz,uscal,wscal,umoy,wmoy,uwmoy,coef,&
	                    uwI,uwII,uwIII,uwIV,uwInb,uwIInb,uwIIInb,uwIVnb)

	IMPLICIT none

	INTEGER nx,ny,nz

    REAL uscal(nx,ny,nz),wscal(nx,ny,nz)
    REAL umoy(nz),wmoy(nz),uwmoy(nz)
    REAL coef
    REAL uwI(nx,nz),uwII(nx,nz),uwIII(nx,nz),uwIV(nx,nz),uwInb(nx,nz),uwIInb(nx,nz),uwIIInb(nx,nz),uwIVnb(nx,nz)
    
    INTEGER i,j,k
    REAL nb_tot,uw_tot
    
    !--------------------------------------
        
    DO k=2,nz-1

        DO j=2,ny-1
        DO i=2,nx-1

          IF ( ((uscal(i,j,k)-umoy(k)).GE.0.).and.((wscal(i,j,k)-wmoy(k)).GE.0.).and.(abs((uscal(i,j,k)-umoy(k))*(wscal(i,j,k)-wmoy(k))).ge.coef*abs(uwmoy(k)))) THEN
             uwInb(i,k)=uwInb(i,k)+1
             uwI(i,k)=uwI(i,k)+(uscal(i,j,k)-umoy(k))*(wscal(i,j,k)-wmoy(k))
          ELSEIF (((uscal(i,j,k)-umoy(k)).LT.0.).and.((wscal(i,j,k)-wmoy(k)).GE.0.).and.(abs((uscal(i,j,k)-umoy(k))*(wscal(i,j,k)-wmoy(k))).ge.coef*abs(uwmoy(k)))) THEN
             uwIInb(i,k)=uwIInb(i,k)+1
             uwII(i,k)=uwII(i,k)+(uscal(i,j,k)-umoy(k))*(wscal(i,j,k)-wmoy(k))
          ELSEIF (((uscal(i,j,k)-umoy(k)).LT.0.).and.((wscal(i,j,k)-wmoy(k)).LT.0.).and.(abs((uscal(i,j,k)-umoy(k))*(wscal(i,j,k)-wmoy(k))).ge.coef*abs(uwmoy(k)))) THEN
             uwIIInb(i,k)=uwIIInb(i,k)+1
             uwIII(i,k)=uwIII(i,k)+(uscal(i,j,k)-umoy(k))*(wscal(i,j,k)-wmoy(k))
          ELSEIF (((uscal(i,j,k)-umoy(k)).GE.0.).and.((wscal(i,j,k)-wmoy(k)).LT.0.).and.(abs((uscal(i,j,k)-umoy(k))*(wscal(i,j,k)-wmoy(k))).ge.coef*abs(uwmoy(k)))) THEN
             uwIVnb(i,k)=uwIVnb(i,k)+1
             uwIV(i,k)=uwIV(i,k)+(uscal(i,j,k)-umoy(k))*(wscal(i,j,k)-wmoy(k))
          ENDIF
          
        ENDDO
        ENDDO
      
        nb_tot=SUM(uwInb(2:nx-1,k)+uwIInb(2:nx-1,k)+uwIIInb(2:nx-1,k)+uwIVnb(2:nx-1,k))
        uw_tot=SUM(abs(uwI(2:nx-1,k))+abs(uwII(2:nx-1,k))+abs(uwIII(2:nx-1,k))+abs(uwIV(2:nx-1,k)))
        
        IF (nb_tot.ne.0.) then
            DO i=2,nx-1
           ! uw_tot = 0 si toutes les fluctuations sont nulles a ce niveau (0/0)
           IF (uw_tot.ne.0.) THEN
           uwI(i,k)=abs(uwI(i,k))/uw_tot
           uwII(i,k)=abs(uwII(i,k))/uw_tot
           uwIII(i,k)=abs(uwIII(i,k))/uw_tot
           uwIV(i,k)=abs(uwIV(i,k))/uw_tot
           ELSE
           uwI(i,k)=0.
           uwII(i,k)=0.
           uwIII(i,k)=0.
           uwIV(i,k)=0.
           ENDIF
           
           uwInb(i,k)=uwInb(i,k)/nb_tot
           uwIInb(i,k)=uwIInb(i,k)/nb_tot
           uwIIInb(i,k)=uwIIInb(i,k)/nb_tot
           uwIVnb(i,k)=uwIVnb(i,k)/nb_tot
           ENDDO
           
        ELSE
           uwI(:,k)=0.
           uwII(:,k)=0.
           uwIII(:,k)=0.
           uwIV(:,k)=0.
           
           uwInb(:,k)=0.
           uwIInb(:,k)=0.
           uwIIInb(:,k)=0.
           uwIVnb(:,k)=0.
        ENDIF
      
    ENDDO
    
    RETURN

    END

!*****************************************************************************
!
!
!
!*****************************************************************************

	SUBROUTINE SOUSMAILLE_momentum(nx,ny,nz,u,v,w,uscal,vscal,wscal,j1,j2,j3,dx,dy,dz,&
	                      kmv,uwsous,vwsous,&
	                      tem1,tem2,tem3,tem4)

	IMPLICIT none

	INTEGER nx,ny,nz

    REAL uscal(nx,ny,nz),vscal(nx,ny,nz),wscal(nx,ny,nz),&
	             u(nx,ny,nz),v(nx,ny,nz),w(nx,ny,nz),&
	             j1(nx,ny,nz),j2(nx,ny,nz),j3(nx,ny,nz),&
				 kmv(nx,ny,nz),&
	             tem1(nx,ny,nz),tem2(nx,ny,nz),tem3(nx,ny,nz),tem4(nx,ny,nz)

    REAL uwsous(nx,ny,nz),vwsous(nx,ny,nz)

    REAL, allocatable ::  s11( :, :, :), s22( :, :, :), s33( :, :, :)	! 
      
    REAL, allocatable ::  s12( :, :, :), s13( :, :, :), s23( :, :, :)	! 

    REAL, allocatable ::  tau11( :, :, :), tau22( :, :, :), tau33( :, :, :)	! 
      
    REAL, allocatable ::  tau12( :, :, :), tau13( :, :, :), tau23( :, :, :)	! 

    REAL, allocatable ::  tau31( :, :, :), tau32( :, :, :)	! 

    REAL :: dx,dy,dz

	INTEGER :: onvf, istatus

	INTEGER :: i,j,k

!-------------------------------------------------------------------------------

    allocate(s11(nx,ny,nz),stat=istatus)
    allocate(s22(nx,ny,nz),stat=istatus)
    allocate(s33(nx,ny,nz),stat=istatus)
    allocate(s12(nx,ny,nz),stat=istatus)
    allocate(s13(nx,ny,nz),stat=istatus)
    allocate(s23(nx,ny,nz),stat=istatus)
    allocate(tau11(nx,ny,nz),stat=istatus)
    allocate(tau22(nx,ny,nz),stat=istatus)
    allocate(tau33(nx,ny,nz),stat=istatus)
    allocate(tau12(nx,ny,nz),stat=istatus)
    allocate(tau13(nx,ny,nz),stat=istatus)
    allocate(tau23(nx,ny,nz),stat=istatus)
    allocate(tau31(nx,ny,nz),stat=istatus)
    allocate(tau32(nx,ny,nz),stat=istatus)


    s11=0.
    s22=0.
    s33=0.
    s12=0.
    s13=0.
    s23=0.
    tau11=0.
    tau22=0.
    tau33=0.
    tau12=0.
    tau13=0.
    tau23=0.
    tau31=0.
    tau32=0.

! composante suivant x du rotationnel ROTX=(dw/dy - dv/dz)
! S23=(dv/dz + dw/dy)

    onvf=1
    tem2=wscal*j3
    CALL dify(tem2, onvf, nx,ny,nz,1,nx,2,ny,1,nz, dy, tem1) !d(j3*w)/dy au point v

	DO k=1,nz-1
	DO j=2,ny
	DO i=1,nx
	 tem2(i,j,k) = (0.5*(w(i,j,k+1)+w(i,j-1,k+1))*j2(i,j,k+1)-&
	                0.5*(w(i,j,k)+w(i,j-1,k))*j2(i,j,k))/dz !d(j2*w)/dz au point v
	ENDDO
	ENDDO
	ENDDO
        tem1=tem1+tem2
 	CALL avgy (tem1,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,tem3)
	
	tem1 = tem3/ABS(j3) ! dw/dy au point scalaire
	
    onvf=1
   
    CALL difz(vscal, onvf, nx,ny,nz,1,nx,1,ny,2,nz, dz, tem2) !d(v)/dz au point w

	CALL avgz (tem2,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,tem3) !d(v)/dz au point scalaire

	tem2 = tem3/ABS(j3) ! dv/dz au point scalaire
	
	s23 = tem1 + tem2

	tem1 = 0.
	tem2 = 0.
	tem3 = 0.
	tem4 = 0.

! composante suivant y du rotationnel ROTY=(du/dz - dw/dx)
! S13=(du/dz + dw/dx)


    onvf=1
   
    CALL difz(uscal, onvf, nx,ny,nz,1,nx,1,ny,2,nz, dz, tem1) !d(u)/dz au point w

	CALL avgz (tem1,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,tem2) !d(u)/dz au point scalaire

	tem1 = tem2/ABS(j3) ! du/dz au point scalaire
	
    onvf=1
    tem3=wscal*j3
    CALL difx(tem3, onvf, nx,ny,nz,2,nx,1,ny,1,nz, dx, tem2) !d(j3*w)/dx au point u

	DO k=1,nz-1
	DO j=1,ny
	DO i=2,nx
	 tem3(i,j,k) = (0.5*(w(i,j,k+1)+w(i-1,j,k+1))*j1(i,j,k+1)-&
	                0.5*(w(i,j,k)+w(i-1,j,k))*j1(i,j,k))/dz !d(j1*w)/dz au point u
	ENDDO
	ENDDO
	ENDDO
    tem2=tem2+tem3
    CALL avgx (tem2,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,tem4)
	
	tem2 = tem4/ABS(j3) ! dw/dx au point scalaire
	
	s13 = tem1 + tem2

	tem1 = 0.
	tem2 = 0.
	tem3 = 0.
	tem4 = 0.

! composante suivant z du rotationnel ROTZ=(dv/dx - du/dy)
! S12=(du/dy + dv/dx)

    onvf=1
    tem3=vscal*j3
    CALL difx(tem3, onvf, nx,ny,nz,2,nx,1,ny,1,nz, dx, tem2) !d(j3*v)/dx au point u

    CALL avgx (tem2,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,tem1)!d(j3*v)/dx au point scalaire
	
	DO k=1,nz-1
	DO j=1,ny
	DO i=1,nx
	 tem2(i,j,k) = 0.5*(j1(i,j,k)+j1(i,j,k+1)) !j1 au point u
	ENDDO
	ENDDO
	ENDDO

    CALL avgx (tem2,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,tem3)!j1 au point scalaire
	
    onvf=1
    tem4=tem3*vscal
    CALL difz(tem4, onvf, nx,ny,nz,1,nx,1,ny,2,nz, dz, tem2) !d(j1*v)/dz au point w

	CALL avgz (tem2,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,tem3) !d(j1*v)/dz au point scalaire

	tem1 = (tem1+tem3)/ABS(j3) ! dv/dx au point scalaire
	
    onvf=1
    tem3=uscal*j3
    CALL dify(tem3, onvf, nx,ny,nz,1,nx,2,ny,1,nz, dy, tem2) !d(j3*u)/dy au point v

 	CALL avgy (tem2,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,tem3)!d(j3*u)/dy au point scalaire
	
	DO k=1,nz-1
	DO j=1,ny
	DO i=1,nx
	 tem2(i,j,k) = 0.5*(j2(i,j,k)+j2(i,j,k+1)) !j2 au point v
	ENDDO
	ENDDO
	ENDDO

 	CALL avgy (tem2,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,tem4)!j2 au point scalaire
	
    onvf=1
    tem4=tem4*uscal
    CALL difz(tem4, onvf, nx,ny,nz,1,nx,1,ny,2,nz, dz, tem2) !d(j2*u)/dz au point w

	CALL avgz (tem2,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,tem4) !d(j2*u)/dz au point scalaire

	tem2 = (tem3+tem4)/ABS(j3) ! du/dy au point scalaire
	
	s12 = tem1 + tem2

	tem1 = 0.
	tem2 = 0.
	tem3 = 0.
	tem4 = 0.

! du/dx
! S11 = (du/dx + du/dx)

    onvf=1
    tem2=uscal*j3
    CALL difx(tem2, onvf, nx,ny,nz,2,nx,1,ny,1,nz, dx, tem1) !d(j3*u)/dx au point u

	DO k=2,nz-1
	DO j=1,ny
	DO i=1,nx
	 tem2(i,j,k) = (0.5*(u(i,j,k+1)+u(i,j,k))*j1(i,j,k+1)-&
	                0.5*(u(i,j,k)+u(i,j,k-1))*j1(i,j,k))/dz !d(j1*u)/dz au point u
	ENDDO
	ENDDO
	ENDDO
    tem4=tem1+tem2
    CALL avgx (tem4,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,tem3)
	
	tem1 = tem3/ABS(j3) ! du/dx au point scalaire
	
	s11 = tem1 + tem1

	tem1 = 0.
	tem2 = 0.
	tem3 = 0.
	tem4 = 0.

! dv/dy
! S22 = (dv/dy + dv/dy)


    onvf=1
    tem2=vscal*j3
    CALL dify(tem2, onvf, nx,ny,nz,1,nx,2,ny,1,nz, dy, tem1) !d(j3*v)/dy au point v

	DO k=2,nz-1
	DO j=1,ny
	DO i=1,nx
	 tem2(i,j,k) = (0.5*(v(i,j,k+1)+v(i,j,k))*j2(i,j,k+1)-&
	                0.5*(v(i,j,k)+v(i,j,k-1))*j2(i,j,k))/dz !d(j2*v)/dz au point v
	ENDDO
	ENDDO
	ENDDO
        tem1=tem1+tem2
 	CALL avgy (tem1,0,nx,ny,nz,1,nx-1,1,ny-1,2,nz-1,tem3)!d(j2*v)/dz au point scalaire
	
	tem1 = tem3/ABS(j3) ! dv/dy au point scalaire
	
	s22 = tem1 + tem1

	tem1 = 0.
	tem2 = 0.
	tem3 = 0.
	tem4 = 0.

! dw/dz
! S33 = (dw/dz + dw/dz)
	
	DO k=2,nz-1
	DO j=1,ny
	DO i=1,nx
	 tem2(i,j,k) = (w(i,j,k+1)-w(i,j,k))/dz !d(w)/dz au point scalaire
	ENDDO
	ENDDO
	ENDDO

	tem1 = tem2/ABS(j3) ! dw/dz au point scalaire
	
	s33 = tem1 + tem1
	
    uwsous = -kmv*s13
    vwsous = -kmv*s23

    deallocate(s11)
    deallocate(s22)
    deallocate(s33)
    deallocate(s12)
    deallocate(s13)
    deallocate(s23)
    deallocate(tau11)
    deallocate(tau22)
    deallocate(tau33)
    deallocate(tau12)
    deallocate(tau13)
    deallocate(tau23)
    deallocate(tau31)
    deallocate(tau32)

      RETURN

      END

!*****************************************************************************
!
!
!
!*****************************************************************************

	SUBROUTINE SOUSMAILLE_scalaire(nx,ny,nz,c,j1,j2,j3,dx,dy,dz,&
	                      kmv,rprntl,tauc3,&
	                      tem1,tem2,tem3,tem4)

	IMPLICIT none

	INTEGER nx,ny,nz

    REAL c(nx,ny,nz),&
	             j1(nx,ny,nz),j2(nx,ny,nz),j3(nx,ny,nz),&
				 kmv(nx,ny,nz),rprntl(nx,ny,nz),&
	             tem1(nx,ny,nz),tem2(nx,ny,nz),tem3(nx,ny,nz),tem4(nx,ny,nz)

    REAL tauc3(nx,ny,nz)

    REAL :: dx,dy,dz

	INTEGER :: onvf, istatus

	INTEGER :: i,j,k

! calcul de dc/dz

	tem1 = 0.
	tem2 = 0.
	tem3 = 0.
	tem4 = 0.

    onvf=1

	tem4=c
  
    CALL difz(tem4, onvf, nx,ny,nz,1,nx,1,ny,2,nz, dz, tem1) !d(c)/dz au point w

	CALL avgz (tem1,0,nx,ny,nz,1,nx-1,1,ny-1,1,nz-1,tem2) !d(c)/dz au point scalaire

	tauc3 = -kmv*rprntl*tem2/ABS(j3) ! dc/dz au point scalaire

    RETURN

    END

!*****************************************************************************
!
!
!
!*****************************************************************************

	SUBROUTINE max_gradient(nx,ny,nz,c,j3,dx,dy,dz,&
	                      max_cgrad,&
	                      tem1,tem2,tem3,tem4)

	IMPLICIT none

	INTEGER nx,ny,nz

    REAL c(nz),&
	             j3(nx,ny,nz),&
	             tem1(nx,ny,nz),tem2(nx,ny,nz),tem3(nx,ny,nz),tem4(nx,ny,nz)

    REAL max_cgrad

    REAL :: dx,dy,dz

	INTEGER :: onvf, istatus

	INTEGER :: i,j,k

! calcul de dc/dz

	tem1 = 0.
	tem2 = 0.
	tem3 = 0.
	tem4 = 0.

    onvf=1

	tem4(1,1,:)=c(:)
  
    CALL difz(tem4, onvf, nx,ny,nz,1,nx,1,ny,2,nz, dz, tem1) !d(c)/dz au point w

	CALL avgz (tem1,0,nx,ny,nz,1,nx,1,ny,1,nz-1,tem2) !d(c)/dz au point scalaire

	k = MAXLOC(ABS(tem2(1,1,INT(nz/2.):nz-1))/ABS(j3(1,1,INT(nz/2.):nz-1)),1) ! dc/dz au point scalaire

	max_cgrad = tem2(1,1,INT(nz/2.)+k-1)/ABS(j3(1,1,INT(nz/2.)+k-1)) ! dc/dz au point scalaire


    RETURN

    END

    !*****************************************************************************
!
!
!
!*****************************************************************************

	SUBROUTINE vert_gradient(nx,ny,nz,c,j3,dx,dy,dz,&
	                      cgrad,&
	                      tem1,tem2,tem3,tem4)

	IMPLICIT none

	INTEGER nx,ny,nz

    REAL c(nz),cgrad(nz),&
	             j3(nx,ny,nz),&
	             tem1(nx,ny,nz),tem2(nx,ny,nz),tem3(nx,ny,nz),tem4(nx,ny,nz)

    REAL :: dx,dy,dz

	INTEGER :: onvf, istatus

	INTEGER :: i,j,k

! calcul de dc/dz

	tem1 = 0.
	tem2 = 0.
	tem3 = 0.
	tem4 = 0.

    onvf=1

	tem4(1,1,:)=c(:)
  
    CALL difz(tem4, onvf, nx,ny,nz,1,nx,1,ny,2,nz, dz, tem1) !d(c)/dz au point w

	CALL avgz (tem1,0,nx,ny,nz,1,nx,1,ny,1,nz-1,tem2) !d(c)/dz au point scalaire

	cgrad(:) = tem2(1,1,:)/j3(1,1,:) ! dc/dz au point scalaire

    RETURN

    END
    
!*****************************************************************************
!
!
!
!*****************************************************************************

	SUBROUTINE SPECTRE_2D(nx,ny,nz,var,spectre1D) 

	IMPLICIT none

	INTEGER nx,ny,nz

    REAL*8 var(NX,NY,NZ)

	INTEGER :: i,j,k,pp

	INTEGER IFAIL
	REAL*8 XX(NX-1,NY-1)
	CHARACTER*1 INIT

	REAL*8 SPECTRE2D(NX-1,NY-1),SPECTRE1D((NX-1)/2,NZ)

!-----------------------------------------------------------------------
!
!    WORK
!
!-----------------------------------------------------------------------

 DO k=2,NZ-1

	IFAIL=0

	DO j=1,NY-1
	DO i=1,NX-1
	   XX(i,j) = VAR(i,j,k)
	ENDDO
	ENDDO

!    OPEN(1,file='sortie.dat',form='formatted', STATUS = 'unknown')
!	DO j=1,NY
!	DO i=1,NX
!	   WRITE(1,*)XX(i,j)
!	ENDDO
!	ENDDO
!	CLOSE(1)
	

	DO j=1,NY-1
!	CALL c06eaf(XX(:,j),NX-1,ifail)
	ENDDO
	IFAIL=0
	DO i=1,NX-1
!	CALL c06eaf(XX(i,:),NY-1,ifail)
	ENDDO

	DO j=1,(NY-1)/2
	DO i=1,(NX-1)/2

	   SPECTRE2D(i,j) = (NX-1)*(NY-1)*(XX(i,j)**2 + XX(NX-1-i,NY-1-j)**2)

	ENDDO
	ENDDO

	DO i=1,(NX-1)/2

	   SPECTRE1D(i,k) = 0.
	   DO j=1,(NY-1)/2
	      SPECTRE1D(i,k) = SPECTRE1D(i,k) + SPECTRE2D(i,j)
	   ENDDO
       SPECTRE1D(i,k) = SPECTRE1D(i,k)/((NY-1)/2)
	  
	ENDDO

  ENDDO !k

    RETURN

    END

!***********************************************************************
!
!                                                 -- avgx
!
!***********************************************************************


      SUBROUTINE avgx ( a, onvf, nx, ny, nz, ibgn, iend, jbgn, jend,&

                     kbgn, kend, aavg)


!  -- PURPOSE:

!  -- Perform a spatial average operation on array (a) in the x direction.
!  -- The average for the two input values is defined at the midpoint

!  -- between the two values.

!  -- If the averaged variable aavg is on the grid volume face, onvf =1

!  -- otherwise, onvf = 0


!  -- AUTHOR: Ming Xue

!  -- 10/10/91


!  -- MODIFICATION HISTORY:


!  -- INPUT:

!  --   nx       First dimension of arrays a and aavg

!  --   ny       Second dimension of arrays a and aavg

!  --   nz       Third dimension of arrays a and aavg

!  --   a        Input array

!  --   onvf     Integer grid point indicator

!  --            If the averaged variable aavg is on the grid volume face,
!  --            onvf =1; otherwise, onvf = 0

!  --   ibgn     i-index where multiplication begins.

!  --   iend     i-index where multiplication ends.

!  --   jbgn     j-index where multiplication begins.

!  --   jend     j-index where multiplication ends.

!  --   kbgn     k-index where multiplication begins.

!  --   kend     k-index where multiplication ends.

!  -- OUTPUT:

!  --   aavg     Result of average operation on array (a) in the x direction


!  -- Variable Declarations.


      IMPLICIT NONE


      INTEGER nx, ny, nz	! Number of grid points in 3 directions


      REAL a( nx, ny, nz)	! Input array

      INTEGER onvf


      INTEGER ibgn, iend, jbgn, jend, kbgn, kend


      REAL aavg( nx, ny, nz)	! Averaged array


!  -- Misc. local variables:


      INTEGER i, j, k, iright, ileft


!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!                                                 -- avgx.1
!
!--------------------------------------- Beginning of executable code...


      IF ( onvf .EQ. 1 ) THEN


        iright = 0

        ileft = - 1


      ELSE


        iright = 1

        ileft = 0


      END IF


      DO 1000 k = kbgn, kend

      DO 1000 j = jbgn, jend

      DO 1000 i = ibgn, iend


        aavg( i, j, k) = ( a( i + iright, j, k) + a( i + ileft, j, k))&

                      * 0.5


 1000 CONTINUE


      RETURN

      END


!***********************************************************************
!
!                                                 -- avgy
!
!***********************************************************************


      SUBROUTINE avgy ( a, onvf, nx, ny, nz, ibgn, iend, jbgn, jend,&

                     kbgn, kend, aavg)


!  -- PURPOSE:

!  -- Perform a spatial average operation on array a in the y direction.

!  -- The average for the two input values is defined at the midpoint

!  -- between the two values.

!  -- If the averaged variable aavg is on the grid volume face, onvf =1

!  -- otherwise, onvf = 0


!  -- AUTHOR: Ming Xue

!  -- 10/10/91


!  -- MODIFICATION HISTORY:


!  -- INPUT:

!  --   nx       First dimension of arrays a and aavg

!  --   ny       Second dimension of arrays a and aavg

!  --   nz       Third dimension of arrays a and aavg

!  --   a        Input array

!  --   onvf     Integer grid point indicator

!  --            If the averaged variable aavg is on the grid volume face,
!  --            onvf =1; otherwise, onvf = 0

!  --   ibgn     i-index where multiplication begins.

!  --   iend     i-index where multiplication ends.

!  --   jbgn     j-index where multiplication begins.

!  --   jend     j-index where multiplication ends.

!  --   kbgn     k-index where multiplication begins.

!  --   kend     k-index where multiplication ends.

!  -- OUTPUT:

!  --   aavg     Result of average operation on array (a) in the y direction


!  -- Variable Declarations.


      IMPLICIT NONE


      INTEGER nx, ny, nz	! Number of grid points in 3 directions


      REAL a( nx, ny, nz)	! Input array

      INTEGER onvf


      INTEGER ibgn, iend, jbgn, jend, kbgn, kend


      REAL aavg( nx, ny, nz)	! Average array


!  -- Misc. local variables:


      INTEGER i, j, k, jright, jleft


!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!                                                 -- avgy.1
!
!--------------------------------------- Beginning of executable code...


      IF ( onvf .EQ. 1 ) THEN


        jright = 0

        jleft = - 1


      ELSE


        jright = 1

        jleft = 0


      END IF


      DO 1000 k = kbgn, kend

      DO 1000 i = ibgn, iend

      DO 1000 j = jbgn, jend


        aavg( i, j, k) = ( a( i, j + jright, k) + a( i, j + jleft, k))&

                      * 0.5


 1000 CONTINUE


      RETURN

      END


!***********************************************************************
!
!                                                 -- avgz
!
!***********************************************************************


      SUBROUTINE avgz ( a, onvf, nx, ny, nz, ibgn, iend, jbgn, jend,&

                     kbgn, kend, aavg)


!  -- PURPOSE:

!  -- Perform a spatial average operation on array (a) in the z direction.

!  -- The average of the two input values is defined at the midpoint

!  -- between the two values.

!  -- If the averaged variable aavg is on the grid volume face, onvf =1

!  -- otherwise, onvf = 0


!  -- AUTHOR: Ming Xue

!  -- 10/10/91


!  -- MODIFICATION HISTORY:


!  -- INPUT:

!  --   nx       First dimension of arrays a and aavg

!  --   ny       Second dimension of arrays a and aavg

!  --   nz       Third dimension of arrays a and aavg

!  --   a        Input array

!  --   onvf     Integer grid point indicator

!  --            If the averaged variable aavg is on the grid volume face,
!  --            onvf =1; otherwise, onvf = 0

!  --   ibgn     i-index where multiplication begins.

!  --   iend     i-index where multiplication ends.

!  --   jbgn     j-index where multiplication begins.

!  --   jend     j-index where multiplication ends.

!  --   kbgn     k-index where multiplication begins.

!  --   kend     k-index where multiplication ends.

!  -- OUTPUT:

!  --   aavg     Result of average operation on array (a) in the z direction


!  -- Variable Declarations.


      IMPLICIT NONE


      INTEGER nx, ny, nz	! Number of grid points in 3 directions


      REAL a( nx, ny, nz)	! Input array

      INTEGER onvf


      INTEGER ibgn, iend, jbgn, jend, kbgn, kend


      REAL aavg( nx, ny, nz)	! Average array


!  -- Misc. local variables:


      INTEGER i, j, k, kup, kdown


!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!                                                 -- avgz.1
!
!--------------------------------------- Beginning of executable code...


      IF ( onvf .EQ. 1 ) THEN


        kup = 0

        kdown = - 1


      ELSE


        kup = 1

        kdown = 0


      END IF


      DO 1000 k = kbgn, kend

      DO 1000 j = jbgn, jend

      DO 1000 i = ibgn, iend


        aavg( i, j, k) = ( a( i, j, k + kup) + a( i, j, k + kdown))&

                      * 0.5


 1000 CONTINUE


      RETURN

      END

!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE DIFX                       ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE difx(a, onvf, nx,ny,nz,                                      &
           ibgn,iend,jbgn,jend,kbgn,kend, dx, adifx)

!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Perform a finite difference operation on an array (a) in the x
!  direction: adifx = d( a ) / dx. The output variable is defined at
!  the midpoint between the two points whose values are differenced
!  (i.e., the output and input arrays are staggered). The output
!  variable adifx is defined on the grid volume face when onvf =1;
!  otherwise, onvf = 0.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  10/10/91
!
!  MODIFICATION HISTORY:
!
!  5/05/92 (M. Xue)
!  Added full documentation.
!
!  6/01/2 (K. Brewster)
!  Further facelift.
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    a        Input array
!
!    onvf     Integer grid point indicator
!             If the averaged variable aavg is on the grid volume
!             face, onvf =1; otherwise, onvf = 0
!
!    nx       First dimension of arrays a and adifx
!    ny       Second dimension of arrays a and adifx
!    nz       Third dimension of arrays a and adfix
!
!    ibgn     i-index where multiplication begins.
!    iend     i-index where multiplication ends.
!    jbgn     j-index where multiplication begins.
!    jend     j-index where multiplication ends.
!    kbgn     k-index where multiplication begins.
!    kend     k-index where multiplication ends.
!
!    dx       Grid spacing in x direction (m)
!
!  OUTPUT:
!
!    adifx    Differenced array del(a)/delx
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx, ny, nz        ! Number of grid points in 3 directions

  REAL :: a    (nx,ny,nz)      ! Input array
  INTEGER :: onvf              ! Integer grid point indicator

  INTEGER :: ibgn,iend,jbgn,jend,kbgn,kend
                                ! Integer indicator of multiplication
  REAL :: dx                   ! Grid spacing in x direction (m)
  REAL :: adifx(nx,ny,nz)      ! Differenced array del(a)/delx
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i,j,k,iright,ileft
  REAL :: dxinv
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  IF ( onvf == 1) THEN

    iright = 0
    ileft = -1

  ELSE

    iright = 1
    ileft = 0

  END IF

  dxinv = 1.0/dx

  DO k=kbgn,kend
    DO j=jbgn,jend
      DO i=ibgn,iend

        adifx(i,j,k)=(a(i+iright,j,k)-a(i+ileft ,j,k))*dxinv

      END DO
    END DO
  END DO

  RETURN
END SUBROUTINE difx
!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE DIFY                       ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE dify(a, onvf, nx,ny,nz,                                      &
           ibgn,iend,jbgn,jend,kbgn,kend, dy, adify)

!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Perform a finite difference operation on an array (a) in the y
!  direction: adify = d( a ) / dy. The output variable is defined at
!  the midpoint between the two points whose values are differenced
!  (i.e., the output and input arrays are staggered). The output
!  variable adifx is defined on the grid volume face when onvf =1;
!  otherwise, onvf = 0.

!  direction. adify = d( a ) / dy. The output variable is defined at
!  the midpoint between the two points whose values are differenced.
!  The output variable adify is defined on the grid volume face when
!  onvf =1; otherwise, onvf = 0.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  10/10/91
!
!  MODIFICATION HISTORY:
!
!  5/05/92 (M. Xue)
!  Added full documentation.
!
!  6/01/2 (K. Brewster)
!  Further facelift.
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    a        Input array
!
!    onvf     Integer grid point indicator
!             If the averaged variable aavg is on the grid volume
!             face, onvf =1; otherwise, onvf = 0
!
!    nx       First dimension of arrays a and adify
!    ny       Second dimension of arrays a and adify
!    nz       Third dimension of arrays a and adify
!
!    ibgn     i-index where multiplication begins.
!    iend     i-index where multiplication ends.
!    jbgn     j-index where multiplication begins.
!    jend     j-index where multiplication ends.
!    kbgn     k-index where multiplication begins.
!    kend     k-index where multiplication ends.
!
!    dy       Grid spacing in y direction (m)
!
!  OUTPUT:
!
!    adify    Differenced array del(a)/dely
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx, ny, nz        ! Number of grid points in 3 directions

  REAL :: a   (nx,ny,nz)       ! Input array
  INTEGER :: onvf              ! Integer grid point indicator

  INTEGER :: ibgn,iend,jbgn,jend,kbgn,kend
                                ! Integer indicator of multiplication
  REAL :: dy                   ! Grid spacing in y direction (m)
  REAL :: adify(nx,ny,nz)      ! Differenced array del(a)/dely
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i,j,k,jright,jleft
  REAL :: dyinv
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  IF ( onvf == 1) THEN

    jright = 0
    jleft = -1

  ELSE

    jright = 1
    jleft = 0

  END IF

  dyinv = 1.0/dy

  DO k=kbgn,kend
    DO i=ibgn,iend
      DO j=jbgn,jend

        adify(i,j,k)=(a(i,j+jright,k)-a(i,j+jleft,k))*dyinv

      END DO
    END DO
  END DO

  RETURN
END SUBROUTINE dify
!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE DIFZ                       ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE difz(a, onvf, nx,ny,nz,                                      &
           ibgn,iend,jbgn,jend,kbgn,kend, dz, adifz)

!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Perform a finite difference operation on an array (a) in the z
!  direction: adifz = d( a ) / dz. The output variable is defined at
!  the midpoint between the two points whose values are differenced
!  (i.e., the output and input arrays are staggered). The output
!  variable adifx is defined on the grid volume face when onvf =1;
!  otherwise, onvf = 0.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  10/10/91
!
!  MODIFICATION HISTORY:
!
!  5/05/92 (M. Xue)
!  Added full documentation.
!
!  6/01/2 (K. Brewster)
!  Further facelift.
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    a        Input array
!
!    nx       First dimension of arrays a and adifz
!    ny       Second dimension of arrays a and adifz
!    nz       Third dimension of arrays a and adifz
!
!    onvf     Integer grid point indicator
!             If the averaged variable aavg is on the grid volume
!             face, onvf =1; otherwise, onvf = 0
!
!    ibgn     i-index where multiplication begins.
!    iend     i-index where multiplication ends.
!    jbgn     j-index where multiplication begins.
!    jend     j-index where multiplication ends.
!    kbgn     k-index where multiplication begins.
!    kend     k-index where multiplication ends.
!
!    dz       Grid spacing in z direction (m)
!
!  OUTPUT:
!
!    adifz    Differenced array del(a)/delz
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx, ny, nz        ! Number of grid points in 3 directions

  REAL :: a    (nx,ny,nz)      ! Input array
  INTEGER :: onvf              ! Integer grid point indicator

  INTEGER :: ibgn,iend,jbgn,jend,kbgn,kend
                                ! Integer indicator of multiplication
  REAL :: dz                   ! Grid spacing in z direction (m)
  REAL :: adifz(nx,ny,nz)      ! Differenced array del(a)/delz
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i,j,k,kup,kdown
  REAL :: dzinv
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  IF ( onvf == 1) THEN

    kup = 0
    kdown = -1

  ELSE

    kup = 1
    kdown = 0

  END IF

  dzinv = 1.0/dz

  DO k=kbgn,kend
    DO j=jbgn,jend
      DO i=ibgn,iend

        adifz(i,j,k)=(a(i ,j,k+kup)-a(i ,j,k+kdown ))*dzinv

      END DO
    END DO
  END DO

  RETURN
END SUBROUTINE difz

!***********************************************************************
!
!                                                 -- init0
!
!***********************************************************************


      SUBROUTINE init0 ( nz, up, vp, wp, ptprtp, pprtp)


!  -- PURPOSE:

!  -- Initializes variable arrays with zeros (0).


!  -- AUTHOR: Thibauld PEnelon

!  -- 12/07/99.


!  -- MODIFICATION HISTORY:



!  -- INPUT:

!  --   nz       Number of grid points in the vertical

!  -- OUTPUT:

!  --   up        x-component of velocity  (m/s).

!  --   vp        y-component of velocity  (m/s).

!  --   wp        z-component of velocity  (m/s).

!  --   ptprtp    Perturbation potential temperature  (K)

!  --   pprtp     Perturbation pressure  (Pascal)



!  -- Variable Declarations.


      IMPLICIT NONE



      INTEGER nz	! The number of grid points in 3 directions


      REAL up(nz)	! Total u-velocity (m/s)

      REAL vp(nz)	! Total v-velocity (m/s)

      REAL wp(nz)	! Total w-velocity (m/s)

      REAL ptprtp(nz)	! Perturbation potential temperature (K)

      REAL pprtp(nz)	! Perturbation pressure (Pascal)



!  -- Misc. local variables:


      INTEGER i, j, k


!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!                                                 -- init0.1
!
!--------------------------------------- Beginning of executable code...


      DO 1000 k = 1, nz

        up(k) = 0.0

        vp(k) = 0.0

        wp(k) = 0.0

        ptprtp(k) = 0.0

        pprtp(k) = 0.0


 1000 CONTINUE


      RETURN

      END



!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE DTAREAD                    ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE dtaread(nx,ny,nz,nzsoil,nstyps,                              &
           hinfmt, nchanl,grdbasfn,lengbf,datafn,lendtf, time,          &
           x,y,z,zp,zpsoil, uprt ,vprt ,wprt ,ptprt, pprt ,             &
!---------------------------------------------------------------------------
!
! MODIF SYLVAIN
!
!---------------------------------------------------------------------------
           qvprt, polprt,qc, qr, qi, qs, qh, pol, tke, kmh,kmv,                     &
           ubar, vbar, wbar, ptbar, pbar, rhobar, qvbar,polbar,                &
           soiltyp,stypfrct,vegtyp,lai,roufns,veg,                      &
           tsoil,qsoil,wetcanp,snowdpth,                                &
           raing,rainc,prcrate,                                         &
           radfrc,radsw,rnflx,radswnet,radlwin,                         &
           usflx,vsflx,ptsflx,qvsflx,polsflx,pol_source,                     &
		   pol_sed,pol_imp,pol_surf,polsflx_3d,&
		   dudt,dvdt,dwdt,dpdt,dtdt,dqdt,dcdt,&
           n_veg_layer,n_species_max,&
!---------------------------------------------------------------------------
!
! Fin modif
!
!---------------------------------------------------------------------------
           ireturn, tem1, tem2, tem3)

!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Coordinate the reading of history data of various formats.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!    2/19/1992.
!
!  MODIFICATION HISTORY:
!
!  10/06/1992  (K. Brewster)
!  Added ENTRY SETGBRD to allow the reading of
!  more than one grid-base file in a program.
!
!  4/23/93 (M. Xue)
!  New data format.
!
!  3/30/94 (M.Xue)
!  GrADS data format and surface fields.
!
!  12/01/95 (Yuhe Liu)
!  Fixed a bug in netread call for dumping grid and base data file.
!  The file name was previously given to datafn, instead of grdbasfn.
!
!  12/01/95 (Yuhe Liu)
!  Changed the order of reading grid and base file and history files.
!  Previously the code read history file first and then checked if
!  need to read the grid and base file. In order to cooperate with
!  GRIB data format which no longer contains perturbation variables,
!  the base fields have to ready so that the perturbation fields can
!  be derived from total fields substracting the base fields.
!
!  12/07/95 (Yuhe Liu)
!  Added a new data dumping format, GRIB. The parameter definitions
!  is mostly in consistance with NMC standard, despite those
!  variables which are not in the WMO and NMC's tables (Table 2)
!
!  01/22/1996 (Yuhe Liu)
!  Changed the ARPS history dumpings to dump the total values of
!  ARPS variables, instead of the perturbated values.
!
!  12/09/1998 (Donghai Wang)
!  Added the snow cover.
!
!  05/15/2002 (J. Brotzge)
!  Added to allow for multiple soil schemes.  
!
!  ***NOTE: Only modified for Bin, HDF, and GRADS, as of 05/15/2002.****
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    nx,ny,nz The dimension of data arrays
!    nzsoil   The dimension of data arrays
!
!    hinfmt   The format of the history data dump
!             =1, machine dependent unformatted binary dump,
!             =2, formatted ascii dump,
!             =3, NCSA HDF file format.
!             =4, machine dependent packed unformatted binary dump
!
!    nchanl   FORTRAN I/O channel number for history data output.
!
!    grdbasfn Name of the grid/base state array file
!    lengbf   Length of the grid/base state data file name string
!    datafn   Name of the other time dependent data file
!    lendtf   Length of the data file name string
!
!  DATA ARRAYS READ IN:
!
!    x        x coordinate of grid points in physical/comp. space (m)
!    y        y coordinate of grid points in physical/comp. space (m)
!    z        z coordinate of grid points in computational space (m)
!    zp       z coordinate of grid points in physical space (m)
!    zpsoil   z coordinate of grid points in the soil (m)
!
!    uprt     x component of perturbation velocity (m/s)
!    vprt     y component of perturbation velocity (m/s)
!    wprt     vertical component of perturbation velocity
!             in Cartesian coordinates (m/s).
!
!    ptprt    perturbation potential temperature (K)
!    pprt     perturbation pressure (Pascal)
!    qvprt    perturbation water vapor mixing ratio (kg/kg)
!    polprt   perturbation pollen concentration (grain/m**3)
!
!    qc       Cloud water mixing ratio (kg/kg)
!    qr       Rainwater mixing ratio (kg/kg)
!    qi       Cloud ice mixing ratio (kg/kg)
!    qs       Snow mixing ratio (kg/kg)
!    qh       Hail mixing ratio (kg/kg)
!    pol      Pollen concentration (grain/m**3)
!    tke      Turbulent Kinetic Energy ((m/s)**2)
!
!    kmh      Horizontal turb. mixing coef. for momentum ( m**2/s )
!    kmv      Vertical turb. mixing coef. for momentum ( m**2/s )
!
!    ubar     Base state x velocity component (m/s)
!    vbar     Base state y velocity component (m/s)
!    wbar     Base state z velocity component (m/s)
!    ptbar    Base state potential temperature (K)
!    pbar     Base state pressure (Pascal)
!    rhobar   Base state air density (kg/m**3)
!    qvbar    Base state water vapor mixing ratio (kg/kg)
!
!    soiltyp  Soil type
!    stypfrct  Soil type fraction
!    vegtyp   Vegetation type
!    lai      Leaf Area Index
!    roufns   Surface roughness
!    veg      Vegetation fraction
!
!    tsoil    Soil temperature (K)
!    qsoil    Soil moisture (m**3/m**3) 
!    wetcanp  Canopy water amount
!
!    raing    Grid supersaturation rain
!    rainc    Cumulus convective rain
!    prcrate  Precipitation rates
!
!    radfrc   Radiation forcing (K/s)
!    radsw    Solar radiation reaching the surface
!    rnflx    Net radiation flux absorbed by surface
!    radswnet Net shortwave radiation, SWin - SWout 
!    radlwin  Incoming longwave radiation
!
!    usflx    Surface flux of u-momentum (kg/(m*s**2))
!    vsflx    Surface flux of v-momentum (kg/(m*s**2))
!    ptsflx   Surface heat flux (K*kg/(m**2 * s ))
!    qvsflx   Surface moisture flux of (kg/(m**2 * s))
!
!  OUTPUT:
!
!    time     The time of the input data (s)
!    x        x coordinate of grid points in physical/comp. space (m)
!    y        y coordinate of grid points in physical/comp. space (m)
!    z        z coordinate of grid points in computational space (m)
!    zp       z coordinate of grid points in physical space (m)
!    zpsoil   z coordinate of grid points in the soil (m)
!
!    uprt     x component of perturbation velocity (m/s)
!    vprt     y component of perturbation velocity (m/s)
!    wprt     vertical component of perturbation velocity in
!             Cartesian coordinates (m/s).
!
!    ptprt    perturbation potential temperature (K)
!    pprt     perturbation pressure (Pascal)
!
!    qvprt    perturbation water vapor mixing ratio (kg/kg)
!    qc       Cloud water mixing ratio (kg/kg)
!    qr       Rainwater mixing ratio (kg/kg)
!    qi       Cloud ice mixing ratio (kg/kg)
!    qs       Snow mixing ratio (kg/kg)
!    qh       Hail mixing ratio (kg/kg)
!    pol      Pollen concentration (grain/m**3)
!    tke      Turbulent Kinetic Energy ((m/s)**2)
!
!    kmh      Horizontal turb. mixing coef. for momentum ( m**2/s )
!    kmv      Vertical turb. mixing coef. for momentum ( m**2/s )
!
!    ubar     Base state x velocity component (m/s)
!    vbar     Base state y velocity component (m/s)
!    wbar     Base state z velocity component (m/s)
!    ptbar    Base state potential temperature (K)
!    pbar     Base state pressure (Pascal)
!    rhobar   Base state air density (kg/m**3)
!    qvbar    Base state water vapor mixing ratio (kg/kg)
!
!    soiltyp  Soil type
!    stypfrct  Soil type fraction
!    vegtyp   Vegetation type
!    lai      Leaf Area Index
!    roufns   Surface roughness
!    veg      Vegetation fraction
!
!    tsoil    Soil temperature (K)
!    qsoil    Soil moisture (m**3/m**3) 
!    wetcanp  Canopy water amount
!
!    raing    Grid supersaturation rain
!    rainc    Cumulus convective rain
!    prcrate  Precipitation rates
!
!    radfrc   Radiation forcing (K/s)
!    radsw    Solar radiation reaching the surface
!    rnflx    Net radiation flux absorbed by surface
!
!    usflx    Surface flux of u-momentum (kg/(m*s**2))
!    vsflx    Surface flux of v-momentum (kg/(m*s**2))
!    ptsflx   Surface heat flux (K*kg/(m**2 * s ))
!    qvsflx   Surface moisture flux of (kg/(m**2 * s))
!
!    ireturn  Return status indicator
!
!  WORK ARRAYS:
!
!    tem1     Temporary work array.
!    tem2     Temporary work array.
!    tem3     Temporary work array.
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx,ny,nz          ! Number of grid points in 3 directions
  INTEGER :: nzsoil            ! Number of grid points in the soil  

  REAL :: time                 ! The time of the input data (s)
  INTEGER :: hinfmt            ! The format of the history data dump
  INTEGER :: lengbf            ! Length of the grid/base state data
                               ! file name string
  INTEGER :: lendtf            ! Length of the data file name string
  CHARACTER(LEN=*) :: grdbasfn ! Name of the grid/base state array file
  CHARACTER(LEN=*) :: datafn   ! Name of the other time dependent
                               ! data file
  REAL :: x     (nx)           ! x-coord. of the physical and compu
                               ! -tational grid. Defined at u-point(m).
  REAL :: y     (ny)           ! y-coord. of the physical and compu
                               ! -tational grid. Defined at v-point(m).
  REAL :: z     (nz)           ! z-coord. of the computational grid.
                               ! Defined at w-point on the staggered
                               ! grid(m).
  REAL :: zp    (nx,ny,nz)     ! Physical height coordinate defined at
                               ! w-point of the staggered grid(m).
  REAL :: zpsoil (nx,ny,nzsoil)      ! Physical height coordinate defined at
                               ! w-point of the soil (m).

  REAL :: uprt (nx,ny,nz)      ! x component of perturbation velocity
                               ! (m/s)
  REAL :: vprt (nx,ny,nz)      ! y component of perturbation velocity
                               ! (m/s)
  REAL :: wprt (nx,ny,nz)      ! vertical component of perturbation
                               ! velocity in Cartesian coordinates
                               ! (m/s).
  REAL :: ptprt(nx,ny,nz)      ! perturbation potential temperature (K)
  REAL :: pprt (nx,ny,nz)      ! perturbation pressure (Pascal)
  REAL :: qvprt(nx,ny,nz)      ! perturbation water vapor mixing ratio
                               ! (kg/kg)
  REAL :: qc   (nx,ny,nz)      ! Cloud water mixing ratio (kg/kg)
  REAL :: qr   (nx,ny,nz)      ! Rainwater mixing ratio (kg/kg)
  REAL :: qi   (nx,ny,nz)      ! Cloud ice mixing ratio (kg/kg)
  REAL :: qs   (nx,ny,nz)      ! Snow mixing ratio (kg/kg)
  REAL :: qh   (nx,ny,nz)      ! Hail mixing ratio (kg/kg)
  REAL :: tke  (nx,ny,nz)      ! Turbulent Kinetic Energy ((m/s)**2)
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
  REAL :: pol_source(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)
  REAL :: pol_sed(nx,ny,nz)    ! pollen deposition by sedimentation on vegetation (grain/m**3/s)
  REAL :: pol_imp(nx,ny,nz)    ! pollen deposition by impaction on vegetation (grain/m**3/s)
  REAL :: pol_surf(nx,ny)    ! pollen ground deposition (grain/m**3/s)

  REAL :: polprt(nx,ny,nz)      ! perturbation pollen concentration (grain/m**3)
  REAL :: pol   (nx,ny,nz)      ! Pollen concentration (grain/m**3)
  REAL :: polbar (nx,ny,nz)     ! Base state pollen concentration (grain/m**3)
  REAL :: polsflx(nx,ny)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: polsflx_3d(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: dudt(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: dvdt(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: dwdt(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: dpdt(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: dtdt(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: dqdt(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: dcdt(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))

  INTEGER :: n_veg_layer,n_species_max
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------

  REAL :: kmh   (nx,ny,nz)     ! Horizontal turb. mixing coef. for
                               ! momentum. ( m**2/s )
  REAL :: kmv   (nx,ny,nz)     ! Vertical turb. mixing coef. for
                               ! momentum. ( m**2/s )
  REAL :: ubar  (nx,ny,nz)     ! Base state x velocity component (m/s)
  REAL :: vbar  (nx,ny,nz)     ! Base state y velocity component (m/s)
  REAL :: wbar  (nx,ny,nz)     ! Base state z velocity component (m/s)
  REAL :: ptbar (nx,ny,nz)     ! Base state potential temperature (K)
  REAL :: rhobar(nx,ny,nz)     ! Base state air density (kg/m**3)
  REAL :: pbar  (nx,ny,nz)     ! Base state pressure (Pascal)
  REAL :: qvbar (nx,ny,nz)     ! Base state water vapor mixing ratio
                               ! (kg/kg)

  INTEGER :: nstyps             ! Number of soil type

  INTEGER :: soiltyp (nx,ny,nstyps)    ! Soil type
  REAL :: stypfrct(nx,ny,nstyps)    ! Soil type
  INTEGER :: vegtyp (nx,ny)            ! Vegetation type
  REAL :: lai    (nx,ny)            ! Leaf Area Index
  REAL :: roufns (nx,ny)            ! Surface roughness
  REAL :: veg    (nx,ny)            ! Vegetation fraction

  REAL :: tsoil  (nx,ny,nzsoil,0:nstyps) ! Soil temperature (K)
  REAL :: qsoil  (nx,ny,nzsoil,0:nstyps) ! Soil moisture (m**3/m**3) 
  REAL :: wetcanp(nx,ny,0:nstyps)      ! Canopy water amount
  REAL :: snowdpth(nx,ny)              ! Snow depth (m)

  REAL :: raing(nx,ny)         ! Grid supersaturation rain
  REAL :: rainc(nx,ny)         ! Cumulus convective rain
  REAL :: prcrate(nx,ny,4)     ! precipitation rate (kg/(m**2*s))
                               ! prcrate(1,1,1) = total precip. rate
                               ! prcrate(1,1,2) = grid scale precip. rate
                               ! prcrate(1,1,3) = cumulus precip. rate
                               ! prcrate(1,1,4) = microphysics precip. rate

  REAL :: radfrc(nx,ny,nz)     ! Radiation forcing (K/s)
  REAL :: radsw (nx,ny)        ! Solar radiation reaching the surface
  REAL :: rnflx (nx,ny)        ! Net radiation flux absorbed by surface
  REAL :: radswnet(nx,ny)      ! Net shortwave radiation
  REAL :: radlwin(nx,ny)       ! Incoming longwave radiation

  REAL :: usflx (nx,ny)        ! Surface flux of u-momentum (kg/(m*s**2))
  REAL :: vsflx (nx,ny)        ! Surface flux of v-momentum (kg/(m*s**2))
  REAL :: ptsflx(nx,ny)        ! Surface heat flux (K*kg/(m*s**2))
  REAL :: qvsflx(nx,ny)        ! Surface moisture flux (kg/(m**2*s))

  REAL :: tem1(nx,ny,nz)       ! Temporary work array
  REAL :: tem2(nx,ny,nz)       ! Temporary work array
  REAL :: tem3(nx,ny,nz)       ! Temporary work array

  INTEGER :: grdread,iread
  SAVE grdread

  INTEGER :: nchanl            ! FORTRAN I/O channel number for output
  INTEGER :: istat
  INTEGER :: ireturn           ! Return status indicator
  INTEGER :: grdbas            ! Wether this is a grid/base state
                               ! array dump
  REAL :: btime                ! The time of the base state data
  REAL :: p0inv, amin, amax
  INTEGER :: i,j,k
  INTEGER :: ierr
  LOGICAL :: fexist
  INTEGER :: packed
  CHARACTER (LEN=80) :: rname
  INTEGER :: is
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'indtflg.inc'
  INCLUDE 'globcst.inc'
  INCLUDE 'grid.inc'          ! Grid & map parameters.
  INCLUDE 'mp.inc'            ! mpi parameters.
  INCLUDE 'phycst.inc'
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
  INCLUDE 'pollen.inc'
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------

  DATA grdread /0/
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  ireturn = 0
  p0inv=1./p0

  IF (lengbf < 1) lengbf = len_trim(grdbasfn)
  IF (lendtf < 1) lendtf = len_trim(datafn)

!
!-----------------------------------------------------------------------
!
!  Open and read grid and base state data file depending on the
!  values of parameters grdin and basin, which are read in from the
!  time dependent data set. If grdin or basin is zero, the grid and
!  base state arrays have to be read in from a separate file.
!
!-----------------------------------------------------------------------
!
  IF ( hinfmt == 9 ) GO TO 500

  IF( grdread == 0 ) THEN

    grdbas = 1
    rname = runname

!    IF((mp_opt >0 .AND. readsplit ==0) .OR. myproc == 0) THEN

!      INQUIRE(FILE=trim(grdbasfn(1:lengbf)), EXIST = fexist )
!      IF( fexist ) GO TO 200

!      INQUIRE(FILE=trim(grdbasfn(1:lengbf))//'.Z', EXIST = fexist )
!      IF( fexist ) THEN
!        CALL uncmprs( trim(grdbasfn(1:lengbf))//'.Z' )
!        GO TO 200
!      END IF
!
!      INQUIRE(FILE=trim(grdbasfn(1:lengbf))//'.gz', EXIST = fexist )
!      IF( fexist ) THEN
!        CALL uncmprs( trim(grdbasfn(1:lengbf))//'.gz' )
!        GO TO 200
!      END IF

!      WRITE(6,'(/1x,a,/1x,a/)')                                           &
!          'File '//trim(grdbasfn(1:lengbf))//                             &
!          ' or its compressed version not found.',                        &
!          'Program stopped in DTAREAD.'
!      CALL arpsstop('arpsstop called from dtaread during base state read',1)
!    END IF

    200     CONTINUE

!
!-----------------------------------------------------------------------
!
!  Read grid and base state fields.
!
!-----------------------------------------------------------------------
!
    IF( hinfmt == 1 ) THEN

!      IF ((mp_opt > 0 .AND. readsplit <= 0) .OR. myproc == 0) THEN

      CALL getunit( nchanl )
!
!-----------------------------------------------------------------------
!
!  Cray routines to force binary data file to be in the IEEE format
!
!-----------------------------------------------------------------------
!

!      CALL asnctl ('NEWLOCAL', 1, ierr)
!      CALL asnfile(trim(grdbasfn(1:lengbf)), '-F f77 -N ieee', ierr)

      OPEN(UNIT=nchanl,FILE=trim(trim(grdbasfn(1:lengbf))),             &
           STATUS='old',FORM='unformatted',IOSTAT=istat)

!      END IF

!      CALL mpupdatei(istat, 1)
 
      IF( istat /= 0 ) GO TO 999

!      IF (mp_opt > 0 .AND. readsplit > 0) THEN

!      CALL binreadsplit(nx,ny,nz,nzsoil,nstyps, grdbas, nchanl, btime,  & 
!                   x,y,z,zp,zpsoil,                                     &
!                   uprt ,vprt ,wprt ,ptprt, pprt,                       &
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
!                   qvprt, polprt,qc, qr, qi, qs, qh, pol,tke,kmh,kmv,              &
!                   ubar, vbar, wbar, ptbar, pbar, rhobar, qvbar,polbar,        &
!                   soiltyp,stypfrct,vegtyp,lai,roufns,veg,              &
!                   tsoil,qsoil,wetcanp,snowdpth,                        &
!                   raing,rainc,prcrate,                                 &
!                   radfrc,radsw,rnflx,radswnet,radlwin,                 &
!                   usflx,vsflx,ptsflx,qvsflx,polsflx,pol_source,                 &
!				   pol_sed,pol_imp,pol_surf,polsflx_3d,&
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
!                   ireturn)

!      ELSE

      CALL binread(nx,ny,nz,nzsoil,nstyps, grdbas, nchanl, btime,       & 
                   x,y,z,zp,zpsoil,                                     &
                   uprt ,vprt ,wprt ,ptprt, pprt,                       &
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
                   qvprt, polprt,qc, qr, qi, qs, qh, pol,tke,kmh,kmv,              &
                   ubar, vbar, wbar, ptbar, pbar, rhobar, qvbar,polbar,        &
                   soiltyp,stypfrct,vegtyp,lai,roufns,veg,              &
                   tsoil,qsoil,wetcanp,snowdpth,                        &
                   raing,rainc,prcrate,                                 &
                   radfrc,radsw,rnflx,radswnet,radlwin,                 &
                   usflx,vsflx,ptsflx,qvsflx,polsflx, pol_source,         &
				   pol_sed,pol_imp,pol_surf,polsflx_3d,&
		   dudt,dvdt,dwdt,dpdt,dtdt,dqdt,dcdt,&
                   n_veg_layer,n_species_max,&
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
                   ireturn)

!      END IF

!      IF ((mp_opt > 0 .AND. readsplit <= 0) .OR. myproc == 0) THEN
        CLOSE(UNIT=nchanl)
        CALL retunit( nchanl )
!      END IF


    ELSE

      WRITE(6,'(a,i3,a)')                                               &
          ' Data format flag had an invalid value ',                    &
            hinfmt ,' program stopped.'
      CALL arpsstop('arpsstop called from dtaread during base state     &
                    & read',1)

    END IF

    grdread = 1

    runname = rname

  END IF

  500   CONTINUE

!
!-----------------------------------------------------------------------
!
!  Read data fields.
!
!-----------------------------------------------------------------------
!
  grdbas = 0

!  IF((mp_opt >0 .AND. readsplit ==0) .OR. myproc == 0) THEN
    INQUIRE(FILE=trim(datafn(1:lendtf)), EXIST = fexist )
    IF( fexist ) GO TO 100

!    INQUIRE(FILE=trim(datafn(1:lendtf))//'.Z', EXIST = fexist )
!    IF( fexist ) THEN
!      CALL uncmprs( trim(datafn(1:lendtf))//'.Z' )
!      GO TO 100
!    END IF

!    INQUIRE(FILE=trim(datafn(1:lendtf))//'.gz', EXIST = fexist )
!    IF( fexist ) THEN
!      CALL uncmprs( trim(datafn(1:lendtf))//'.gz' )
!      GO TO 100
!    END IF

    WRITE(6,'(/1x,a,/1x,a/)')                                        &
       'File '//trim(datafn(1:lendtf))                               &
       //' or its compressed version not found.',                    &
       'Program stopped in DTAREAD.'
    CALL arpsstop('arpsstop called from dtaread during base read-2',1)
!  END IF

  100   CONTINUE

  IF( hinfmt == 1 ) THEN

!
!-----------------------------------------------------------------------
!
!  Cray routines to force binary data file to be in the IEEE format
!
!-----------------------------------------------------------------------
!
    istat = 0
!    IF ((mp_opt > 0 .AND. readsplit <= 0) .OR. myproc == 0) THEN

!    CALL asnctl ('NEWLOCAL', 1, ierr)
!    CALL asnfile(trim(datafn(1:lendtf)), '-F f77 -N ieee', ierr)

    CALL getunit( nchanl )
    OPEN(UNIT=nchanl,FILE=trim(trim(datafn(1:lendtf))),                       &
         STATUS='old',FORM='unformatted',IOSTAT=istat)

!    END IF

    IF( istat /= 0 ) GO TO 998

!    IF (mp_opt > 0 .AND. readsplit > 0) THEN

!    CALL binreadsplit(nx,ny,nz,nzsoil,nstyps,grdbas, nchanl,            &
!                 time, x,y,z,zp,zpsoil,                                 &
!                 uprt ,vprt ,wprt ,ptprt, pprt,                         &
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
!                 qvprt, polprt,qc, qr, qi, qs, qh, pol,tke,kmh,kmv,                &
!                 ubar, vbar, wbar, ptbar, pbar, rhobar, qvbar,polbar,          &
!                 soiltyp,stypfrct,vegtyp,lai,roufns,veg,                &
!                 tsoil,qsoil,wetcanp,snowdpth,                          &
!                 raing,rainc,prcrate,                                   &
!                 radfrc,radsw,rnflx,radswnet,radlwin,                   &
!                 usflx,vsflx,ptsflx,qvsflx,polsflx,pol_source,              &
!				 pol_sed,pol_imp,pol_surf,polsflx_3d,&
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
!                 ireturn)
!    ELSE

    CALL binread(nx,ny,nz,nzsoil,nstyps,grdbas, nchanl,                 &
                 time, x,y,z,zp,zpsoil,                                 &
                 uprt ,vprt ,wprt ,ptprt, pprt,                         &
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
                 qvprt, polprt,qc, qr, qi, qs, qh, pol,tke,kmh,kmv,                &
                 ubar, vbar, wbar, ptbar, pbar, rhobar, qvbar,polbar,          &
                 soiltyp,stypfrct,vegtyp,lai,roufns,veg,                &
                 tsoil,qsoil,wetcanp,snowdpth,                          &
                 raing,rainc,prcrate,                                   &
                 radfrc,radsw,rnflx,radswnet,radlwin,                   &
                 usflx,vsflx,ptsflx,qvsflx,polsflx,pol_source,           &
				 pol_sed,pol_imp,pol_surf,polsflx_3d,&
		   dudt,dvdt,dwdt,dpdt,dtdt,dqdt,dcdt,&
                   n_veg_layer,n_species_max,&
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
                 ireturn)
!    END IF

!    IF ((mp_opt > 0 .AND. readsplit <= 0) .OR. myproc == 0) THEN
      CLOSE(UNIT=nchanl)
      CALL retunit( nchanl )
!    END IF


  ELSE

    WRITE(6,'(a,i3,a)')                                                 &
          ' Data format flag had an invalid value ',                    &
           hinfmt ,' program stopped.'
    CALL arpsstop('arpsstop called from dtaread during read',1)
  END IF

  DO k=1,nz-1
    DO j=1,ny-1
      DO i=1,nx-1
        rhobar(i,j,k)= pbar(i,j,k)/                                     &
               ( rd * ptbar(i,j,k)*(pbar(i,j,k)*p0inv)**rddcp )
      END DO
    END DO
  END DO

!
!-----------------------------------------------------------------------
!
!  Set dx, dy and dz from read-in data
!
!-----------------------------------------------------------------------
!
  dx = x(2) - x(1)
  dy = y(2) - y(1)
  dz = z(2) - z(1)
!
  IF (myproc == 0)  &
     WRITE(6,'(/1x,a/)') 'Min. and max. of the data arrays read in:'

  CALL edgfill(x,1,nx,1,nx,1,1,1,1,1,1,1,1)
  CALL a3dmax0lcl(x,1,nx,1,nx,1,1,1,1,1,1,1,1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(/1x,2(a,e13.6))') 'xmin    = ', amin,',  xmax    =',amax

  CALL edgfill(y,1,ny,1,ny,1,1,1,1,1,1,1,1)
  CALL a3dmax0lcl(y,1,ny,1,ny,1,1,1,1,1,1,1,1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'ymin    = ', amin,',  ymax    =',amax

  CALL edgfill(z,1,nz,1,nz,1,1,1,1,1,1,1,1)
  CALL a3dmax0lcl(z,1,nz,1,nz,1,1,1,1,1,1,1,1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'zmin    = ', amin,',  zmax    =',amax

  CALL edgfill(zp,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz)
  CALL a3dmax0lcl(zp,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'zpmin   = ', amin,',  zpmax   =',amax

  CALL edgfill(ubar,1,nx,1,nx,1,ny,1,ny-1,1,nz,1,nz-1)
  CALL a3dmax0lcl(ubar,1,nx,1,nx,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'ubarmin = ', amin,',  ubarmax =',amax

  CALL edgfill(vbar,1,nx,1,nx-1,1,ny,1,ny,1,nz,1,nz-1)
  CALL a3dmax0lcl(vbar,1,nx,1,nx-1,1,ny,1,ny,1,nz,1,nz-1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'vbarmin = ', amin,',  vbarmax =',amax

  CALL edgfill(wbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz)
  CALL a3dmax0lcl(wbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'wbarmin = ', amin,',  wbarmax =',amax

  CALL edgfill(ptbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
  CALL a3dmax0lcl(ptbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'ptbarmin= ', amin,',  ptbarmax=',amax

  CALL edgfill(pbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
  CALL a3dmax0lcl(pbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'pbarmin = ', amin,',  pbarmax =',amax

  IF( mstin == 1) THEN

    CALL edgfill(qvbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(qvbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'qvbarmin= ', amin, ',  qvbarmax=',amax
  END IF

  CALL edgfill(uprt,1,nx,1,nx,1,ny,1,ny-1,1,nz,1,nz-1)
  CALL a3dmax0lcl(uprt,1,nx,1,nx,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'uprtmin = ', amin,',  uprtmax =',amax

  CALL edgfill(vprt,1,nx,1,nx-1,1,ny,1,ny,1,nz,1,nz-1)
  CALL a3dmax0lcl(vprt,1,nx,1,nx-1,1,ny,1,ny,1,nz,1,nz-1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'vprtmin = ', amin,',  vprtmax =',amax

  CALL edgfill(wprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz)
  CALL a3dmax0lcl(wprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'wprtmin = ', amin,',  wprtmax =',amax

  CALL edgfill(ptprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
  CALL a3dmax0lcl(ptprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'ptprtmin= ', amin,',  ptprtmax=',amax

  CALL edgfill(pprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
  CALL a3dmax0lcl(pprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
  IF (myproc == 0)  &
     WRITE(6,'(1x,2(a,e13.6))') 'pprtmin = ', amin,',  pprtmax =',amax

!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
  IF( polin == 1) THEN

    CALL edgfill(polbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(polbar,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'polbarmin= ', amin, ',  polbarmax=',amax

    CALL edgfill(polprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(polprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'polprtmin= ', amin,                      &
                              ',  polprtmax=',amax

    CALL edgfill(pol,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(pol,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'polmin   = ', amin,                      &
                               ',  polmax   =',amax

    CALL edgfill(polsflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(polsflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'polflxmin= ', amin,',  polflxmax=',amax

    CALL edgfill(polsflx_3d,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(polsflx_3d,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'polsflx_3dmin   = ', amin,                      &
                               ',  polsflx_3dmax   =',amax

    CALL edgfill(dudt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(dudt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'dudtmin   = ', amin,                      &
                               ',  dudtmax   =',amax

    CALL edgfill(dvdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(dvdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'dvdtmin   = ', amin,                      &
                               ',  dvdtmax   =',amax

    CALL edgfill(dwdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(dwdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'dwdtmin   = ', amin,                      &
                               ',  dwdtmax   =',amax

    CALL edgfill(dpdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(dpdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'dpdtmin   = ', amin,                      &
                               ',  dpdtmax   =',amax

    CALL edgfill(dtdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(dtdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'dtdtmin   = ', amin,                      &
                               ',  dtdtmax   =',amax

    CALL edgfill(dqdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(dqdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'dqdtmin   = ', amin,                      &
                               ',  dqdtmax   =',amax

    CALL edgfill(dcdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(dcdt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'dcdtmin   = ', amin,                      &
                               ',  dcdtmax   =',amax

  END IF
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
  IF( mstin == 1) THEN

    CALL edgfill(qvprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(qvprt,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'qvprtmin= ', amin,                      &
                              ',  qvprtmax=',amax

    CALL edgfill(qc,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(qc,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'qcmin   = ', amin,                      &
                               ',  qcmax   =',amax

    CALL edgfill(qr,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(qr,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.6))') 'qrmin   = ', amin,                      &
                               ',  qrmax   =',amax

    IF( icein == 1) THEN

      CALL edgfill(qi,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
      CALL a3dmax0lcl(qi,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))') 'qimin   = ', amin,                    &
                                 ',  qimax   =',amax

      CALL edgfill(qs,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
      CALL a3dmax0lcl(qs,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))') 'qsmin   = ', amin,                    &
                                 ',  qsmax   =',amax

      CALL edgfill(qh,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
      CALL a3dmax0lcl(qh,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))') 'qhmin   = ', amin,                    &
                                 ',  qhmax   =',amax

    END IF

    IF(rainin == 1) THEN

      CALL edgfill(raing,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
      CALL a3dmax0lcl(raing,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'raingmin= ', amin,',  raingmax=',amax

      CALL edgfill(rainc,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
      CALL a3dmax0lcl(rainc,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'raincmin= ', amin,',  raincmax=',amax

    END IF

    IF( prcin == 1 ) THEN

      CALL edgfill(prcrate(1,1,1),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
      CALL a3dmax0lcl(prcrate(1,1,1),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'prcr1min= ', amin,',  prcr1max=',amax

      CALL edgfill(prcrate(1,1,2),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
      CALL a3dmax0lcl(prcrate(1,1,2),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'prcr2min= ', amin,',  prcr2max=',amax

      CALL edgfill(prcrate(1,1,3),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
      CALL a3dmax0lcl(prcrate(1,1,3),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'prcr3min= ', amin,',  prcr3max=',amax

      CALL edgfill(prcrate(1,1,4),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
      CALL a3dmax0lcl(prcrate(1,1,4),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
      IF (myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'prcr4min= ', amin,',  prcr4max=',amax

    END IF

  END IF

  IF (tkein == 1) THEN

    CALL edgfill(tke,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(tke,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'tkemin  = ', amin,',  tkemax  =',amax

  END IF

  IF (trbin == 1) THEN

    CALL edgfill(kmh,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(kmh,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
      WRITE(6,'(1x,2(a,e13.4))')                                          &
        'kmhmin  = ', amin,',  kmhmax  =',amax

    CALL edgfill(kmv,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(kmv,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
      WRITE(6,'(1x,2(a,e13.4))')                                          &
        'kmvmin  = ', amin,',  kmvmax  =',amax

  END IF

  IF( sfcin == 1 ) THEN

    DO is = 0, nstyp

      IF(myproc == 0)  &
         PRINT*,'Max/min of soil model variables for type index ', is

      CALL edgfill(tsoil(1,1,1,is),1,nx,1,nx-1,1,ny,1,ny-1,1,nzsoil,1,     &
            nzsoil)
      CALL a3dmax0lcl(tsoil(1,1,1,is),1,nx,1,nx-1,1,ny,1,ny-1,1,nzsoil,1,  &
            nzsoil,amax,amin)
      IF(myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'tsoilmin = ', amin,',  tsoilmax =',amax

      CALL edgfill(qsoil(1,1,1,is),1,nx,1,nx-1,1,ny,1,ny-1,1,nzsoil, &
             1,nzsoil)
      CALL a3dmax0lcl(qsoil(1,1,1,is),1,nx,1,nx-1,1,ny,1,ny-1,1,nzsoil, & 
             1,nzsoil,amax,amin)
      IF(myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'qsoilmin= ', amin,',  qsoilmax=',amax

      CALL edgfill(wetcanp(1,1,is),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
      CALL a3dmax0lcl(wetcanp(1,1,is),1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
      IF(myproc == 0)  &
         WRITE(6,'(1x,2(a,e13.6))')                                        &
          'wetcmin = ', amin,',  wetcmax =',amax

    END DO

  END IF

  IF ( radin == 1 ) THEN

    CALL edgfill(radfrc,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1)
    CALL a3dmax0lcl(radfrc,1,nx,1,nx-1,1,ny,1,ny-1,1,nz,1,nz-1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'radfmin = ', amin,',  radfmax =',amax

    CALL edgfill(radsw,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(radsw,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'radswmin= ', amin,',  radswmax=',amax

    CALL edgfill(rnflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(rnflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'rnflxmin= ', amin,',  rnflxmax=',amax

    CALL edgfill(radswnet,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(radswnet,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'radswnetmin= ', amin,',  radswnetmax=',amax

    CALL edgfill(radlwin,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(radlwin,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'radlwinmin= ', amin,',  radlwinmax=',amax


  END IF

  IF ( flxin == 1 ) THEN

    CALL edgfill(usflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(usflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'usflxmin= ', amin,',  usflxmax=',amax

    CALL edgfill(vsflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(vsflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'vsflxmin= ', amin,',  vsflxmax=',amax

    CALL edgfill(ptsflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(ptsflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'ptflxmin= ', amin,',  ptflxmax=',amax

    CALL edgfill(qvsflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1)
    CALL a3dmax0lcl(qvsflx,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
    IF (myproc == 0)  &
       WRITE(6,'(1x,2(a,e13.4))')                                          &
        'qvflxmin= ', amin,',  qvflxmax=',amax

  END IF

  RETURN

!##################################################################
!##################################################################
!######                                                      ######
!######                ENTRY SETGBRD                         ######
!######                                                      ######
!##################################################################
!##################################################################

  ENTRY setgbrd (iread)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Set the gridread parameter so that the grid/base state file
!  will (iread=0) or will not (iread=1) be read. This is useful
!  if more than one history file is to be accessed during a run
!  (primarily in data assimilation experiments).
!
!  As a default, the grid/base file is read on the first call to
!  dtaread and not on subsequent calls.  dtaread resets grdread
!  to 1 after each time a grid/base file is read.
!
!-----------------------------------------------------------------------
!

  grdread=iread

  RETURN

!  997   CONTINUE
  WRITE(6,'(1x,a,a,/1x,i3,a)')                                          &
      'Error occured when opening GRIB file ',trim(datafn(1:lendtf)),         &
      'with the FILE pointer ',nchanl,' Program stopped in DTAREAD.'
  CALL arpsstop('arpsstop called from dtaread during Grid read',1)

  998   CONTINUE
  WRITE(6,'(1x,a,a,/1x,i3,a)')                                          &
      'Error occured when opening file ',trim(datafn(1:lendtf)),              &
      'using FORTRAN unit ',nchanl,' Program stopped in DTAREAD.'
  CALL arpsstop('arpsstop called from dtaread during file read',1)

  999   CONTINUE
  WRITE(6,'(1x,a,a,/1x,i3,a)')                                          &
      'Error occured when opening file ',trim(grdbasfn(1:lengbf)),  &
      'using FORTRAN unit ',nchanl,' Program stopped in DTAREAD.'

  CALL arpsstop('arpsstop called from dtaread during file read',1)

END SUBROUTINE dtaread
!

!
!##################################################################
!##################################################################
!######                                                      ######
!######            SUBROUTINE GET_DIMS_FROM_DATA             ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE get_dims_from_data(hinfmt,grdbasfn, nx,ny,nz,nzsoil,nstyps, &
                              ireturn)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Read in grid dimensions from base state/grid history data.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  7/17/2000
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    hinfmt   The format of the history data dump
!    grdbasfn Name of the grid/base state array file
!
!  OUTPUT:
!
!    nx,ny,nz The dimension of data arrays
!    nzsoil   Number of soil levels
!    nstyps   The number of soil types
!    ireturn  Return status indicator
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: hinfmt            ! The format of the history data dump
  CHARACTER (LEN=*  ) :: grdbasfn  ! Name of the grid/base state array file
  INTEGER :: nx,ny,nz          ! Number of grid points in 3 directions
  INTEGER :: nzsoil            ! Number of soil levels
  INTEGER :: nstyps            ! Number of soil types
  INTEGER :: ireturn,nchanl,ierr,istat,packed
  LOGICAL :: fexist
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  ireturn = 0
!
!-----------------------------------------------------------------------
!
!  Open and read grid and base state data file depending on the
!  values of parameters grdin and basin, which are read in from the
!  time dependent data set. If grdin or basin is zero, the grid and
!  base state arrays have to be read in from a separate file.
!
!-----------------------------------------------------------------------
!
!  IF ( hinfmt == 9 ) THEN 
!    WRITE(6,'(/2(1x,a/))')                                         &
!    'Read in from a GrADS file is currently not supported. ',      & 
!    'Program stopped in get_dims_from_data.'
!    CALL arpsstop('arpsstop called from get_dims_from_data',1)
!  END IF 

  INQUIRE(FILE=trim(grdbasfn), EXIST = fexist )
  IF( fexist ) GO TO 200

!  INQUIRE(FILE=trim(grdbasfn)//'.Z', EXIST = fexist )
!  IF( fexist ) THEN
!    CALL uncmprs( trim(grdbasfn)//'.Z' )
!    GO TO 200
!  END IF

!  INQUIRE(FILE=trim(grdbasfn)//'.gz', EXIST = fexist )
!  IF( fexist ) THEN
!    CALL uncmprs( trim(grdbasfn)//'.gz' )
!    GO TO 200
!  END IF

  WRITE(6,'(/2(1x,a/))')                                         &
    'File '//trim(grdbasfn)//                                         &
    ' or its compressed version not found.',                          &
    'Program stopped in get_dims_from_data.'
  CALL arpsstop('arpsstop called from get_dims_from_data',1)

  200     CONTINUE

!
!-----------------------------------------------------------------------
!
!  Read grid and base state fields.
!
!-----------------------------------------------------------------------
!
  IF( hinfmt == 1 .OR. hinfmt == 6 ) THEN

    CALL getunit( nchanl )
!
!-----------------------------------------------------------------------
!
!  Cray routines to force binary data file to be in the IEEE format
!
!-----------------------------------------------------------------------
!
!    CALL asnctl ('NEWLOCAL', 1, ierr)
!    CALL asnfile(trim(grdbasfn), '-F f77 -N ieee', ierr)

    OPEN(UNIT=nchanl,FILE=trim(grdbasfn),                           &
         STATUS='old',FORM='unformatted',IOSTAT=istat)

    IF( istat /= 0 ) GO TO 999

    CALL bin_getdims(nchanl, nx,ny,nz,nzsoil,nstyps, ireturn)

    CLOSE(UNIT=nchanl)
    CALL retunit( nchanl )

  ELSE

    WRITE(6,'(a,i3,a)')                                                 &
        ' Data format flag had an invalid value ',                      &
          hinfmt ,' program stopped.'
    CALL arpsstop('arpsstop called from get_dims_from_data-wrong flag',1)

  END IF

  RETURN

  999   CONTINUE
  WRITE(6,'(1x,a,a,/1x,i3,a)')                                          &
      'Error occured when opening file ',trim(grdbasfn),            &
      'using FORTRAN unit ',nchanl,' Program stopped in get_dims_from_data.'

  CALL arpsstop('arpsstop called from get_dims_from_data opening file',1)

END SUBROUTINE get_dims_from_data

!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE BIN_GETDIMS                ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE bin_getdims(inch, nx,ny,nz,nzsoil,nstyps, ireturn)

!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!  Read in grid dimensions from base state/grid history data.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  7/17/2000.
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    inch     Channel number for binary reading.
!
!  OUTPUT:
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!    nzsoil   Number of soil levels in the vertical
!
!    nstyps   Number of soil types
!
!    ireturn  Return status indicator
!             =0, successful read of all data
!             =1, error reading data
!             =2, end-of-file reached during read attempt
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx,ny,nz          ! Number of grid points in 3 directions
  INTEGER :: nzsoil            ! Number of soil levels
  INTEGER :: nstyps            ! Number of soil types
  INTEGER :: inch              ! Channel number for binary reading
  INTEGER :: ireturn           ! Return status indicator
!
! 06/28/2002 Zuwen He
!
! fmtver??: to label each data a version.
! intver??: an integer to allow faster comparison than fmtver??,
!           which are strings.
!
! Verion 5.00: significant change in soil variables since version 4.10.
!
  CHARACTER (LEN=40) :: fmtver320,fmtver400,fmtver410,fmtver500
  INTEGER  :: intver,intver320,intver400,intver410,intver500

  PARAMETER (fmtver320='003.20 Binary Data',intver320=320)
  PARAMETER (fmtver400='004.00 Binary Data',intver400=400)
  PARAMETER (fmtver410='004.10 Binary Data',intver410=410)
  PARAMETER (fmtver500='005.00 Binary Data',intver500=500)

  CHARACTER (LEN=40) :: fmtverin
!
  CHARACTER (LEN=10) :: tmunit
  INTEGER :: i,nocmnt
  REAL    :: time
  CHARACTER (LEN=80) :: runname

  INTEGER :: idummy,totin
  REAL(4) :: rdummy
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  READ(inch,ERR=110,END=120) fmtverin

  IF (fmtverin == fmtver320) THEN
    intver=intver320         
  ELSE IF (fmtverin == fmtver400) THEN
    intver=intver400         
  ELSE IF (fmtverin == fmtver410) THEN
    intver=intver410         
  ELSE IF (fmtverin == fmtver500) THEN
    intver=intver500         
  ELSE
    WRITE(6,'(/1x,a,a,a/)')                        &
        'Incoming data format, fmtverin=',fmtverin,             & 
        ', not found. The Job stopped.'
    CALL arpsstop('arpstop called from bin_getdims. ',1)
  END IF

  WRITE(6,'(/1x,a,a/)') 'Incoming data format, fmtverin=',fmtverin

  READ(inch,ERR=110,END=120) runname
  WRITE(6,'(//''  THE NAME OF THIS RUN IS:  '',A//)') runname

  READ(inch,ERR=110,END=120) nocmnt

  IF( nocmnt > 0 ) THEN
    DO i=1,nocmnt
      READ(inch,ERR=110,END=120)
    END DO
  END IF

  READ(inch,ERR=110,END=120) rdummy,tmunit
  time = rdummy

  IF (intver <= intver410) THEN
       
    READ(inch,ERR=110,END=120) nx, ny, nz
    nzsoil = 2  ! for version prior to 410, it is a two-layer soil model
       
  ELSE IF (intver >= intver500) THEN
       
    READ(inch,ERR=110,END=120) nx, ny, nz,nzsoil
       
  END IF

  WRITE(6,'(a,4i5,a)') 'nx,ny,nz,nzsoil read in from data are ', &
                       nx,ny,nz,nzsoil,' respectively.'

  READ(inch,ERR=110,END=120) idummy,idummy,idummy,idummy,idummy,  &
                             idummy,idummy,idummy,idummy,totin,   &
                             idummy,idummy,idummy,idummy,idummy,  &
                             idummy,idummy,idummy,idummy,idummy 
  IF (totin /= 0) THEN
    READ(inch,ERR=110,END=120) ! block of 20 REALs ...
    READ(inch,ERR=110,END=120) nstyps,idummy,idummy,idummy,idummy,  &
                               idummy,idummy,idummy,idummy,idummy,  &
                               idummy,idummy,idummy,idummy,idummy,  &
                               idummy,idummy,idummy,idummy,idummy
    WRITE (6,*) "nstyps read in as",nstyps
  ELSE
    WRITE (6,*) "nstyps not defined in data, set to 4"
    nstyps = 4
  ENDIF

  ireturn = 0

  RETURN

  110   CONTINUE
  WRITE(6,'(/a/)') ' Error reading data in BIN_GETDIMS'
  ireturn=1
  RETURN

  120   CONTINUE
  WRITE(6,'(/a/)') ' End of file reached in BIN_GETDIMS'
  ireturn=2
  RETURN

END SUBROUTINE bin_getdims


!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE EDGFILL                    ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE edgfill(a,nx1,nx2,ibgn,iend,ny1,ny2,jbgn,jend,               &
           nz1,nz2,kbgn,kend)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Fill in the edges of a data array from the valid interior grid
!  points so that the arrays are completely filled. This is done primarily
!  for the benefit of the compression routine which must have a valid
!  value in each array location.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Keith Brewster
!  7/14/92.
!
!  9/1/94 (Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    a        Array to have edges filled in
!
!    nx1:nx2  Dimensioned range of the  first index of array "a"
!    ny1:ny2  Dimensioned range of the second index of array "a"
!    nz1:nz2  Dimensioned range of the  third index of array "a"
!
!    ibgn,iend  Valued range of the  first index of array "a"
!    jgbn,jend  Valued range of the second index of array "a"
!    kbgn,kend  Valued range of the  third index of array "a"
!
  IMPLICIT NONE
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  INTEGER :: nx1,nx2,ny1,ny2,nz1,nz2
  REAL :: a(nx1:nx2,ny1:ny2,nz1:nz2)
  INTEGER :: ibgn,iend,jbgn,jend,kbgn,kend
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i,j,k
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!
!-----------------------------------------------------------------------
!
!  Fill in top and bottom grid levels, as needed.
!
!-----------------------------------------------------------------------
!
  IF( kbgn > nz1 ) THEN
    DO k=nz1,(kbgn-1)
      DO j=jbgn,jend
        DO i=ibgn,iend
          a(i,j,k)=a(i,j,kbgn)
        END DO
      END DO
    END DO
  END IF

  IF( kend < nz2 ) THEN
    DO k=(kend+1),nz2
      DO j=jbgn,jend
        DO i=ibgn,iend
          a(i,j,k)=a(i,j,kend)
        END DO
      END DO
    END DO
  END IF
!
!-----------------------------------------------------------------------
!
!  Fill in north and south edges, as needed.
!
!-----------------------------------------------------------------------
!
  IF( jbgn > ny1 ) THEN
    DO k=nz1,nz2
      DO j=ny1,(jbgn-1)
        DO i=ibgn,iend
          a(i,j,k)=a(i,jbgn,k)
        END DO
      END DO
    END DO
  END IF

  IF( jend < ny2 ) THEN
    DO k=nz1,nz2
      DO j=(jend+1),ny2
        DO i=ibgn,iend
          a(i,j,k)=a(i,jend,k)
        END DO
      END DO
    END DO
  END IF
!
!-----------------------------------------------------------------------
!
!  Fill in east and west edges, as needed.
!
!-----------------------------------------------------------------------
!
  IF( ibgn > nx1 ) THEN
    DO k=nz1,nz2
      DO j=ny1,ny2
        DO i=nx1,(ibgn-1)
          a(i,j,k)=a(ibgn,j,k)
        END DO
      END DO
    END DO
  END IF

  IF( iend < nx2 ) THEN
    DO k=nz1,nz2
      DO j=ny1,ny2
        DO i=(iend+1),nx2
          a(i,j,k)=a(iend,j,k)
        END DO
      END DO
    END DO
  END IF

  RETURN
END SUBROUTINE edgfill
!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE ARPSSTOP                   ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################

SUBROUTINE arpsstop(comment,outerr)

!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Close down any necessary options (e.g. MPI) and stop execution of
!  the program.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Gene Bassett
!  2000/04/21
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    comment    Comment string.
!    outerr     Output error indicator (0-send to standard out,
!                  1-send to standard error)
!
!  OUTPUT:
!
!-----------------------------------------------------------------------
!
!
!-----------------------------------------------------------------------
!
!
!  Variable Declarations:
!
!-----------------------------------------------------------------------

  IMPLICIT NONE        ! Force explicit declarations

  CHARACTER (LEN=*) :: comment     ! comment
  INTEGER :: outerr       ! error code (0-standard out, 1-standard error)

!-----------------------------------------------------------------------
!
!  Miscellaneous local variables:
!
!-----------------------------------------------------------------------

!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------

  INCLUDE 'globcst.inc'
  INCLUDE 'mp.inc'            ! Message passing parameters.

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

  IF (outerr == 0) THEN
    WRITE (6,*) trim(comment)
  ELSE
    WRITE (0,*) trim(comment)
  END IF

!  IF (mp_opt > 0) THEN
!    CALL mpexit(outerr)
!  END IF

  STOP
END SUBROUTINE arpsstop
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE GETUNIT                    ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE getunit( nunit )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Find a free FORTRAN I/O unit from a list and return that unit.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  4/21/93
!
!  MODIFICATION HISTORY:
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  OUTPUT:
!
!  nunit   A free fortran I/O unit number.
!
!-----------------------------------------------------------------------
!
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nunit

  LOGICAL :: used

  INTEGER :: list(30), nfree
  SAVE list, nfree
  DATA list /10,11,12,13,14,15,16,17,18,19,                             &
             20,21,22,23,24,25,26,27,28,29,                             &
             30,31,32,33,34,35,36,37,38,39/
  DATA nfree /30/

  INCLUDE 'mp.inc'          ! Message passing parameters.

!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  5    IF( nfree < 1) THEN
    IF (myproc == 0) WRITE(6,'(1x,a,a)')  &
        'No more unit number is available from the list. ',             &
        'Job stopped in GETUNIT.'
    CALL arpsstop('arpsstop called from GETINIT out of file numbers',1)
  END IF

  nunit = list(nfree)

  nfree = nfree-1

  INQUIRE( UNIT=nunit, OPENED=used)
  IF( used ) GO TO 5

  IF (myproc == 0) WRITE(6,'(1x,a,i3,a)') 'Fortran I/O unit ',nunit,  &
       ' picked from the free list.'

  RETURN

!##################################################################
!##################################################################
!######                                                      ######
!######                   ENTRY RETUNIT                      ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!
  ENTRY retunit( nunit )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Return a freed unit to the list.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  4/21/93
!
!  MODIFICATION HISTORY:
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!  nunit   A freed fortran I/O unit number to be returned.
!
!-----------------------------------------------------------------------
!


  INQUIRE( UNIT=nunit, OPENED=used)
  IF( used ) RETURN

  nfree = nfree + 1
  IF( nfree <= 30 ) list( nfree ) = nunit
  nfree = MIN( nfree, 30)
  IF (myproc == 0 ) WRITE(6,'(1x,a,i3,a)') 'Fortran I/O unit ',nunit,  &
       ' returned to the free list.'

  RETURN
END SUBROUTINE getunit

!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE BINREAD                    ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE binread(nx,ny,nz,nzsoil,nstyps,grdbas,inch,time,x,y,z,zp,    &
           zpsoil,uprt, vprt, wprt, ptprt, pprt,                        &
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
           qvprt, polprt,qc, qr, qi, qs, qh, pol,tke,kmh,kmv,                      &
           ubar, vbar, wbar, ptbar, pbar, rhobar, qvbar,polbar,                &
           soiltyp,stypfrct,vegtyp,lai,roufns,veg,                      &
           tsoil,qsoil,wetcanp,snowdpth,                                &
           raing,rainc,prcrate,                                         &
           radfrc,radsw,rnflx,radswnet,radlwin,                         &
           usflx,vsflx,ptsflx,qvsflx,polsflx,pol_source,                 &
		   pol_sed,pol_imp,pol_surf,polsflx_3d,&
		   dudt,dvdt,dwdt,dpdt,dtdt,dqdt,dcdt,&
                   n_veg_layer,n_species_max,&
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
           ireturn)

!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Read in binary data set created by ARPS using history dump format
!  No. 1.
!  All data read in are located at the original staggered grid points
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  2/27/92.
!
!  MODIFICATION HISTORY:
!
!  6/08/92
!  Added full documentation (K. Brewster)
!
!  7/14/92 (K. Brewster)
!  Added runname, comment and version number reading
!
!  8/20/92 (M. Xue)
!  Added data reading of computational z coordinate array z.
!
!  4/23/93 (M. Xue)
!  New data format.
!
!  02/06/95 (Y. Liu)
!  Added map projection parameters into the binary dumping
!
!  03/26/96 (G. Bassett)
!  Backwards compatibility added for ARPS 3.2 and ARPS 4.0 binary
!  history dump formats.
!
!  12/09/1998 (Donghai Wang)
!  Added the snow cover.
!
!  05/15/2002 (J. Brotzge)
!  Added additional variables to allow for multiple soil schemes  
!
!  1 June 2002 Eric Kemp
!  Bug fixes for new soil variables.
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!    nzsoil   Number of grid points in the soil  
!
!    grdbas   Data read flag.
!             =1, only grid and base state arrays will be read
!             =0, all arrays will be read based on data
!                 parameter setting.
!    inch     Channel number for binary reading.
!             This channel must be opened for unformatted reading
!             by the calling routine.
!
!  OUTPUT:
!
!    time     Time in seconds of data read from "filename"
!
!    x        x coordinate of grid points in physical/comp. space (m)
!    y        y coordinate of grid points in physical/comp. space (m)
!    z        z coordinate of grid points in computational space (m)
!    zp       z coordinate of grid points in physical space (m)
!    zpsoil   z coordinate of grid points in the soil (m)  
!
!    uprt     x component of perturbation velocity (m/s)
!    vprt     y component of perturbation velocity (m/s)
!    wprt     Vertical component of perturbation velocity in
!             Cartesian coordinates (m/s).
!    ptprt    Perturbation potential temperature (K)
!    pprt     Perturbation pressure (Pascal)
!
!    qvprt    Perturbation water vapor mixing ratio (kg/kg)
!    qc       Cloud water mixing ratio (kg/kg)
!    qr       Rainwater mixing ratio (kg/kg)
!    qi       Cloud ice mixing ratio (kg/kg)
!    qs       Snow mixing ratio (kg/kg)
!    qh       Hail mixing ratio (kg/kg)
!    tke      Turbulent Kinetic Energy ((m/s)**2)
!
!    kmh      Horizontal turb. mixing coef. for momentum ( m**2/s )
!    kmv      Vertical turb. mixing coef. for momentum ( m**2/s )
!
!    ubar     Base state x velocity component (m/s)
!    vbar     Base state y velocity component (m/s)
!    wbar     Base state z velocity component (m/s)
!    ptbar    Base state potential temperature (K)
!    pbar     Base state pressure (Pascal)
!    rhobar   Base state air density (kg/m**3)
!    qvbar    Base state water vapor mixing ratio (kg/kg)
!
!    soiltyp  Soil type
!    stypfrct  Soil type fraction
!    vegtyp   Vegetation type
!    lai      Leaf Area Index
!    roufns   Surface roughness
!    veg      Vegetation fraction
!
!    tsoil    Soil temperature (K)
!    qsoil    Soil moisture (m**3/m**3) 
!    wetcanp  Canopy water amount
!
!    raing    Grid supersaturation rain
!    rainc    Cumulus convective rain
!    prcrate  Precipitation rates
!
!    radfrc   Radiation forcing (K/s)
!    radsw    Solar radiation reaching the surface
!    rnflx    Net radiation flux absorbed by surface
!    radswnet Net shortwave radiation
!    radlwin  Incoming longwave radiation
!
!    usflx    Surface flux of u-momentum (kg/(m*s**2))
!    vsflx    Surface flux of v-momentum (kg/(m*s**2))
!    ptsflx   Surface heat flux (K*kg/(m**2 * s ))
!    qvsflx   Surface moisture flux of (kg/(m**2 * s))
!
!    ireturn  Return status indicator
!             =0, successful read of all data
!             =1, error reading data
!             =2, end-of-file reached during read attempt
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx,ny,nz          ! Number of grid points in 3 directions
  INTEGER :: nzsoil            ! Number of grid points in the soil  

  REAL :: x     (nx)           ! x-coord. of the physical and compu
                               ! -tational grid. Defined at u-point(m).
  REAL :: y     (ny)           ! y-coord. of the physical and compu
                               ! -tational grid. Defined at v-point(m).
  REAL :: z     (nz)           ! z-coord. of the computational grid.
                               ! Defined at w-point on the staggered
                               ! grid(m).
  REAL :: zp    (nx,ny,nz)     ! Physical height coordinate defined at
                               ! w-point of the staggered grid(m).
  REAL :: zpsoil(nx,ny,nzsoil) ! Physical height coordinate defined at
                               ! w-point of the soil (m)  


  INTEGER :: grdbas            ! Data read flag.
  INTEGER :: inch              ! Channel number for binary reading
  REAL :: time                 ! Time in seconds of data read
                               ! from "filename"

  REAL :: uprt  (nx,ny,nz)     ! Perturbation u-velocity (m/s)
  REAL :: vprt  (nx,ny,nz)     ! Perturbation v-velocity (m/s)
  REAL :: wprt  (nx,ny,nz)     ! Perturbation w-velocity (m/s)
  REAL :: ptprt (nx,ny,nz)     ! Perturbation potential temperature (K)
  REAL :: pprt  (nx,ny,nz)     ! Perturbation pressure (Pascal)

  REAL :: qvprt (nx,ny,nz)     ! Perturbation water vapor mixing
                               ! ratio (kg/kg)
  REAL :: qc    (nx,ny,nz)     ! Cloud water mixing ratio (kg/kg)
  REAL :: qr    (nx,ny,nz)     ! Rain water mixing ratio (kg/kg)
  REAL :: qi    (nx,ny,nz)     ! Cloud ice mixing ratio (kg/kg)
  REAL :: qs    (nx,ny,nz)     ! Snow mixing ratio (kg/kg)
  REAL :: qh    (nx,ny,nz)     ! Hail mixing ratio (kg/kg)
  REAL :: tke  (nx,ny,nz)      ! Turbulent Kinetic Energy ((m/s)**2)
  REAL :: kmh   (nx,ny,nz)     ! Horizontal turb. mixing coef. for
                               ! momentum. ( m**2/s )
  REAL :: kmv   (nx,ny,nz)     ! Vertical turb. mixing coef. for
                               ! momentum. ( m**2/s )

  REAL :: ubar  (nx,ny,nz)     ! Base state u-velocity (m/s)
  REAL :: vbar  (nx,ny,nz)     ! Base state v-velocity (m/s)
  REAL :: wbar  (nx,ny,nz)     ! Base state w-velocity (m/s)
  REAL :: ptbar (nx,ny,nz)     ! Base state potential temperature (K)
  REAL :: pbar  (nx,ny,nz)     ! Base state pressure (Pascal)
  REAL :: rhobar(nx,ny,nz)     ! Base state air density (kg/m**3)
  REAL :: qvbar (nx,ny,nz)     ! Base state water vapor mixing ratio
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
  REAL :: polprt(nx,ny,nz)      ! perturbation pollen concentration (grain/m**3)
  REAL :: pol   (nx,ny,nz)      ! Pollen concentration (grain/m**3)
  REAL :: polbar (nx,ny,nz)     ! Base state pollen concentration (grain/m**3)
  REAL :: polsflx(nx,ny)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: polsflx_3d(nx,ny,nz)        ! Surface pollen flux (grain/(m**2*s))
  REAL :: pol_source(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)
  REAL :: pol_sed(nx,ny,nz)    ! pollen deposition by sedimentation on vegetation (grain/m**3/s)
  REAL :: pol_imp(nx,ny,nz)    ! pollen deposition by impaction on vegetation (grain/m**3/s)
  REAL :: pol_surf(nx,ny)    ! pollen ground deposition (grain/m**3/s)
  REAL :: dudt(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)
  REAL :: dvdt(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)
  REAL :: dwdt(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)
  REAL :: dpdt(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)
  REAL :: dtdt(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)
  REAL :: dqdt(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)
  REAL :: dcdt(nx,ny,nz)    ! pollen source intensity (grain/m**3/s)

  REAL, ALLOCATABLE :: temp2d(:,:),temp3d(:,:,:),temp5d(:,:,:,:,:)
  INTEGER :: n_veg_layer,n_species_max,n_leaf_type,n_leaf_age
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------

  INTEGER :: nstyps                    ! Number of soil type
  INTEGER :: soiltyp(nx,ny,nstyps)     ! Soil type
  REAL :: stypfrct(nx,ny,nstyps)    ! Soil type fraction
  INTEGER :: vegtyp(nx,ny)             ! Vegetation type
  REAL :: lai    (nx,ny)            ! Leaf Area Index
  REAL :: roufns (nx,ny)            ! Surface roughness
  REAL :: veg    (nx,ny)            ! Vegetation fraction

  REAL :: tsoil  (nx,ny,nzsoil,0:nstyps) ! Soil temperature (K)
  REAL :: qsoil  (nx,ny,nzsoil,0:nstyps) ! Soil moisture (m**3/m**3) 
  REAL :: wetcanp(nx,ny,0:nstyps)      ! Canopy water amount
  REAL :: snowdpth(nx,ny)              ! Snow depth (m)

  REAL :: raing(nx,ny)         ! Grid supersaturation rain
  REAL :: rainc(nx,ny)         ! Cumulus convective rain
  REAL :: prcrate(nx,ny,4)     ! precipitation rate (kg/(m**2*s))
                               ! prcrate(1,1,1) = total precip. rate
                               ! prcrate(1,1,2) = grid scale precip. rate
                               ! prcrate(1,1,3) = cumulus precip. rate
                               ! prcrate(1,1,4) = microphysics precip. rate

  REAL :: radfrc(nx,ny,nz)     ! Radiation forcing (K/s)
  REAL :: radsw (nx,ny)        ! Solar radiation reaching the surface
  REAL :: rnflx (nx,ny)        ! Net radiation flux absorbed by surface
  REAL :: radswnet(nx,ny)      ! Net shortwave radiation
  REAL :: radlwin(nx,ny)       ! Incoming longwave radiation

  REAL :: usflx (nx,ny)        ! Surface flux of u-momentum (kg/(m*s**2))
  REAL :: vsflx (nx,ny)        ! Surface flux of v-momentum (kg/(m*s**2))
  REAL :: ptsflx(nx,ny)        ! Surface heat flux (K*kg/(m**2*s))
  REAL :: qvsflx(nx,ny)        ! Surface moisture flux (kg/(m**2*s))

  INTEGER :: ireturn           ! Return status indicator
!
!-----------------------------------------------------------------------
!
!  Parameters describing routine that wrote the gridded data
!
!-----------------------------------------------------------------------
!
! 06/28/2002 Zuwen He
!
! fmtver??: to label each data a version. 
! intver??: an integer to allow faster comparison than fmtver??, 
!           which are strings. 
!
! Verion 5.00: significant change in soil variables since version 4.10. 
! 
  CHARACTER (LEN=40) :: fmtver320,fmtver400,fmtver410,fmtver500
  INTEGER  :: intver,intver320,intver400,intver410,intver500

  PARAMETER (fmtver320='003.20 Binary Data',intver320=320)
  PARAMETER (fmtver400='004.00 Binary Data',intver400=400)
  PARAMETER (fmtver410='004.10 Binary Data',intver410=410)
  PARAMETER (fmtver500='005.00 Binary Data',intver500=500)   

  CHARACTER (LEN=40) :: fmtverin
!
  CHARACTER (LEN=10) :: tmunit
!
!-----------------------------------------------------------------------
!
!  Misc. local variables
!
!-----------------------------------------------------------------------
!
  INTEGER :: lchanl
  PARAMETER (lchanl=6)      ! Channel number for formatted printing.

  INTEGER :: i,j,k,is
  INTEGER :: nstyp1
  CHARACTER (LEN=12) :: label
  CHARACTER (LEN=9) :: label2
  INTEGER :: nxin,nyin,nzin,nzsoilin
  INTEGER :: bgrdin,bbasin,bvarin,bicein,btkein,btrbin
  INTEGER :: idummy

  REAL(4) :: rdummy
  REAL(4) :: umove4,   vmove4
  REAL(4) :: xgrdorg4, ygrdorg4
  REAL(4) :: trulat14, trulat24, trulon4
  REAL(4) :: sclfct4
  REAL(4) :: tstop4,   thisdmp4
  REAL(4) :: latitud4, ctrlat4,  ctrlon4

  REAL(4), ALLOCATABLE :: invar1d(:)
  REAL(4), ALLOCATABLE :: invar2d(:,:)
  REAL(4), ALLOCATABLE :: invar3d(:,:,:)
  REAL(4), ALLOCATABLE :: invar3dsoil(:,:,:)
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'indtflg.inc'
  INCLUDE 'globcst.inc'
  INCLUDE 'grid.inc'          ! Grid & map parameters.
  INCLUDE 'mp.inc'            ! mpi parameters.
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
  INCLUDE 'pollen.inc'
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  ALLOCATE(invar1d(MAX(nx,ny,nz)), STAT = idummy)
  CALL check_alloc_status(idummy, "BINREAD:invar1d")
  ALLOCATE(invar2d(nx,ny),         STAT = idummy)
  CALL check_alloc_status(idummy, "BINREAD:invar2d")
  ALLOCATE(invar3d(nx,ny,nz),      STAT = idummy)
  CALL check_alloc_status(idummy, "BINREAD:invar3d")
  ALLOCATE(invar3dsoil(nx,ny,nzsoil), STAT = idummy)
  CALL check_alloc_status(idummy, "BINREAD:invar3dsoil")
!
!-----------------------------------------------------------------------
!
!  Read header info
!
!-----------------------------------------------------------------------
!
  READ(inch,ERR=110,END=120) fmtverin

  IF (fmtverin == fmtver320) THEN 
    intver=intver320
  ELSE IF (fmtverin == fmtver400) THEN 
    intver=intver400
  ELSE IF (fmtverin == fmtver410) THEN 
    intver=intver410
  ELSE IF (fmtverin == fmtver500) THEN 
    intver=intver500
  ELSE 
    IF (myproc == 0) WRITE(6,'(/1x,a,a,a/)')                        &
        'Incoming data format, fmtverin=',fmtverin,                 & 
        ', not found. The Job stopped.'
    CALL arpsstop('arpstop called from binread. ',1)
  END IF 

  IF (myproc == 0) WRITE(6,'(/1x,a,a/)')                        &
      'Incoming data format, fmtverin=',fmtverin

  READ(inch,ERR=110,END=120) runname
  READ(inch,ERR=110,END=120) nocmnt
  IF( nocmnt > 0 ) THEN
    DO i=1,nocmnt
      READ(inch,ERR=110,END=120) cmnt(i)
    END DO
  END IF

  IF (myproc == 0)  &
     WRITE(6,'(//''  THE NAME OF THIS RUN IS:  '',A//)') runname

  IF( nocmnt > 0 ) THEN
    IF(myproc == 0)THEN
      DO i=1,nocmnt
        WRITE(6,'(1x,a)') cmnt(i)
      END DO
    END IF
  END IF

  READ(inch,ERR=110,END=120) rdummy,tmunit
  time = rdummy
!
!-----------------------------------------------------------------------
!
!  Get dimensions of data in binary file and check against
!  the dimensions passed to BINREAD
!
!-----------------------------------------------------------------------
!
  IF (intver <= intver410) THEN 

    READ(inch,ERR=110,END=120) nxin, nyin, nzin
    nzsoilin = 2  ! for version prior to 410, it is a two-layer soil model

  ELSE IF (intver >= intver500) THEN 

    READ(inch,ERR=110,END=120) nxin, nyin, nzin,nzsoilin

  END IF 
!
! Data validation: dimensions 
!
  IF( nxin /= nx .OR. nyin /= ny .OR. nzin /= nz) THEN
    IF(myproc == 0)THEN
      WRITE(6,'(1x,a)')                                                   &
         ' Dimensions in BINREAD inconsistent with data.'
      WRITE(6,'(1x,a,3I15)') ' Read were: ', nxin, nyin, nzin
      WRITE(6,'(1x,a,3I15)') ' Expected:  ', nx, ny, nz
      WRITE(6,'(1x,a)')      ' Program aborted in BINREAD.'
    END IF
    CALL arpsstop('arpstop called from binread nx-ny-nz read ',1)
  END IF
 
  IF(nzsoilin /= nzsoil) THEN

    IF (intver <= intver410) THEN 
      IF(myproc == 0) WRITE(6,'(1x,a,a/,2(1x,a/))')           & 
        ' The incoming data version is ', fmtverin,            & 
        ' In the input file, nzsoil must be set to 2. ',       & 
        ' Program aborted in BINREAD.'

    ELSE IF (intver >= intver500) THEN 

      IF(myproc == 0)THEN
        WRITE(6,'(1x,a)') & 
                ' Dimensions in BINREAD inconsistent with data.'
        WRITE(6,'(1x,a,I15)') ' Read were: ', nzsoilin
        WRITE(6,'(1x,a,I15)') ' Expected:  ', nzsoil
        WRITE(6,'(1x,a)') ' Program aborted in BINREAD.'
      END IF
    END IF
    CALL arpsstop('arpstop called from binread nzsoil read ',1)

  END IF 
!
!-----------------------------------------------------------------------
!
!  Read in flags for different data groups
!
!-----------------------------------------------------------------------
!
  IF( grdbas == 1 ) THEN ! Read grid and base state arrays

    IF (myproc == 0)  &
       WRITE(lchanl,'(1x,a,f8.1,a,f8.3,a/)')                            &
             'To read grid and base state data at time ', time,         &
             ' secs = ',(time/60.),' mins.'

    READ(inch,ERR=110,END=120)                                          &
         bgrdin,bbasin,bvarin,mstin,bicein,                             &
         btrbin,idummy,idummy,landin,totin,                             &
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
         btkein,polin,idummy,mapproj,month,                            &
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
         day, year, hour, minute, second

  ELSE ! Normal data reading

    IF (myproc == 0)  &
       WRITE(lchanl,'(1x,a,f8.1,a,f8.3,a/)')'To read data for time:',      &
         time,' secs = ',(time/60.),' mins.'

    READ(inch,ERR=110,END=120)                                          &
         grdin,basin,varin,mstin,icein,                                 &
         trbin, sfcin,rainin,landin,totin,                              &
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
         tkein,polin,idummy,mapproj, month,                            &
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
         day, year, hour, minute, second

  END IF

  READ(inch,ERR=110,END=120)                                            &
                  umove4,  vmove4,  xgrdorg4,ygrdorg4,trulat14,         &
                  trulat24,trulon4, sclfct4, rdummy,  rdummy,           &
                  rdummy,  rdummy,  rdummy,  rdummy,  rdummy,           &
                  tstop4,  thisdmp4,latitud4,ctrlat4, ctrlon4

  umove = umove4
  vmove = vmove4
  xgrdorg = xgrdorg4
  ygrdorg = ygrdorg4
  trulat1 = trulat14
  trulat2 = trulat24
  trulon  = trulon4
  sclfct  = sclfct4
  tstop   = tstop4
  thisdmp = thisdmp4
  latitud = latitud4
  ctrlat  = ctrlat4
  ctrlon  = ctrlon4

  IF ( totin /= 0 ) THEN
!
!-----------------------------------------------------------------------
!
!  Read in additional parameters for ARPS history dump 4.0 or later
!  version.
!
!-----------------------------------------------------------------------
!
    READ(inch,ERR=110,END=120)                                          &
         nstyp1, prcin, radin, flxin,snowcin,                           &
         snowin,idummy,idummy,idummy,idummy,                            &
         idummy,idummy,idummy,idummy,idummy,                            &
         idummy,idummy,idummy,idummy,idummy

    IF ( nstyp1 < 1 ) THEN
      nstyp1 = 1
    END IF

    READ(inch,ERR=110,END=120)                                          &
         rdummy,rdummy,rdummy,rdummy,rdummy,                            &
         rdummy,rdummy,rdummy,rdummy,rdummy,                            &
         rdummy,rdummy,rdummy,rdummy,rdummy,                            &
         rdummy,rdummy,rdummy,rdummy,rdummy
  END IF
!
!-----------------------------------------------------------------------
!
!  Read in x, y, z and zp arrays.
!
!----------------------------------------------------------------------
!
  IF( grdin == 1 .OR. grdbas == 1 ) THEN
    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar1d(1:nx)
    x(:) = invar1d(1:nx)
    IF (myproc == 0) WRITE(lchanl,910) label,' x.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar1d(1:ny)
    y(:) = invar1d(1:ny)
    IF (myproc == 0) WRITE(lchanl,910) label,' y.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar1d(1:nz)
    z(:) = invar1d(1:nz)
    IF (myproc == 0) WRITE(lchanl,910) label,' z.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    zp(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' zp.'

    IF (intver <= intver410) THEN 
!
! nzsoil must equal to 2, 06/28/2002, Zuwen 
! assume zpsoil(,,2) is one meter below the surface. 
!
      DO j=1,ny
        DO i=1,nx
          zpsoil(i,j,1)=zp(i,j,2) 
          zpsoil(i,j,2)=zpsoil(i,j,1)-1.
        END DO 
      END DO 

      IF (myproc == 0) THEN 
        WRITE(lchanl,910) ' Assign zpsoil. '
        WRITE(lchanl,910) ' Assume zpsoil(,,1) is zp(,,2). '
        WRITE(lchanl,910) ' Assume zpsoil(,,2) is zp(,,2)-1. '
      END IF 
          
    ELSE IF (intver >= intver500) THEN 

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3dsoil
      zpsoil(:,:,:) = invar3dsoil(:,:,:)
      IF (myproc == 0)  WRITE(lchanl,910) label,' zpsoil.'

    END IF  ! intver

  END IF  ! grdin
!
!-----------------------------------------------------------------------
!
!  Read in base state fields
!
!----------------------------------------------------------------------
!
  IF( basin == 1 .OR. grdbas == 1 ) THEN

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    ubar(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' ubar.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    vbar(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' vbar.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    wbar(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' wbar.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    ptbar(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0)  WRITE(lchanl,910) label,' ptbar.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    pbar(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0)  WRITE(lchanl,910) label,' pbar.'

    IF( mstin == 1) THEN
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      qvbar(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0)  WRITE(lchanl,910) label,' qvbar.'
    END IF

!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
    IF( polin == 1) THEN
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      polbar(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0)  WRITE(lchanl,910) label,' polbar.'
    END IF
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
    IF (landin == 1) THEN

      IF (nstyp1 <= 1) THEN

        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) ((soiltyp(i,j,1),i=1,nx),j=1,ny)
        IF (myproc == 0) WRITE(lchanl,910) label,' soiltyp.'

      ELSE

        DO is=1,nstyp1
          IF (is <= nstyps) THEN
            READ(inch,ERR=110,END=120) label
            READ(inch,ERR=110,END=120) ((soiltyp(i,j,is),i=1,nx),j=1,ny)
            IF (myproc == 0)  WRITE(lchanl,910) label,' soiltyp.'
  
            READ(inch,ERR=110,END=120) label
            READ(inch,ERR=110,END=120) invar2d
            stypfrct(:,:,is) = invar2d(:,:)
            IF (myproc == 0) WRITE(lchanl,910) label,' stypfrct.'
          ELSE
            READ(inch,ERR=110,END=120) label
            IF (myproc == 0) WRITE(lchanl,910) label,'skipping soiltyp'
            READ(inch,ERR=110,END=120)
            READ(inch,ERR=110,END=120) label
            IF (myproc == 0)   &
              WRITE(lchanl,910) label,'skipping stypfrct.'
            READ(inch,ERR=110,END=120) 
          ENDIF
        END DO

      END IF

      CALL fix_stypfrct_nstyp(nx,ny,nstyp1,nstyp,stypfrct)

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) vegtyp
      IF (myproc == 0) WRITE(lchanl,910) label,' vegtyp.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      lai(:,:) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' lai.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      roufns(:,:) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' roufns.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      veg(:,:) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' veg.'

    END IF

  END IF

  IF( grdbas == 1 ) GO TO 930

  IF( varin == 1 ) THEN

    IF ( totin == 0 ) THEN
!
!-----------------------------------------------------------------------
!
!  Read in perturbations from history dump
!
!-----------------------------------------------------------------------
!
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      uprt(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' uprt.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      vprt(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' vprt.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      wprt(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' wprt.'
!
!-----------------------------------------------------------------------
!
!  Read in scalars
!
!----------------------------------------------------------------------
!
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      ptprt(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' ptprt.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      pprt(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' pprt.'

    ELSE
!
!-----------------------------------------------------------------------
!
!  Read in total values of variables from history dump
!
!----------------------------------------------------------------------
!
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      IF (myproc == 0) WRITE(lchanl,910) label,' u.'
      DO k=1,nz-1
        DO j=1,ny-1
          DO i=1,nx
            uprt(i,j,k) = invar3d(i,j,k) - ubar(i,j,k)
          END DO
        END DO
      END DO

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      IF (myproc == 0) WRITE(lchanl,910) label,' v.'
      DO k=1,nz-1
        DO j=1,ny
          DO i=1,nx-1
            vprt(i,j,k) = invar3d(i,j,k) - vbar(i,j,k)
          END DO
        END DO
      END DO

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      wprt(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' w.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      IF (myproc == 0) WRITE(lchanl,910) label,' pt.'
      DO k=1,nz-1
        DO j=1,ny-1
          DO i=1,nx-1
            ptprt(i,j,k) = invar3d(i,j,k) - ptbar(i,j,k)
          END DO
        END DO
      END DO

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      IF (myproc == 0) WRITE(lchanl,910) label,' p.'
      DO k=1,nz-1
        DO j=1,ny-1
          DO i=1,nx-1
            pprt(i,j,k) = invar3d(i,j,k) - pbar(i,j,k)
          END DO
        END DO
      END DO

    END IF

  END IF
!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
  IF( polin == 1 ) THEN

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d

    IF ( totin == 0 ) THEN
      IF (myproc == 0) WRITE(lchanl,910) label,' polprt.'
      polprt(:,:,:) = invar3d(:,:,:)
    ELSE
      IF (myproc == 0) WRITE(lchanl,910) label,' pol.'
      DO k=1,nz-1
        DO j=1,ny-1
          DO i=1,nx-1
            polprt(i,j,k) = invar3d(i,j,k) - polbar(i,j,k)
          END DO
        END DO
      END DO
    END IF
    pol(:,:,:) = polprt(:,:,:)+polbar(:,:,:)

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    pol_source(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' pol_source.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    pol_sed(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' pol_sed.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    pol_imp(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' pol_imp.'

!    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) label2
    READ(inch,ERR=110,END=120) invar3d
    dudt(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' dudt.'

!    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) label2
    READ(inch,ERR=110,END=120) invar3d
    dvdt(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' dvdt.'

!    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) label2
    READ(inch,ERR=110,END=120) invar3d
    dwdt(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' dwdt.'

!    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) label2
    READ(inch,ERR=110,END=120) invar3d
    dpdt(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' dpdt.'

!    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) label2
    READ(inch,ERR=110,END=120) invar3d
    dtdt(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' dtdt.'

!    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) label2
    READ(inch,ERR=110,END=120) invar3d
    dqdt(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' dqdt.'

!    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) label2
    READ(inch,ERR=110,END=120) invar3d
    dcdt(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' dcdt.'

  END IF
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
!
!-----------------------------------------------------------------------
!
!  Read in moisture variables
!
!-----------------------------------------------------------------------
!
  IF( mstin == 1 ) THEN

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d

    IF ( totin == 0 ) THEN
      IF (myproc == 0) WRITE(lchanl,910) label,' qvprt.'
      qvprt(:,:,:) = invar3d(:,:,:)
    ELSE
      IF (myproc == 0) WRITE(lchanl,910) label,' qv.'
      DO k=1,nz-1
        DO j=1,ny-1
          DO i=1,nx-1
            qvprt(i,j,k) = invar3d(i,j,k) - qvbar(i,j,k)
          END DO
        END DO
      END DO
    END IF

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    qc(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' qc.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    qr(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' qr.'

    IF( rainin == 1 ) THEN
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      raing(:,:) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' raing.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      rainc(:,:) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' rainc.'
    END IF

    IF( prcin == 1 ) THEN
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      prcrate(:,:,1) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' prcrate1.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      prcrate(:,:,2) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' prcrate2.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      prcrate(:,:,3) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' prcrate3.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      prcrate(:,:,4) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' prcrate4.'
    END IF

    IF( icein == 1 ) THEN

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      qi(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' qi.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      qs(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' qs.'

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      qh(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' qh.'

    END IF
  END IF

  IF( tkein == 1 ) THEN

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    tke(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' tke.'

  END IF

  IF( trbin == 1 ) THEN

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    kmh(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' kmh.'

    IF ( intver >= intver410 ) THEN

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar3d
      kmv(:,:,:) = invar3d(:,:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' kmv.'

    END IF ! intver

  END IF

  IF( sfcin == 1 ) THEN

!---------------------------------------------------------------------------
! MODIF SYLVAIN MUSICA
!---------------------------------------------------------------------------
        n_leaf_type=12
        n_leaf_age=3

        ALLOCATE(temp2d(nx,ny))
        ALLOCATE(temp3d(nx,ny,nzsoil))
        ALLOCATE(temp5d(nx,ny,n_veg_layer,n_species_max,n_leaf_type))
        
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp5D
        !t_leaf_3D=temp5D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' t_leaf_3D.'
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp5D
        !t_trunk_in_3D=temp5D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' t_trunk_in_3D.'
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp5D
        !gsw_leaf_3D=temp5D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' gsw_leaf_3D.'
        
        DEALLOCATE(temp5d)
        ALLOCATE(temp5d(nx,ny,n_veg_layer,n_species_max,n_leaf_age))
        
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp5D
        !p_wet_leaf_3D=temp5D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' p_wet_leaf_3D.'
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp5D
        !canopy_water_storage_3D=temp5D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' canopy_water_storage_3D.'
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp3D
        !h_soil_3D=temp3D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' h_soil_3D.'
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp2D
        !t_soil_deep_3D=temp2D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' t_soil_deep_3D.'
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp2D
        !runoff_3D=temp2D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' runoff_3D.'
        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) temp2D
        !t_acclim_3D=temp2D !double precision
        IF (myproc == 0) WRITE(lchanl,910) label,' t_acclim_3D.'
        
        DEALLOCATE(temp2d,temp3d,temp5d)    
      
!---------------------------------------------------------------------------
! FIN MODIF SYLVAIN MUSICA
!---------------------------------------------------------------------------

    IF (nstyp1 <= 1) THEN

      IF (intver <= intver410) THEN 

        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) invar2d
        tsoil(:,:,1,0) = invar2d(:,:)
        IF (myproc == 0) WRITE(lchanl,910) label,' tsfc.'

        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) invar2d
        tsoil(:,:,2,0) = invar2d(:,:)
        IF (myproc == 0) WRITE(lchanl,910) label,' tsoil.'

        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) invar2d
        qsoil(:,:,1,0) = invar2d(:,:)
        IF (myproc == 0) WRITE(lchanl,910) label,' wetsfc.'

        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) invar2d
        qsoil(:,:,2,0) = invar2d(:,:)
        IF (myproc == 0) WRITE(lchanl,910) label,' wetdp.'

      ELSE IF (intver >= intver500) THEN 

        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) invar3dsoil
        tsoil(:,:,:,0) = invar3dsoil(:,:,:)
        IF (myproc == 0) WRITE(lchanl,910) label,' tsoil.'

        READ(inch,ERR=110,END=120) label
        READ(inch,ERR=110,END=120) invar3dsoil
        qsoil(:,:,:,0) = invar3dsoil(:,:,:)
        IF (myproc == 0) WRITE(lchanl,910) label,' qsoil.'

      END IF  ! intver

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      wetcanp(:,:,0) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' wetcanp.'

    ELSE

      DO is=0,nstyp1
        IF (is <= nstyps) THEN

          IF (intver <= intver410) THEN 

            READ(inch,ERR=110,END=120) label
            READ(inch,ERR=110,END=120) invar2d
            tsoil(:,:,1,is) = invar2d(:,:)
            IF (myproc == 0) WRITE(lchanl,910) label,' tsfc.'
  
            READ(inch,ERR=110,END=120) label
            READ(inch,ERR=110,END=120) invar2d
            tsoil(:,:,2,is) = invar2d(:,:)
            IF (myproc == 0) WRITE(lchanl,910) label,' tsoil.'
  
            READ(inch,ERR=110,END=120) label
            READ(inch,ERR=110,END=120) invar2d
            qsoil(:,:,1,is) = invar2d(:,:)
            IF (myproc == 0) WRITE(lchanl,910) label,' wetsfc.'

            READ(inch,ERR=110,END=120) label
            READ(inch,ERR=110,END=120) invar2d
            tsoil(:,:,2,is) = invar2d(:,:)
            IF (myproc == 0) WRITE(lchanl,910) label,' wetdp.'

          ELSE IF (intver >= intver500) THEN 

            READ(inch,ERR=110,END=120) label
            READ(inch,ERR=110,END=120) invar3dsoil
            tsoil(:,:,:,is) = invar3dsoil(:,:,:)
            IF (myproc == 0) WRITE(lchanl,910) label,' tsoil.'
  
            READ(inch,ERR=110,END=120) label
            READ(inch,ERR=110,END=120) invar3dsoil
            qsoil(:,:,:,is) = invar3dsoil(:,:,:)
            IF (myproc == 0) WRITE(lchanl,910) label,' qsoil.'

          END IF  ! intver

          READ(inch,ERR=110,END=120) label
          READ(inch,ERR=110,END=120) invar2d
          wetcanp(:,:,is) = invar2d(:,:)
          IF (myproc == 0) WRITE(lchanl,910) label,' wetcanp.'

        ELSE

          READ(inch,ERR=110,END=120) label
          READ(inch,ERR=110,END=120)
          IF (myproc == 0)  &
             WRITE(lchanl,910) label,'skipping tsoil.'

          READ(inch,ERR=110,END=120) label
          READ(inch,ERR=110,END=120)
          IF (myproc == 0)  &
             WRITE(lchanl,910) label,'skipping qsoil.'

          READ(inch,ERR=110,END=120) label
          READ(inch,ERR=110,END=120)
          IF (myproc == 0)  &
             WRITE(lchanl,910) label,'skipping wetcanp.'

        ENDIF

      END DO

    END IF

    CALL fix_soil_nstyp(nx,ny,nzsoil,nstyp1,nstyp,tsoil,qsoil,wetcanp)

    IF (snowcin == 1) THEN
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120)
      IF (myproc == 0) WRITE(lchanl,910) label,' snowcvr -- discarding.'
    END IF

    IF (snowin == 1) THEN
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      snowdpth(:,:) = invar2d(:,:)
      IF (myproc == 0) WRITE(lchanl,910) label,' snowdpth.'
    END IF

  END IF

  IF( radin == 1 ) THEN

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar3d
    radfrc(:,:,:) = invar3d(:,:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' radfrc.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar2d
    radsw(:,:) = invar2d(:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' radsw.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar2d
    rnflx(:,:) = invar2d(:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' rnflx.'

    IF (intver <= intver410) THEN 
!
! 06/28/2002 Zuwen He
!
! Do not know how to initialized radswnet, radlwin, yet, 
! at this moment. 
!
      radswnet = 0. 
      radlwin = 0. 

    ELSE IF (intver >= intver500) THEN 

      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      radswnet(:,:) = invar2d(:,:)
      WRITE(lchanl,910) label,' radswnet.'
  
      READ(inch,ERR=110,END=120) label
      READ(inch,ERR=110,END=120) invar2d
      radlwin(:,:) = invar2d(:,:)
      WRITE(lchanl,910) label,' radlwin.'

    END IF  ! intver 

  END IF

  IF( flxin == 1 ) THEN

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar2d
    usflx(:,:) = invar2d(:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' usflx.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar2d
    vsflx(:,:) = invar2d(:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' vsflx.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar2d
    ptsflx(:,:) = invar2d(:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' ptsflx.'

    READ(inch,ERR=110,END=120) label
    READ(inch,ERR=110,END=120) invar2d
    qvsflx(:,:) = invar2d(:,:)
    IF (myproc == 0) WRITE(lchanl,910) label,' qvsflx.'

!-----------------------------------------------------------------------
!
!  Modif Sylvain
!  
!-----------------------------------------------------------------------
    IF( polin == 1 ) THEN
		READ(inch,ERR=110,END=120) label
		READ(inch,ERR=110,END=120) invar2d
		polsflx(:,:) = invar2d(:,:)
		IF (myproc == 0) WRITE(lchanl,910) label,' polsflx.'

                READ(inch,ERR=110,END=120) label
                READ(inch,ERR=110,END=120) invar3d
                polsflx_3d(:,:,:) = invar3d(:,:,:)
                IF (myproc == 0) WRITE(lchanl,910) label,' polsflx_3d.'

		READ(inch,ERR=110,END=120) label
		READ(inch,ERR=110,END=120) invar2d
		pol_surf(:,:) = invar2d(:,:)
		IF (myproc == 0) WRITE(lchanl,910) label,' pol_surf.'
	END IF
!-----------------------------------------------------------------------
!
!  Fin modif
!  
!-----------------------------------------------------------------------
  END IF

  910   FORMAT(1X,'Field ',a12,' was read into array',a)

!
!-----------------------------------------------------------------------
!
!  Friendly exit message
!
!----------------------------------------------------------------------
!
  930   CONTINUE

  IF (myproc == 0)  WRITE(6,'(/a,F8.1,a/)')                             &
      ' Data at time=', time/60,' (min) were successfully read.'

  DEALLOCATE(invar1d, STAT = idummy)
  DEALLOCATE(invar2d, STAT = idummy)
  DEALLOCATE(invar3d, STAT = idummy)
  DEALLOCATE(invar3dsoil, STAT = idummy)

  ireturn = 0

  RETURN
!
!-----------------------------------------------------------------------
!
!  Error during read
!
!----------------------------------------------------------------------
!

  110   CONTINUE
  WRITE(6,'(/a/)') ' Error reading data in BINREAD'
  ireturn=1
  RETURN
!
!-----------------------------------------------------------------------
!
!  End-of-file during read
!
!----------------------------------------------------------------------
!

  120   CONTINUE
  WRITE(6,'(/a/)') ' End of file reached in BINREAD'
  ireturn=2
  RETURN
END SUBROUTINE binread

!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE A3DMAX0LCL                 ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE a3dmax0lcl(a,m1,m2,i1,i2,n1,n2,j1,j2,l1,l2,k1,k2,            &
           amax,amin)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Find the maximum and minimum of a 3-D array, a, in a specified
!  subdomain but only on the local processor when running message
!  passing version.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  10/01/91.
!
!  MODIFICATION HISTORY:
!
!  5/06/92 (M. Xue)
!  Added full documentation.
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    a        A 3-D array whose max. and min. values are sought here.
!
!    m1,m2    i-index of array, a.
!    i1,i2    i-index defining a subdomain of array, a, where
!             the max. and min. of the array is sought
!
!    n1,n2    j-index of array, a.
!    j1,j2    j-index defining a subdomain of array, a, where
!             the max. and min. of the array is sought
!
!    l1,l2    k-index of array, a.
!    k1,k2    k-index defining a subdomain of array, a, where
!             the max. and min. of the array is sought
!
!
!  OUTPUT:
!
!    amax     The maximum value of an array, a, in a specified
!             subdomain.
!    amin     The minimum value of an array, a, in a specified
!             subdomain.
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: m1,n1,l1,m2,n2,l2
  REAL :: a(m1:m2,n1:n2,l1:l2)

  REAL :: amin, amax
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i1,i2,j1,j2,k1,k2,i,j,k
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  amax=a(i1,j1,k1)

  DO k=k1,k2
    DO j=j1,j2
      DO i=i1,i2
        amax = MAX(amax, a(i,j,k))
      END DO
    END DO
  END DO

  amin=a(i1,j1,k1)

  DO k=k1,k2
    DO j=j1,j2
      DO i=i1,i2
        amin = MIN(amin, a(i,j,k))
      END DO
    END DO
  END DO

  RETURN
END SUBROUTINE a3dmax0lcl

!
!##################################################################
!##################################################################
!######                                                      ######
!######              SUBROUTINE FIX_SOIL_NSTYP               ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################

SUBROUTINE fix_soil_nstyp(nx,ny,nzsoil,nstypin,nstyp,                   &
                          tsoil,qsoil,wetcanp)
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Adjust soil variables if nstyp differs between what is defined in 
!  ARPS and what is in the data file.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Gene Bassett
!  2000/08/11
!
!  MODIFICATION HISTORY:
!
!  ???
!  Soil variable update
!
!  12 June 2002 (Eric Kemp)
!  Bug fix for looping through tsoil,qsoil
!  
!-----------------------------------------------------------------------
!
!  INPUT:
!
!  nx
!  ny
!  nstypin      Number of soil types in the data to be imported
!  nstyp        Number of soil types to use in the arps
!
!  INPUT/OUTPUT:
!
!  tsoil        Soil temperature (K)
!  qsoil        Soil moisture (m**3/m**3) 
!  wetcanp      Canopy water amount
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER :: nx
  INTEGER :: ny
  INTEGER :: nzsoil 
  INTEGER :: nstypin,nstyp

  REAL :: tsoil  (nx,ny,nzsoil,0:nstyp) ! Soil temperature (K)
  REAL :: qsoil  (nx,ny,nzsoil,0:nstyp) ! Soil moisture (m**3/m**3) 
  REAL :: wetcanp(nx,ny,       0:nstyp) ! Canopy water amount 
 
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------

  INTEGER :: i,j,k,is

!-----------------------------------------------------------------------
!
!  Include file:
!
!-----------------------------------------------------------------------

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

!-----------------------------------------------------------------------
!
! Only one soil type, use average values.
!
!-----------------------------------------------------------------------

!modif sylvain
!  IF ( nstypin == 1 ) THEN
!    DO k = 1,nzsoil
!      DO j = 1,ny-1
!        DO i = 1,nx-1
!          tsoil (i,j,k,1) = tsoil (i,j,k,0) 
!          qsoil (i,j,k,1) = qsoil (i,j,k,0) 
!        END DO
!      END DO
!    END DO
!    DO j = 1,ny-1
!      DO i = 1,nx-1
!        wetcanp (i,j,1) = wetcanp (i,j,0) 
!      END DO
!    END DO
!  END IF
! fin modif

!-----------------------------------------------------------------------
!
! Use average values for soil types beyond that provided in the data.
!
!-----------------------------------------------------------------------

  IF ( nstypin < nstyp ) THEN
    DO is=nstypin+1,nstyp
      DO k = 1,nzsoil
        DO j = 1,ny-1
          DO i = 1,nx-1
            tsoil (i,j,k,is) = tsoil (i,j,k,0) 
            qsoil (i,j,k,is) = qsoil (i,j,k,0) 
          END DO
        END DO
      END DO
      DO j = 1,ny-1
        DO i = 1,nx-1
          wetcanp (i,j,is) = wetcanp (i,j,0) 
        END DO
      END DO
    ENDDO
  END IF

!  GENE, WHAT IS THIS??????  6/03/02 DBW
!     tsoil (1:nx-1,1:ny-1,1:nzsoil-1,is) = tsoil (1:nx-1,1:ny-1, & 
!            1:nzsoil-1,0)
!     qsoil (1:nx-1,1:ny-1,1:nzsoil-1,is) = qsoil (1:nx-1,1:ny-1, &
!            1:nzsoil-1,0)
!     wetcanp(1:nx-1,1:ny-1,is) = wetcanp(1:nx-1,1:ny-1,0)

  RETURN

END SUBROUTINE fix_soil_nstyp


!##################################################################
!##################################################################
!######                                                      ######
!######            SUBROUTINE FIX_STYPFRCT_NSTYP             ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################

SUBROUTINE fix_stypfrct_nstyp(nx,ny,nstypin,nstyp,stypfrct)

!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Adjust stypfrct if the number of soil types read in differs from
!  the number specified for arps to use, nstyp.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Gene Bassett
!  2000/08/11
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!  nx
!  ny
!  nstypin      Number of soil types in the data file
!  nstyp        Number of soil types to use in the arps
!
!  INPUT/OUTPUT:
!
!  stypfrct     Soil type fraction
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER :: nx
  INTEGER :: ny
  INTEGER :: nstypin,nstyp
  REAL :: stypfrct(nx,ny,nstyp)

!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------

  INTEGER :: i,j,is
  REAL :: frctot

!-----------------------------------------------------------------------
!
!  Include file:
!
!-----------------------------------------------------------------------

!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

!-----------------------------------------------------------------------
!
! Readjust stypfrct if only part of the soil type were read in.
!
!-----------------------------------------------------------------------

  IF (nstypin > nstyp) THEN
    DO j=1,ny
      DO i=1,nx
        frctot = 0.0
        DO is=1,nstyp
          frctot = frctot + stypfrct(i,j,is)
        END DO
        IF (frctot == 0) THEN
          frctot = 1.
          stypfrct(i,j,1) = 1.
        ENDIF
        DO is=1,nstyp
          stypfrct(i,j,is) = stypfrct(i,j,is) / frctot
        END DO
      END DO
    END DO
  ENDIF

!-----------------------------------------------------------------------
!
! Fill in any unset values.
!
!-----------------------------------------------------------------------

  IF ( nstypin < nstyp ) THEN
    stypfrct(1:nx-1,1:ny-1,nstypin+1:nstyp) = 0.
  END IF

!-----------------------------------------------------------------------
!
! Make sure the the fraction totals up to 1 (or 0)
!
!-----------------------------------------------------------------------

  DO j=1,ny
    DO i=1,nx
      frctot = 0.
      DO is = 1,nstyp
        frctot = frctot + stypfrct(i,j,is)
      END DO
      IF (frctot /= 0) THEN
        DO is = 1,nstyp
          stypfrct(i,j,is) = stypfrct(i,j,is) / frctot
        END DO
      END IF
    END DO
  END DO

  RETURN

END SUBROUTINE fix_stypfrct_nstyp
!##################################################################
!##################################################################
!######                                                      ######
!######          SUBROUTINE GET_INPUT_FILE_NAMES             ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE get_input_file_names(hinfmt,                                 &
           grdbasfn,hisfile,nhisfile,&
           hdmpinopt,hdmpfheader,hdmpftrailer,&
           tintv_dmpin,tbgn_dmpin,tend_dmpin,&
           nhisfile_max)
!
!-----------------------------------------------------------------------
!
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!    7/17/2000.
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    hinfmt
!
!  OUTPUT:
!
!    grdbasfn,hisfile,nhisfile
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE
!
  INTEGER :: hinfmt ! input data format
  INTEGER :: hdmpinopt

  CHARACTER (LEN=666) :: hdmpftrailer
  CHARACTER (LEN=666) :: hdmpfheader
  REAL :: tintv_dmpin, tbgn_dmpin, tend_dmpin

  INTEGER :: nhisfile_max,nhisfile
  CHARACTER (LEN=666) :: grdbasfn
  CHARACTER (LEN=666) :: hisfile(nhisfile_max)

  INTEGER :: lengbf,nf,length
!
!-----------------------------------------------------------------------
!
!  Get the names of the input data files.
!
!-----------------------------------------------------------------------
!
  WRITE(6,'(a,i3)') 'Input hdmpinopt=', hdmpinopt
  WRITE(6,'(a,i3)') 'Input hinfmt   =', hinfmt
  WRITE(6,'(a,i3)') 'Input nhisfile =', nhisfile

  IF( hdmpinopt == 1 ) THEN

    CALL gthinfns(hdmpfheader,hdmpftrailer,hinfmt,                      &
                  tintv_dmpin, tbgn_dmpin, tend_dmpin,                  &
                  grdbasfn,hisfile,nhisfile)

  END IF

  IF( nhisfile > nhisfile_max ) THEN

    WRITE(6,'(/a,a,I5,/a/)')                                            &
        'The number of history files to be processed',                  &
        ' exceeded the maximum number ',nhisfile_max,                   &
        'Please increase the size of array hisfile.'

  END IF

  lengbf =len_trim( grdbasfn )
  WRITE(6,'(/a,a)')'The grid base-state file name is ',                 &
                    grdbasfn(1:lengbf)

  DO nf=1,nhisfile
    WRITE(6,'(a,i3,a,a)')                                               &
        'History file No.',nf,' is ',trim(hisfile(nf))
  END DO
!

  RETURN
END SUBROUTINE get_input_file_names

!
!##################################################################
!##################################################################
!######                                                      ######
!######                 SUBROUTINE GTHINFNS                  ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE gthinfns(hdmpfheader,hdmpftrailer,hinfmt,                    &
           tintv_dmpin, tbgn_dmpin, tend_dmpin,                         &
           grdbasfn,hisfile,nhisfile)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Retrun a list of history file names given the start, end times
!  and time interval, as well as the name header and trailing string.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!    4/7/2000
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    hdmpfheader,hdmpftrailer,hinfmt
!    tintv_dmpin,tbgn_dmpin,tend_dmpin
!
!  OUTPUT:
!
!    grdbasfn,hisfile,nhisfile
!
!-----------------------------------------------------------------------
!
!  Variable Declarations:
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: hinfmt

  CHARACTER (LEN=666) :: hdmpfheader,hdmpftrailer
  REAL :: tintv_dmpin, tbgn_dmpin, tend_dmpin

  INTEGER :: nhisfile_max,nhisfile
  CHARACTER (LEN=666) :: grdbasfn
  PARAMETER(nhisfile_max=600)
  CHARACTER (LEN=666) :: hisfile(nhisfile_max)

  REAL :: time
  CHARACTER (LEN=80) :: timsnd
  INTEGER :: tmstrln
  INTEGER :: lheader,ltrailer
  INTEGER :: length,i
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!

  lheader = len_trim(hdmpfheader)

!------------------------------------------------------------------------
!
! Modif sylvain
!
!------------------------------------------------------------------------
!  IF( hinfmt == 1.OR.hinfmt == 0) THEN
!    grdbasfn = hdmpfheader(1:lheader)//'.bingrdbas'
!  ELSE IF( hinfmt == 2 ) THEN   ! Formatted ASCII dump
!    grdbasfn = hdmpfheader(1:lheader)//'.ascgrdbas'
!  ELSE IF( hinfmt == 3 ) THEN   ! HDF data dump
!    grdbasfn = hdmpfheader(1:lheader)//'.hdfgrdbas'
!  ELSE IF( hinfmt == 4 ) THEN   ! Packed binary dump
!    grdbasfn = hdmpfheader(1:lheader)//'.pakgrdbas'
!  ELSE IF( hinfmt == 5 ) THEN   ! Savi3D data dump

!-----------------------------------------------------------------------
!  For Savi3D data dump, the grid and base state information is
!  always written together with the other fields.
!-----------------------------------------------------------------------

!  ELSE IF( hinfmt == 6 ) THEN   ! Binary with skipping
!    grdbasfn = hdmpfheader(1:lheader)//'.bn2grdbas'
!  ELSE IF( hinfmt == 7 ) THEN   ! NetCDF format
!    grdbasfn = hdmpfheader(1:lheader)//'.netgrdbas'
!  ELSE IF( hinfmt == 8 ) THEN   ! Packed NetCDF format
!    grdbasfn = hdmpfheader(1:lheader)//'.npkgrdbas'
!  ELSE IF( hinfmt == 9 ) THEN   ! GrADS data dump

!-----------------------------------------------------------------------
!  For GrADS data dump, the grid and base state information is
!  always written together with the other fields.
!-----------------------------------------------------------------------

!  ELSE IF( hinfmt == 10 ) THEN  ! GRIB format
!    grdbasfn = hdmpfheader(1:lheader)//'.grbgrdbas'
!  END IF

!------------------------------------------------------------------------
!
! fin modif
!
!------------------------------------------------------------------------
  ltrailer= len_trim(hdmpftrailer)

  IF( ltrailer > 0 ) THEN
    length = LEN( grdbasfn)
    CALL strlnth( grdbasfn, length )
    grdbasfn(length+1:length+ltrailer)=hdmpftrailer(1:ltrailer)
  END IF

  time = tbgn_dmpin
  nhisfile = 0
  DO i=1,100000000

    IF( time > tend_dmpin + 0.01*tintv_dmpin ) GO TO 105
    nhisfile = nhisfile + 1

    IF( nhisfile > nhisfile_max) THEN
      WRITE(6,'(1x,a,i3,/1x,a,/1x,a,/1x,a)')                            &
          'The number of history files to be processed exceeded ',      &
          nhisfile_max,                                                 &
          ' please reduce the number of files to be processed',         &
          'in a single job, or edit the program and re-set parameter',  &
          ' nhisfile_max to a larger value. '
      CALL arpsstop('arpsstop called from GTHINFNS number of files'//   &
          'exceeded',1)
    END IF

    CALL cvttsnd( time , timsnd, tmstrln )

    hisfile(i)=' '

    IF( hinfmt == 1.OR.hinfmt == 0) THEN       ! Unformatted binary dump
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.bin'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 2 ) THEN   ! Formatted ASCII dump
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.asc'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 3 ) THEN   ! HDF data dump
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.hdf'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 4 ) THEN   ! Packed binary dump
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.pak'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 5 ) THEN   ! Data dump for Savi3D
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.svi'
    ELSE IF( hinfmt == 6 ) THEN   ! Binary with skipping
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.bn2'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 7 ) THEN   ! NetCDF format
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.net'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 8 ) THEN   ! Packed NetCDF format
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.npk'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 9 ) THEN   ! Data dump for GrADS
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.gad'
    ELSE IF( hinfmt == 10 ) THEN   ! Data dump for GrADS
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.grb'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 11 ) THEN   ! Data dump for Vis5D
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.v5d'//timsnd(1:tmstrln)
    END IF

    IF( ltrailer > 0 ) THEN
      length = len_trim( hisfile(i) )
      hisfile(i)(length+1:length+ltrailer)                              &
                =hdmpftrailer(1:ltrailer)
    END IF

    time = time + tintv_dmpin

  END DO

  105   CONTINUE

  RETURN
END SUBROUTINE gthinfns

!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE STRLNTH                    ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE strlnth( string, length )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Return the length of the non-blank part of a character string.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  11/20/91
!
!  MODIFICATION HISTORY:
!
!  5/05/92 (M. Xue)
!  Added full documentation.
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    string   A character string
!    length   The declared length of the character string 'string'.
!
!  OUTPUT:
!
!    length   The length of the non-blank part of the string.
!
!-----------------------------------------------------------------------
!
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  CHARACTER (LEN=*     ) :: string ! A character string for the name of
                                   ! this run.
  INTEGER :: length            ! The length of the non-blank part
                               ! of a string.

  INTEGER :: i
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!

  IF (length == 0) length = LEN(string)

  DO i = length,1,-1

    IF(string(i:i) /= ' ') EXIT

  END DO

!  200   CONTINUE

  length = MAX(1,i)

  RETURN
END SUBROUTINE strlnth
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE CVTTSND                    ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE cvttsnd(time, timsnd, tmstrln)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Convert time given in second into a character string
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  07/17/2000
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    time     Time in seconds
!
!  OUTPUT:
!
!    timsnd   Time string in seconds
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!

  IMPLICIT NONE
  REAL :: time                    ! Time in seconds
  CHARACTER (LEN=*) :: timsnd     ! Time string in seconds
  INTEGER :: tmstrln              ! Length of time string
  INTEGER :: itime
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  itime = nint(time)

  IF ( itime < 999999 ) THEN
    tmstrln=6
    IF( LEN(timsnd) < tmstrln) GO TO 10
    WRITE(timsnd,'(i6.6)') itime
  ELSE IF ( itime < 9999999 ) THEN
    tmstrln=7
    IF( LEN(timsnd) < tmstrln) GO TO 10
    WRITE(timsnd,'(i7.7)') itime
  ELSE IF ( itime < 99999999 ) THEN
    tmstrln=8
    IF( LEN(timsnd) < tmstrln) GO TO 10
    WRITE(timsnd,'(i8.8)') itime
  ELSE IF ( itime < 999999999 ) THEN
    tmstrln=9
    IF( LEN(timsnd) < tmstrln) GO TO 10
    WRITE(timsnd,'(i9.9)') itime
  ELSE
    WRITE (6,'(a/a,i4/a,e16.8,a)')                                      &
        'WARNING: The time is too large to fit in 9 characters',        &
        '         tmstrln = ',tmstrln,                                  &
        '         time    = ',time, ' seconds.'
    CALL arpsstop('arpsstop called from CVTTSND time too large ',1)
  END IF

  RETURN

  10    CONTINUE

  WRITE(6,'(a/a/a)')                                                    &
      'String timsnd passed into CVTTSND not long enough.',             &
      'Need to be at least ',tmstrln,' charactere long.',               &
      'Job stopped in CVTTSND.'
  CALL arpsstop('arpsstop called from CVTTSND string insufficient       &
       & length',1)

  RETURN
END SUBROUTINE cvttsnd
!
!##################################################################
!##################################################################
!######                                                      ######
!######             SUBROUTINE check_alloc_status            ######
!######                                                      ######
!##################################################################
!##################################################################

SUBROUTINE check_alloc_status(istatus, message )

!-----------------------------------------------------------------------
!
! PURPOSE: Check status of array allocation.
!
!-----------------------------------------------------------------------
!
! AUTHOR: Richard Carpenter, 2001/12/07
!
! MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER,       INTENT(IN) :: istatus
  CHARACTER*(*), INTENT(IN) :: message

  IF (istatus /= 0) THEN
    WRITE(*,'(1x,/,A,I2,3A)') 'ERROR: check_alloc_status, status= ',    &
                              istatus, ', [', TRIM(message), '].'
    CALL arpsstop('FATAL: Unable to allocate array. Program ends',1)
  END IF

  RETURN
END SUBROUTINE check_alloc_status

!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE STABNSQ                    ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE stabnsq(nx,ny,nz,                                            &
           ptprt,pprt,qv,qc,qr,qi,qs,qh,ptbar,qvbar,pbar,j3,j3inv,      &
           nsqed, tmprtr,qvs,qw,pt)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate the static stability parameter N-squared (Brunt-Vaisala
!  frequency squared).
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  9/15/1992
!
!  MODIFICATION HISTORY:
!
!  3/25/94 (G. Bassett)
!  The condition for using saturated or nonsaturated formulation for
!  nsqed is changed from qc > 0 to qc >= 1e-06 in order to avoid
!  fluctuations in Km when very small values of qc are present.
!
!  6/7/94 (M. Xue)
!  Correction to the calculation of nsqed for the dry area inside
!  loop 3100. The error was introduced when modifications were made
!  on 3/25/94. Variable pt in that line was mistakenly written as ptbar.
!
!  3/4/96 (M. Xue)
!  Restructured so that no moisture related calculation is done
!  when moist=0.
!
!  3/14/96 (M. Xue)
!  Corrected a bug introduced on 3/4/96. dzinvd2 was not set for
!  moist=0 case.
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!
!    ptprt    Perturbation potential temperature (K)
!    pprt     Perturbation pressure (Pascal)
!    ptbar    Base state potential temperature (K)
!    qv       Water vapor specific humidity (kg/kg)
!    qc       Cloud water mixing ratio (kg/kg)
!    qr       Rainwater mixing ratio (kg/kg)
!    qi       Cloud ice mixing ratio (kg/kg)
!    qs       Snow mixing ratio (kg/kg)
!    qh       Hail mixing ratio (kg/kg)
!    qvbar    Base state water vapor specific humidity (kg/kg)
!    pbar     Base state pressure (Pascal)
!    j3       Coordinate transformation Jacobian  d(zp)/dz
!    j3inv    Inverse of j3
!
!  OUTPUT:
!
!    nsqed    Brunt-Vaisala frequency squared (1/s**2), a local array
!
!  WORK ARRAYS:
!
!    tmprtr   Work array for temperature
!    qvs      work array for saturation specific humidity
!    qw       Work array for total water mixing ratio
!    pt       Work arrays for total potential temperature
!
!   (These arrays are defined and used locally (i.e. inside this
!    subroutine), they may also be passed into routines called by
!    this one. Exiting the call to this subroutine, these temporary
!    work arrays may be used for other purposes and therefore their
!    contents may be overwritten. Please examine the usage of work
!    arrays before you alter the code.)
!
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE
!
  INTEGER :: nx,ny,nz          ! Number of grid points in 3 directions
!
  REAL :: ptprt (nx,ny,nz)     ! Perturbation potential temperature (K)
  REAL :: pprt  (nx,ny,nz)     ! Perturbation pressure (Pascal)
  REAL :: ptbar (nx,ny,nz)     ! Base state potential temperature (K)
  REAL :: qv    (nx,ny,nz)     ! Water vapor specific humidity (kg/kg)
  REAL :: qc    (nx,ny,nz)     ! Cloud water mixing ratio (kg/kg)
  REAL :: qr    (nx,ny,nz)     ! Rain water mixing ratio (kg/kg)
  REAL :: qi    (nx,ny,nz)     ! Cloud ice mixing ratio (kg/kg)
  REAL :: qs    (nx,ny,nz)     ! Snow mixing ratio (kg/kg)
  REAL :: qh    (nx,ny,nz)     ! Hail mixing ratio (kg/kg)
  REAL :: qvbar (nx,ny,nz)     ! Base state water vapor specific humidity
  REAL :: pbar  (nx,ny,nz)     ! Base state pressure (Pascal)
  REAL :: j3    (nx,ny,nz)     ! Coordinate transformation Jacobian defined as
                               ! d( zp )/d( z ).
  REAL :: j3inv (nx,ny,nz)     ! Inverse of j3

  REAL :: nsqed (nx,ny,nz)     ! Brunt-Vaisala frequency squared (1/s**2)

  REAL :: tmprtr(nx,ny,nz)     ! Temporary work array
  REAL :: qvs   (nx,ny,nz)     ! Temporary work array
  REAL :: qw    (nx,ny,nz)     ! Temporary work array
  REAL :: pt    (nx,ny,nz)     ! Temporary work array
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i, j, k
!
  REAL :: ppi, dzinvd2, p0inv
  REAL :: eps   ! A small value of qc above which cloudwater is
                ! regarded as present.
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'globcst.inc'
  INCLUDE 'grid.inc'          ! Grid & map parameters.
  INCLUDE 'phycst.inc'
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  p0inv = 1.0/p0
!
!-----------------------------------------------------------------------
!
!  Calculate the static stability N**2.
!  The moist static stability follows that of Durran and Klemp (1982)
!
!-----------------------------------------------------------------------
!
  DO k=1,nz-1
    DO j=1,ny-1
      DO i=1,nx-1

        pt(i,j,k) =  ptbar(i,j,k)+ptprt(i,j,k)

      END DO
    END DO
  END DO

  dzinvd2=1.0/(2*dz)

  IF( moist == 0 ) THEN

    DO k=2,nz-2
      DO j=1,ny-1
        DO i=1,nx-1
          nsqed(i,j,k)=g*(pt(i,j,k+1)-pt(i,j,k-1))*dzinvd2              &
                       /(pt(i,j,k)*j3(i,j,k))
        END DO
      END DO
    END DO

  ELSE

    DO k=1,nz-1
      DO j=1,ny-1
        DO i=1,nx-1

          ppi   = ((pbar(i,j,k)+pprt(i,j,k))*p0inv) ** rddcp
          tmprtr(i,j,k) = (ptbar(i,j,k)+ptprt(i,j,k)) * ppi

        END DO
      END DO
    END DO


    CALL getqvs(nx,ny,nz, 1,nx-1,1,ny-1,1,nz-1, pbar, tmprtr,qvs)

    DO k=1,nz-1
      DO j=1,ny-1
        DO i=1,nx-1

          qw(i,j,k) = qvs(i,j,k)+qc(i,j,k)+qr(i,j,k)

        END DO
      END DO
    END DO

    eps = 1.0E-6

    DO k=2,nz-2
      DO j=1,ny-1
        DO i=1,nx-1

          IF( qc(i,j,k) <= eps ) THEN

            nsqed(i,j,k)=g*(pt(i,j,k+1)-pt(i,j,k-1))*dzinvd2            &
                         /(pt(i,j,k)*j3(i,j,k))

          ELSE

            nsqed(i,j,k)= g * j3inv(i,j,k) *                            &
                ((1+lathv*qvs(i,j,k)/(rd*tmprtr(i,j,k)))/               &
                (1+rd/rv*lathv*lathv*qvs(i,j,k)/(cp*rd*tmprtr(i,j,k)**2)) &
                *((pt(i,j,k+1)-pt(i,j,k-1))/pt(i,j,k)                   &
                +lathv/(cp*tmprtr(i,j,k))*(qvs(i,j,k+1)-qvs(i,j,k-1)) ) &
                -(qw(i,j,k+1)-qw(i,j,k-1)) ) *dzinvd2

          END IF

        END DO
      END DO
    END DO

  END IF

  DO j=1,ny-1
    DO i=1,nx-1
      nsqed(i,j,  1 )=nsqed(i,j,2)
      nsqed(i,j,nz-1)=nsqed(i,j,nz-2)
    END DO
  END DO

  RETURN
END SUBROUTINE stabnsq
!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE CFTMIX                     ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE cftmix(nx,ny,nz,                                             &
           nsqed,zp,tke,rprntl,tem1)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate the turbulent mixing coefficient, km, with the modified
!  Smagorinsky and TKE formulations.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  10/10/91
!
!  MODIFICATION HISTORY:
!
!  5/05/92 (M. Xue)
!  Added full documentation.
!
!  6/1/92 (M. Xue and H. Jin)
!  Further facelift.
!
!  6/1/93 (M. Xue)
!  Calculation of delta from dzp rather than dz.
!
!  6/16/93 (M. Xue)
!  The values of KM at the lateral boundaries are explicitly set.
!  The calculated values are overwritten.
!
!  4/20/1995 (M. Xue)
!  Added an upper limit on KM in ensure numerical stability.
!
!  3/8/96 (M. Xue, X. Song and V. Wong)
!  Add parameter tkeopt for three versions of 1.5 order TKE schemes.
!  They differ mainly in the specification of turbulent mixing length.
!
!  tkeopt = 1, Wyngaard formulation;
!         = 2, Deardroff/Moeng formulation;
!         = 3, Sun and Chang formulation.
!
!  3/11/96 (M. Xue)
!  Rewrote most of this subroutine.
!  Introduced kmh, kmv and rprntl arrays
!
!  3/21/96 (M. Xue)
!  Moved the calculation of magnitude of deformation (defsq) to
!  DEFORM.
!
!  8/5/96 (M. Xue and J. Zong)
!  Set an upper limit of 3.0 on the inverse Prandtl number for the
!  Sun and Chang formulation (tkeopt=3).
!
!  2/2/1998 (M. Xue and D. Weber)
!  Fixed a problem with mixing length calculation at the PBL top
!  when Sun and Chang scheme is used.
!
!  4/19/1999 (Pengfei Zhang)
!  Changed the calculation of Kmh and Kmv as frstep=1 and
!  tmixopt=4 by using Kmh=0.1*tke**2*lh and Kmv=0.1*tke**2*lv
!  in order to be consistent with future values.
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!
!    nsqed    Brunt-Vaisala frequency (1/s**2), a local array
!    zp       Vertical coordinate of grid points in physical space (m)
!
!    tke      Turbulent Kinetic Energy ((m/s)**2)
!    pbldpth  Planetary boundary layer depth (m)
!    defsq    Deformation squared (1/s**2)
!
!  OUTPUT:
!
!    kmh      Horizontal turb. mixing coef. for momentum ( m**2/s )
!    kmv      Vertical turb. mixing coef. for momentum ( m**2/s )
!    rprntl   Reciprocal of Prandtl number
!    lenscl   Turbulent mixing length scale (m)
!
!  WORK ARRAYS:
!
!    grdscl   Work array to store grid scale.
!    tem1     Temporary array
!
!   (These arrays are defined and used locally (i.e. inside this
!    subroutine), they may also be passed into routines called by
!    this one. Exiting the call to this subroutine, these temporary
!    work arrays may be used for other purposes and therefore their
!    contents may be overwritten. Please examine the usage of work
!    arrays before you alter the code.)
!
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE
!
  INTEGER :: nx,ny,nz          ! Number of grid points in 3 directions

!
  REAL :: nsqed (nx,ny,nz)     ! Brunt-Vaisala frequency (1/s**2)
  REAL :: zp    (nx,ny,nz)     ! The physical height coordinate defined at
                               ! w-point of the staggered grid.
!
  REAL :: tke   (nx,ny,nz)  ! Turbulent Kinetic Energy ((m/s)**2)
  REAL, ALLOCATABLE :: defsq (:,:,:)     ! Deformation squared (1/s**2)
!
  REAL, ALLOCATABLE :: kmh   (:,:,:)     ! Horizontal turb. mixing coef. for
                               ! momentum. ( m**2/s )
  REAL, ALLOCATABLE :: kmv   (:,:,:)     ! Vertical turb. mixing coef. for
                               ! momentum. ( m**2/s )
  REAL :: rprntl(nx,ny,nz)     ! Reciprocal of Prandtl number
  REAL, ALLOCATABLE :: lenscl(:,:,:)     ! Turbulent mixing length scale (m)

  REAL, ALLOCATABLE :: grdscl(:,:,:)     ! Array to store grid scale

  REAL :: tem1(nx,ny,nz)       ! Temporary array
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i, j, k
!
  REAL :: tema, temb
  REAL :: prinv, one3rd, km_nd_min,km_nd_max,km_nd_max2
  LOGICAL :: limit_km
  REAL :: deltah,deltah2, lpbltf, zs
  INTEGER :: frstep
  INTEGER :: tstrtlvl
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'globcst.inc'
  INCLUDE 'grid.inc'          ! Grid & map parameters.
  INCLUDE 'phycst.inc'
  INCLUDE 'bndry.inc'
  INCLUDE 'mp.inc'            ! Message passing parameters.
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!
! modif sylvain
  ALLOCATE(defsq (nx,ny,nz))
  ALLOCATE(kmh   (nx,ny,nz))
  ALLOCATE(kmv   (nx,ny,nz))
  ALLOCATE(lenscl(nx,ny,nz))
  ALLOCATE(grdscl(nx,ny,nz))
! fin modif
!-----------------------------------------------------------------------
!
!  Set the mixing coefficient, km, to a constant value TMIXCST.
!
!-----------------------------------------------------------------------
!
  one3rd= 1.0/3.0
  ! prantl et dtbig (COMMON ARPS) sont fixes dans le programme principal.
  ! Protection si l'un vaut 0 : pas de division par zero, et pas de
  ! limitation de kmh/kmv (ce que donnait km_nd_max infini).
  prinv = 0.
  IF (prantl > 0.) prinv = 1.0/prantl

  kmlimit = 1.
  defsq=0.

  limit_km = dtbig > 0.
  km_nd_max = 0.
  IF (limit_km) km_nd_max = kmlimit * 0.125/dtbig


  deltah = SQRT( dx*dy )
  deltah2= dx*dy

  CALL stgrdscl(nx,ny,nz, zp, grdscl)

!-----------------------------------------------------------------------
!
!  1.5 order TKE option:
!
!-----------------------------------------------------------------------
!
    DO k=1,nz-1
      DO j=1,ny-1
        DO i=1,nx-1

          IF( nsqed(i,j,k) > 0.0 ) THEN
            lenscl(i,j,k)=MIN(0.76*SQRT(tke(i,j,k)             &
                          /nsqed(i,j,k)),grdscl(i,j,k))
          ELSE
            lenscl(i,j,k)=grdscl(i,j,k)
          END IF

        END DO
      END DO
    END DO

!
    km_nd_min=(1.e-6)

    IF (trbisotp == 1) THEN

      DO k=1,nz-1
        DO j=1,ny-1
          DO i=1,nx-1

            tema = grdscl(i,j,k)*grdscl(i,j,k)

            rprntl(i,j,k)=1.+2.*lenscl(i,j,k)/grdscl(i,j,k)

            rprntl(i,j,k)=MIN( rprntl(i,j,k), 3.0 )

            kmh(i,j,k)=0.1*SQRT(tke(i,j,k))*lenscl(i,j,k)

            IF( rprntl(i,j,k)*nsqed(i,j,k) < defsq(i,j,k))              &
                kmh(i,j,k)=MAX(km_nd_min*tema,kmh(i,j,k))

            IF (limit_km) kmh(i,j,k)=MIN(km_nd_max*tema,kmh(i,j,k))

            kmv(i,j,k)=kmh(i,j,k)

          END DO
        END DO
      END DO

    ELSE

      deltah  = SQRT(dx*dy)
      deltah2 = dx*dy

      km_nd_max2 = km_nd_max

      DO k=1,nz-1
        DO j=1,ny-1
          DO i=1,nx-1

            tema = grdscl(i,j,k)*grdscl(i,j,k)

            rprntl(i,j,k)=1.+2.*lenscl(i,j,k)/grdscl(i,j,k)

            rprntl(i,j,k)=MIN( rprntl(i,j,k), 3.0 )

            kmh(i,j,k)=0.1*SQRT(tke(i,j,k))*deltah
            kmv(i,j,k)=0.1*SQRT(tke(i,j,k))*lenscl(i,j,k)

            IF( rprntl(i,j,k)*nsqed(i,j,k) < defsq(i,j,k)) THEN
              kmh(i,j,k)=MAX(km_nd_min*deltah2,kmh(i,j,k))
              kmv(i,j,k)=MAX(km_nd_min*tema   ,kmv(i,j,k))
            END IF

            IF (limit_km) kmh(i,j,k)=MIN(km_nd_max*deltah2, kmh(i,j,k))

            IF (limit_km) THEN
              tema=km_nd_max2*tema
              kmv(i,j,k)=MIN(tema   , kmv(i,j,k))
            END IF

          END DO
        END DO
      END DO

    END IF

  3000  CONTINUE

! modif sylvain
  DEALLOCATE(defsq)
  DEALLOCATE(kmh)
  DEALLOCATE(kmv)
  DEALLOCATE(lenscl)
  DEALLOCATE(grdscl)
! fin modif

  RETURN
END SUBROUTINE cftmix

!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE STGRDSCL                   ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE stgrdscl(nx,ny,nz, zp, grdscl )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Set the grid scale to be used in turbulence mixing calculations.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  3/11/96
!
!  MODIFICATION HISTORY:
!
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!
!    zp       Vertical coordinate of grid points in physical space (m)
!
!  OUTPUT:
!
!    grdscl   The grid scale using turbulence mixing calculations (m)
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE
!
  INTEGER :: nx,ny,nz          ! Number of grid points in 3 directions

  REAL :: zp    (nx,ny,nz)     ! The physical height coordinate defined at
                               ! w-point of the staggered grid.

  REAL :: grdscl(nx,ny,nz)     ! Grid scale (m)
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i, j, k
!
  REAL :: deltah, one3rd, dzp, dxdy3rd
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'globcst.inc'
  INCLUDE 'grid.inc'          ! Grid & map parameters.
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!
!-----------------------------------------------------------------------
!
!  Set the mixing coefficient, km, to a constant value TMIXCST.
!
!-----------------------------------------------------------------------
!
  one3rd = 1.0/3.0
  deltah = SQRT( dx*dy )
  dxdy3rd =(dx*dy)**one3rd

  IF (trbisotp == 1) THEN  ! isotropic case

    DO k=1,nz-1
      DO j=1,ny-1
        DO i=1,nx-1
          dzp = zp(i,j,k+1)-zp(i,j,k)
          IF( runmod == 1 ) THEN
            grdscl(i,j,k) = dxdy3rd * dzp**one3rd
          ELSE IF( runmod == 2 ) THEN
            grdscl(i,j,k) = SQRT(dx*dzp)
          ELSE IF( runmod == 3 ) THEN
            grdscl(i,j,k) = SQRT(dy*dzp)
          ELSE IF( runmod == 4 ) THEN
            grdscl(i,j,k) = dzp
          END IF
        END DO
      END DO
    END DO

  ELSE                       ! anisotropic case

    DO k=1,nz-1
      DO j=1,ny-1
        DO i=1,nx-1
          grdscl(i,j,k) = zp(i,j,k+1)-zp(i,j,k)
        END DO
      END DO
    END DO

  END IF

  RETURN
END SUBROUTINE stgrdscl
!

!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE JACOB                      ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE jacob(nx,ny,nz,x,y,z,zp,j1,j2,j3)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate transformation Jacobians J1, J2 and J3.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  3/17/1991.
!
!  MODIFICATION HISTORY:
!
!  4/10/93 (M. Xue & Hao Jin)
!  Add the terrain.
!
!  9/2/94 (M. Xue)
!  Loop 710 that resets j2 on north and south boundary to
!  zero gradient deleted. It shouldn't have been there.
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!
!  OUTPUT:
!
!    x        x coordinate of grid points in physical/comp. space (m)
!    y        y coordinate of grid points in physical/comp. space (m)
!    z        z coordinate of grid points in computational space (m)
!    zp       Vertical coordinate of grid points in physical space
!             (m)
!
!    j1       Coordinate transformation Jacobian -d(zp)/dx
!    j2       Coordinate transformation Jacobian -d(zp)/dy
!    j3       Coordinate transformation Jacobian  d(zp)/dz
!
!  WORK ARRAY:
!
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx,ny,nz     ! The number of grid points in 3 directions

  REAL :: x(nx)           ! x-coord. of the physical and
                          ! computational grid. Defined at u-point.
  REAL :: y(ny)           ! y-coord. of the physical and
                          ! computational grid. Defined at v-point.
  REAL :: z(nz)           ! z-coord. of the computational grid.
                          ! Defined at w-point on the staggered grid.
  REAL :: zp(nx,ny,nz)    ! the physical height coordinate defined at
                          ! w-point of the staggered grid.

  REAL :: j1(nx,ny,nz)    ! Coordinate transformation Jacobian
                          ! -d(zp)/dx.
  REAL :: j2(nx,ny,nz)    ! Coordinate transformation Jacobian
                          ! -d(zp)/dy.
  REAL :: j3(nx,ny,nz)    ! Coordinate transformation Jacobian
                          ! d(zp)/dz.

!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i,j,k

  INTEGER :: istat
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!-----------------------------------------------------------------------
!
!  Calculate transformation Jacobian J1 defined as -del(zp)/del(x)
!
!-----------------------------------------------------------------------
!
  DO k=1,nz
    DO j=1,ny-1
      DO i=2,nx-1
        j1(i,j,k) = -2 * (zp(i,j,k)-zp(i-1,j,k)) / (x(i+1)-x(i-1))
      END DO
    END DO
  END DO

!
!-----------------------------------------------------------------------
!
!  X - boundary conditions of j1
!
!-----------------------------------------------------------------------
!

      DO k=1,nz
      DO j=1,ny-1
        j1( 1,j,k)=j1(nx-2,j,k)
      END DO
      END DO

      DO k=1,nz
      DO j=1,ny-1
        j1(nx,j,k)=j1( 3 ,j,k)
      END DO
      END DO


  DO k=1,nz
    DO i=1,nx
      j1(i,ny,k) = j1(i,ny-1,k)
    END DO
  END DO

!
!-----------------------------------------------------------------------
!
!  Calculate transformation Jacobian J2 defined as -del(zp)/del(y)
!
!-----------------------------------------------------------------------
!
  DO k=1,nz
    DO i=1,nx-1
      DO j=2,ny-1
        j2(i,j,k) = -2 * (zp(i,j,k)-zp(i,j-1,k)) / (y(j+1)-y(j-1))
      END DO
    END DO
  END DO
!
!-----------------------------------------------------------------------
!
!  Y - boundary conditions of j2
!
!-----------------------------------------------------------------------
!

      DO k=1,nz
      DO i=1,nx-1
        j2(i, 1,k)=j2(i,ny-2,k)
      END DO
      END DO

      DO k=1,nz
      DO i=1,nx-1
        j2(i,ny,k)=j2(i, 3 ,k)
      END DO
      END DO

  DO k=1,nz
    DO j=1,ny
      j2(nx,j,k) = j2(nx-1,j,k)
    END DO
  END DO

!
!-----------------------------------------------------------------------
!
!  Calculate transformation Jacobian J3 defined as del(zp)/del(z)
!
!-----------------------------------------------------------------------
!
  DO k=1,nz-1
    DO j=1,ny-1
      DO i=1,nx-1
        j3(i,j,k) = (zp(i,j,k+1)-zp(i,j,k))/(z(k+1)-z(k))
      END DO
    END DO
  END DO

  DO k=1,nz-1
    DO j=1,ny-1
      j3(nx,j,k) = j3(nx-1,j,k)
    END DO
  END DO

  DO k=1,nz-1
    DO i=1,nx
      j3(i,ny,k) = j3(i,ny-1,k)
    END DO
  END DO

  DO j=1,ny
    DO i=1,nx
      j3(i,j,nz) = j3(i,j,nz-1)
    END DO
  END DO

  RETURN
END SUBROUTINE jacob

!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE GETQVS                     ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE getqvs( nx,ny,nz, ibgn,iend,jbgn,jend,kbgn,kend,             &
           p, t, qvsat )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate the saturation specific humidity using Teten's formula.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  3/17/1991.
!
!  MODIFICATION HISTORY:
!
!  5/02/92 (M. Xue)
!  Added full documentation.
!
!  5/03/92 (M. Xue)
!  Further documentation.
!
!  2/10/93 (K. Droegemeier)
!  Cleaned up documentation.
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!  12/11/1997 (Yuhe Liu)
!  Rewrote the subroutine calling function F_QVSAT to calculate the
!  saturated specific humidity for array.
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    nx       Array dimension in x-direction
!    ny       Array dimension in y-direction
!    nz       Array dimension in z-direction
!    ibgn     Starting index in x-direction
!    jbgn     Starting index in y-direction
!    kbgn     Starting index in z-direction
!    iend     Last index in x-direction
!    jend     Last index in y-direction
!    kend     Last index in z-direction
!
!    p        Pressure (Pascal)
!    t        Temperature (K)
!
!  OUTPUT:
!
!    qvsat    Saturation water vapor specific humidity (kg/kg).
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx,ny,nz         ! Input array dimension

  INTEGER :: ibgn             ! Starting index in x-direction
  INTEGER :: jbgn             ! Starting index in y-direction
  INTEGER :: kbgn             ! Starting index in z-direction
  INTEGER :: iend             ! Last index in x-direction
  INTEGER :: jend             ! Last index in y-direction
  INTEGER :: kend             ! Last index in z-direction

  REAL :: p  (nx,ny,nz)       ! Pressure (Pascal)
  REAL :: t  (nx,ny,nz)       ! Temperature (K)
  REAL :: qvsat(nx,ny,nz)     ! Saturation water vapor specific
                              ! humidity (kg/kg)
!
!-----------------------------------------------------------------------
!
!  Include file
!
!-----------------------------------------------------------------------
!
  INCLUDE 'globcst.inc'
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i,j,k
!
!-----------------------------------------------------------------------
!
!  Function f_qvsat and inline directives for Cray PVP
!
!-----------------------------------------------------------------------
!
  REAL :: f_qvsat

!fpp$ expand (f_qvsat)
!!dir$ inline always f_qvsat
!*$*  inline routine (f_qvsat)

!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  DO k=kbgn,kend
    DO j=jbgn,jend
      DO i=ibgn,iend
        qvsat(i,j,k) = f_qvsat( p(i,j,k), t(i,j,k) )
      END DO
    END DO
  END DO

  RETURN
END SUBROUTINE getqvs

!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                   FUNCTION F_QVSAT                   ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

FUNCTION f_qvsat( p, t )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate the saturation specific humidity using enhanced Teten's
!  formula.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Yuhe Liu
!  01/08/1998
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    p        Pressure (Pascal)
!    t        Temperature (K)
!
!  OUTPUT:
!
!    f_qvsat  Saturation water vapor specific humidity (kg/kg).
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  REAL :: p         ! Pressure (Pascal)
  REAL :: t         ! Temperature (K)
  REAL :: f_qvsat   ! Saturation water vapor specific humidity (kg/kg)
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'phycst.inc'
!
!-----------------------------------------------------------------------
!
!  Function f_es and inline directive for Cray PVP
!
!-----------------------------------------------------------------------
!
  REAL :: f_es

!fpp$ expand (f_es)
!!dir$ inline always f_es
!*$*  inline routine (f_es)

!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  f_qvsat = rddrv * f_es(p,t) / (p-(1.0-rddrv)*f_es(p,t))

  RETURN
END FUNCTION f_qvsat

!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                   FUNCTION F_ES                      ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

FUNCTION f_es( p, t )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calculate the saturation specific humidity using enhanced Teten's
!  formula.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Yuhe Liu
!  01/08/1998
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT :
!
!    p        Pressure (Pascal)
!    t        Temperature (K)
!
!  OUTPUT:
!
!    f_es     Saturation water vapor pressure (Pa)
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  REAL :: p         ! Pressure (Pascal)
  REAL :: t         ! Temperature (K)
  REAL :: f_es      ! Saturation water vapor pressure (Pa)
!
!-----------------------------------------------------------------------
!
!  Function f_es and inline directive for Cray PVP
!
!-----------------------------------------------------------------------
!
  REAL :: f_esl, f_esi

!fpp$ expand (f_esl)
!fpp$ expand (f_esi)
!!dir$ inline always f_esl, f_esi
!*$*  inline routine (f_esl, f_esi)

!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  IF ( t >= 273.15 ) THEN      ! for water
    f_es = f_esl( p,t )
  ELSE                            ! for ice
    f_es = f_esi( p,t )
  END IF

  RETURN
END FUNCTION f_es

!
!-----------------------------------------------------------------------
!
!  Calculate the saturation water vapor over liquid water using
!  enhanced Teten's formula.
!
!-----------------------------------------------------------------------
!

FUNCTION f_esl( p, t )

  IMPLICIT NONE

  REAL :: p         ! Pressure (Pascal)
  REAL :: t         ! Temperature (K)
  REAL :: f_esl     ! Saturation water vapor pressure over liquid water

  REAL :: f

  INCLUDE 'globcst.inc'
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  f = satfwa + satfwb * p
  f_esl = f * satewa * EXP( satewb*(t-273.15)/(t-satewc) )

  RETURN
END FUNCTION f_esl
!
!-----------------------------------------------------------------------
!
!  Calculate the saturation water vapor over ice using enhanced
!  Teten's formula.
!
!-----------------------------------------------------------------------
!

FUNCTION f_esi( p, t )

  IMPLICIT NONE

  REAL :: p         ! Pressure (Pascal)
  REAL :: t         ! Temperature (K)
  REAL :: f_esi     ! Saturation water vapor pressure over ice (Pa)

  REAL :: f

  INCLUDE 'globcst.inc'
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  f = satfia + satfib * p
  f_esi = f * sateia * EXP( sateib*(t-273.15)/(t-sateic) )

  RETURN
END FUNCTION f_esi


!##################################################################
!##################################################################
!######                                                      ######
!######          SUBROUTINE GET_INPUT_FILE_NAMES             ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE get_input_file_names_musica(hinfmt,                                 &
           grdbasfn,hisfile,nhisfile,&
           hdmpinopt,hdmpfheader,hdmpftrailer,&
           tintv_dmpin,tbgn_dmpin,tend_dmpin,&
           nhisfile_max)
!
!-----------------------------------------------------------------------
!
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!    7/17/2000.
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    hinfmt
!
!  OUTPUT:
!
!    grdbasfn,hisfile,nhisfile
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE
!
  INTEGER :: hinfmt ! input data format
  INTEGER :: hdmpinopt

  CHARACTER (LEN=666) :: hdmpftrailer
  CHARACTER (LEN=666) :: hdmpfheader
  REAL :: tintv_dmpin, tbgn_dmpin, tend_dmpin

  INTEGER :: nhisfile_max,nhisfile
  CHARACTER (LEN=666) :: grdbasfn
  CHARACTER (LEN=666) :: hisfile(nhisfile_max)

  INTEGER :: lengbf,nf,length
!
!-----------------------------------------------------------------------
!
!  Get the names of the input data files.
!
!-----------------------------------------------------------------------
!
  WRITE(6,'(a,i3)') 'Input hdmpinopt=', hdmpinopt
  WRITE(6,'(a,i3)') 'Input hinfmt   =', hinfmt
  WRITE(6,'(a,i3)') 'Input nhisfile =', nhisfile

  IF( hdmpinopt == 1 ) THEN

    CALL gthinfns_musica(hdmpfheader,hdmpftrailer,hinfmt,                      &
                  tintv_dmpin, tbgn_dmpin, tend_dmpin,                  &
                  grdbasfn,hisfile,nhisfile)

  END IF

  IF( nhisfile > nhisfile_max ) THEN

    WRITE(6,'(/a,a,I5,/a/)')                                            &
        'The number of history files to be processed',                  &
        ' exceeded the maximum number ',nhisfile_max,                   &
        'Please increase the size of array hisfile.'

  END IF

  lengbf =len_trim( grdbasfn )
  WRITE(6,'(/a,a)')'The grid base-state file name is ',                 &
                    grdbasfn(1:lengbf)

  DO nf=1,nhisfile
    WRITE(6,'(a,i3,a,a)')                                               &
        'History file No.',nf,' is ',trim(hisfile(nf))
  END DO
!

  RETURN
END SUBROUTINE get_input_file_names_musica
!
!##################################################################
!##################################################################
!######                                                      ######
!######                 SUBROUTINE GTHINFNS                  ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE gthinfns_musica(hdmpfheader,hdmpftrailer,hinfmt,                    &
           tintv_dmpin, tbgn_dmpin, tend_dmpin,                         &
           grdbasfn,hisfile,nhisfile)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Retrun a list of history file names given the start, end times
!  and time interval, as well as the name header and trailing string.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!    4/7/2000
!
!  MODIFICATION HISTORY:
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    hdmpfheader,hdmpftrailer,hinfmt
!    tintv_dmpin,tbgn_dmpin,tend_dmpin
!
!  OUTPUT:
!
!    grdbasfn,hisfile,nhisfile
!
!-----------------------------------------------------------------------
!
!  Variable Declarations:
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: hinfmt

  CHARACTER (LEN=666) :: hdmpfheader,hdmpftrailer
  REAL :: tintv_dmpin, tbgn_dmpin, tend_dmpin

  INTEGER :: nhisfile_max,nhisfile
  CHARACTER (LEN=666) :: grdbasfn
  PARAMETER(nhisfile_max=600)
  CHARACTER (LEN=666) :: hisfile(nhisfile_max)

  REAL :: time
  CHARACTER (LEN=80) :: timsnd
  INTEGER :: tmstrln
  INTEGER :: lheader,ltrailer
  INTEGER :: length,i
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!

  lheader = len_trim(hdmpfheader)

!------------------------------------------------------------------------
!
! Modif sylvain
!
!------------------------------------------------------------------------
!  IF( hinfmt == 1.OR.hinfmt == 0) THEN
!    grdbasfn = hdmpfheader(1:lheader)//'.bingrdbas'
!  ELSE IF( hinfmt == 2 ) THEN   ! Formatted ASCII dump
!    grdbasfn = hdmpfheader(1:lheader)//'.ascgrdbas'
!  ELSE IF( hinfmt == 3 ) THEN   ! HDF data dump
!    grdbasfn = hdmpfheader(1:lheader)//'.hdfgrdbas'
!  ELSE IF( hinfmt == 4 ) THEN   ! Packed binary dump
!    grdbasfn = hdmpfheader(1:lheader)//'.pakgrdbas'
!  ELSE IF( hinfmt == 5 ) THEN   ! Savi3D data dump

!-----------------------------------------------------------------------
!  For Savi3D data dump, the grid and base state information is
!  always written together with the other fields.
!-----------------------------------------------------------------------

!  ELSE IF( hinfmt == 6 ) THEN   ! Binary with skipping
!    grdbasfn = hdmpfheader(1:lheader)//'.bn2grdbas'
!  ELSE IF( hinfmt == 7 ) THEN   ! NetCDF format
!    grdbasfn = hdmpfheader(1:lheader)//'.netgrdbas'
!  ELSE IF( hinfmt == 8 ) THEN   ! Packed NetCDF format
!    grdbasfn = hdmpfheader(1:lheader)//'.npkgrdbas'
!  ELSE IF( hinfmt == 9 ) THEN   ! GrADS data dump

!-----------------------------------------------------------------------
!  For GrADS data dump, the grid and base state information is
!  always written together with the other fields.
!-----------------------------------------------------------------------

!  ELSE IF( hinfmt == 10 ) THEN  ! GRIB format
!    grdbasfn = hdmpfheader(1:lheader)//'.grbgrdbas'
!  END IF

!------------------------------------------------------------------------
!
! fin modif
!
!------------------------------------------------------------------------
  ltrailer= len_trim(hdmpftrailer)

  IF( ltrailer > 0 ) THEN
    length = LEN( grdbasfn)
    CALL strlnth( grdbasfn, length )
    grdbasfn(length+1:length+ltrailer)=hdmpftrailer(1:ltrailer)
  END IF

  time = tbgn_dmpin
  nhisfile = 0
  DO i=1,100000000

    IF( time > tend_dmpin + 0.01*tintv_dmpin ) GO TO 105
    nhisfile = nhisfile + 1

    IF( nhisfile > nhisfile_max) THEN
      WRITE(6,'(1x,a,i3,/1x,a,/1x,a,/1x,a)')                            &
          'The number of history files to be processed exceeded ',      &
          nhisfile_max,                                                 &
          ' please reduce the number of files to be processed',         &
          'in a single job, or edit the program and re-set parameter',  &
          ' nhisfile_max to a larger value. '
      CALL arpsstop('arpsstop called from GTHINFNS number of files'//   &
          'exceeded',1)
    END IF

    CALL cvttsnd( time , timsnd, tmstrln )

    hisfile(i)=' '

    IF( hinfmt == 1.OR.hinfmt == 0) THEN       ! Unformatted binary dump
      hisfile(i)(1:lheader+4+tmstrln)                                   &
!sylvain          =hdmpfheader(1:lheader)//'.bin'//timsnd(1:tmstrln)
          =hdmpfheader(1:lheader)//'.mus'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 2 ) THEN   ! Formatted ASCII dump
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.asc'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 3 ) THEN   ! HDF data dump
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.hdf'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 4 ) THEN   ! Packed binary dump
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.pak'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 5 ) THEN   ! Data dump for Savi3D
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.svi'
    ELSE IF( hinfmt == 6 ) THEN   ! Binary with skipping
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.bn2'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 7 ) THEN   ! NetCDF format
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.net'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 8 ) THEN   ! Packed NetCDF format
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.npk'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 9 ) THEN   ! Data dump for GrADS
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.gad'
    ELSE IF( hinfmt == 10 ) THEN   ! Data dump for GrADS
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.grb'//timsnd(1:tmstrln)
    ELSE IF( hinfmt == 11 ) THEN   ! Data dump for Vis5D
      hisfile(i)(1:lheader+4+tmstrln)                                   &
          =hdmpfheader(1:lheader)//'.v5d'//timsnd(1:tmstrln)
    END IF

    IF( ltrailer > 0 ) THEN
      length = len_trim( hisfile(i) )
      hisfile(i)(length+1:length+ltrailer)                              &
                =hdmpftrailer(1:ltrailer)
    END IF

    time = time + tintv_dmpin

  END DO

  105   CONTINUE

  RETURN
END SUBROUTINE gthinfns_musica

!
!##################################################################
!##################################################################
!######                                                      ######
!######                 SUBROUTINE PBLDEPTH                  ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE pbldepth(nx,ny,nz, u,v,w,ptprt,qv,ptbar,zp,j3, ptsflx,       &
           pbldpth,kcanopee)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calcualte time-dependent PBL depth.
!
!-----------------------------------------------------------------------
!
!  AUTHORS: V. Wong and X. Song
!  8/27/1994
!
!  Reference for option pbldopt=3 (not included yet):
!
!  1)" Simple Model of the Daytime Boundary Layer Height" by S-E.
!      Gryning and E. Batchvarova in 9th Symposium on Turbulence and
!      Diffusion, 379-382 (1990).
!  2) "A Rate Equation for the Nocturnal Boundary-Layer Height" by
!      F.T.M. Nieuwatadt and H. Tennekes in J. of Atmospheric Sciences
!      July 1981, pp. 1418-1428.
!
!  MODIFICATIONS:
!
!  3/6/1996 (M. Xue, V. Wong and Y. Liu)
!  Added option 2 for diagnostic calculatin of PBL depth.
!
!  06/06/96 (Ming Xue and Jinxing Zong)
!  PBL depth is now determined to be at the level where environmental
!  virtual potential temperate equals that at the first grid level.
!  Subroutine PBLDEPTH in sfcphy3d.f was modified.
!
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!
!
!    u        Total u-velocity (m/s)
!    v        Total v-velocity (m/s)
!    w        Total w-velocity (m/s)
!    ptprt    Perturbation potential temperature (K)
!    qv       Specific humidity (kg/kg)
!
!    ptbar    Base state potential temperature (K)
!
!    zp       The physical height coordinate defined at w-point of
!             staggered grid.
!    j3       Coordinate transformation Jacobian d(zp)/d(z)
!
!  OUTPUT:
!
!    pbldpth  Planetary boundary layer depth (m)
!
!  TEMPORARY:
!
!    ptv0     Work array for virtual pot. temp. at k=2 for scalar
!    ptv      Work array for virtual pot. temp.
!    parea    Work array for positive area
!    narea    Work array for negative area
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nx,ny,nz          ! The number grid points in 3 directions
  INTEGER :: kcanopee
!  INTEGER :: nt                ! Number of time levels
!  PARAMETER( nt=3 )

  REAL :: u      (nx,ny,nz) ! Total u-velocity (m/s)
  REAL :: v      (nx,ny,nz) ! Total v-velocity (m/s)
  REAL :: w      (nx,ny,nz) ! Total w-velocity (m/s)
  REAL :: ptprt  (nx,ny,nz) ! Perturbation potential temperature (K)
  REAL :: qv     (nx,ny,nz) ! Specific humidity (kg/kg)

  REAL :: ptbar  (nx,ny,nz) ! Base state potential temperature (K)

  REAL :: zp     (nx,ny,nz) ! The physical height coordinate defined at
                            ! w-point of staggered grid.
  REAL :: j3     (nx,ny,nz) ! Coordinate transformation Jacobian  d(zp)/d(z)

  REAL :: ptsflx (nx,ny)    ! Surface heat flux (K*kg/(s*m**2))

!  REAL :: pbldpth(nx,ny,nt) ! Planetary boundary layer depth (m)
  REAL :: pbldpth(nx,ny) ! Planetary boundary layer depth (m)

  REAL :: ptv0   (nx,ny)    ! Temporary work array
  REAL :: ptv    (nx,ny)    ! Temporary work array
  REAL :: parea  (nx,ny)    ! Temporary work array
  REAL :: narea  (nx,ny)    ! Temporary work array
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i, j, k
  REAL :: zptk0,ptvk0,zptk1,ptvk1,eps, amax,amin
  INTEGER :: pbldepth_set
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'phycst.inc'
  INCLUDE 'globcst.inc'
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!
!  IF ( pbldopt == 1 ) THEN

!    DO j=1,ny-1
!      DO i=1,nx-1
!        pbldpth(i,j,2)=pbldpth0
!      END DO
!    END DO

!  ELSE IF ( pbldopt == 2 ) THEN
!
!-----------------------------------------------------------------------
!
!  Diagnose the PBL depth based on the virtual potential temperature
!  profile. The PBL top is assumed to be at the level where the
!  environmental virtual potential temperature exceeds that at the
!  surface (first level above ground). If the atmosphere is stable
!  right above ground, the PBL depth is set to the thickness of the
!  layer below the first scalar point above ground.
!
!-----------------------------------------------------------------------
!
    DO j=1,ny-1
      DO i=1,nx-1
        ptv0(i,j)=(ptbar(i,j,kcanopee)+ptprt(i,j,kcanopee))*(1.+0.608*qv(i,j,kcanopee))
        parea(i,j) = 0.0
        narea(i,j) = 0.0
        pbldpth(i,j)=0.0  ! Set the initial depth to zero.
                            ! pbldpth also acts as a flag.
      END DO
    END DO

    eps = 1.0E-6
!
    DO k=kcanopee,nz-1

      DO j=1,ny-1
        DO i=1,nx-1

          IF( ABS(pbldpth(i,j)) < eps ) THEN
                              ! Check if pbldpth has been set.

            ptvk1=(ptbar(i,j,k  ) + ptprt(i,j,k  ))                     &
                       * (1. + 0.608*qv(i,j,k  ))
            ptvk0=(ptbar(i,j,k-1) + ptprt(i,j,k-1))                     &
                       * (1. + 0.608*qv(i,j,k-1))

            zptk0 = 0.5*(zp(i,j,k)+zp(i,j,k-1))
            zptk1 = 0.5*(zp(i,j,k+1)+zp(i,j,k))

            IF( ptvk1 > ptv0(i,j) ) THEN

              pbldpth(i,j) = zptk0 + (zptk1-zptk0)*                   &
                  (ptv0(i,j)-ptvk0)/(ptvk1-ptvk0) - zp(i,j,2)

            END IF

          END IF

        END DO
      END DO

    END DO

!-----------------------------------------------------------------------
!
!  When no stable layer is found above, the PBL top is at the model top.
!  The minimum PBL top height is at the first scalar point above ground.
!
!-----------------------------------------------------------------------

    pbldepth_set = 1

    DO j=1,ny-1
      DO i=1,nx-1
        IF(pbldpth(i,j) == 0.0) THEN
          pbldpth(i,j)=zp(i,j,nz-1)-zp(i,j,2)

          WRITE(6,'(/1x,a,a,2i4, 2(/1x,a,a))')                          &
              'Warning: The PBL is found to extend ',                   &
              'the entire model domain at i,j=',i,j,                    &
              'The atmosphere is either neutral or ',                   &
              'unstable throughout the domain depth.',                  &
              'In this case, PBL parameterization, if used, will operate', &
              ' on the entire domain depth.'
          pbldepth_set = 0
        END IF
        pbldpth(i,j) =                                                &
               MAX(pbldpth(i,j), 0.5*(zp(i,j,3)-zp(i,j,2)))
      END DO
    END DO

    IF(pbldepth_set == 0)THEN
      CALL a3dmax0(ptv0,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
      WRITE(6,'(1x,2(a,e13.6))')'Max sfc virtual temperature =',amax
    END IF

!  ELSE IF ( pbldopt == 3 ) THEN

!    WRITE(6,'(/5x,a,i3,a,2(/5x,a))')                                    &
!        'PBL depth calculation option=',pbldopt,' not avaiable.',       &
!        'please reset parameter pbldopt in input file. ',               &
!        'Program stopped in PBLDEPTH.'

!    CALL arpsstop('arpsstop called from PBLDEPTH pbldopt incorrect ',1)

!  END IF


  RETURN
END SUBROUTINE pbldepth

!
!##################################################################
!##################################################################
!######                                                      ######
!######                 SUBROUTINE PBLDEPTH                  ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE pbldepth_moy(nz,ptprt,qv,ptbar,zp,pbldpth,kcanopee,wpt)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calcualte time-dependent PBL depth.
!
!-----------------------------------------------------------------------
!
!  AUTHORS: V. Wong and X. Song
!  8/27/1994
!
!  Reference for option pbldopt=3 (not included yet):
!
!  1)" Simple Model of the Daytime Boundary Layer Height" by S-E.
!      Gryning and E. Batchvarova in 9th Symposium on Turbulence and
!      Diffusion, 379-382 (1990).
!  2) "A Rate Equation for the Nocturnal Boundary-Layer Height" by
!      F.T.M. Nieuwatadt and H. Tennekes in J. of Atmospheric Sciences
!      July 1981, pp. 1418-1428.
!
!  MODIFICATIONS:
!
!  3/6/1996 (M. Xue, V. Wong and Y. Liu)
!  Added option 2 for diagnostic calculatin of PBL depth.
!
!  06/06/96 (Ming Xue and Jinxing Zong)
!  PBL depth is now determined to be at the level where environmental
!  virtual potential temperate equals that at the first grid level.
!  Subroutine PBLDEPTH in sfcphy3d.f was modified.
!
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!
!
!    u        Total u-velocity (m/s)
!    v        Total v-velocity (m/s)
!    w        Total w-velocity (m/s)
!    ptprt    Perturbation potential temperature (K)
!    qv       Specific humidity (kg/kg)
!
!    ptbar    Base state potential temperature (K)
!
!    zp       The physical height coordinate defined at w-point of
!             staggered grid.
!    j3       Coordinate transformation Jacobian d(zp)/d(z)
!
!  OUTPUT:
!
!    pbldpth  Planetary boundary layer depth (m)
!
!  TEMPORARY:
!
!    ptv0     Work array for virtual pot. temp. at k=2 for scalar
!    ptv      Work array for virtual pot. temp.
!    parea    Work array for positive area
!    narea    Work array for negative area
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nz          ! The number grid points in 3 directions
  INTEGER :: kcanopee

  REAL :: ptprt  (nz) ! Perturbation potential temperature (K)
  REAL :: qv     (nz) ! Specific humidity (kg/kg)
  REAL :: wpt     (nz) ! 

  REAL :: ptbar  (nz) ! Base state potential temperature (K)

  REAL :: zp     (nz) ! The physical height coordinate defined at
                            ! w-point of staggered grid.
  REAL :: pbldpth ! Planetary boundary layer depth (m)

  REAL :: ptv0    ! Temporary work array
  REAL :: ptv    ! Temporary work array
  REAL :: parea    ! Temporary work array
  REAL :: narea    ! Temporary work array
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: k,kmax(1)
  REAL :: zptk0,ptvk0,zptk1,ptvk1,eps, amax,amin
  INTEGER :: pbldepth_set
  REAL, ALLOCATABLE :: diffpt(:)
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'phycst.inc'
  INCLUDE 'globcst.inc'
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!
!  IF ( pbldopt == 1 ) THEN

!    DO j=1,ny-1
!      DO i=1,nx-1
!        pbldpth(i,j,2)=pbldpth0
!      END DO
!    END DO

!  ELSE IF ( pbldopt == 2 ) THEN
!
!-----------------------------------------------------------------------
!
!  Diagnose the PBL depth based on the virtual potential temperature
!  profile. The PBL top is assumed to be at the level where the
!  environmental virtual potential temperature exceeds that at the
!  surface (first level above ground). If the atmosphere is stable
!  right above ground, the PBL depth is set to the thickness of the
!  layer below the first scalar point above ground.
!
!-----------------------------------------------------------------------
!
        ptv0=(ptbar(kcanopee)+ptprt(kcanopee))*(1.+0.608*qv(kcanopee))
        parea = 0.0
        narea = 0.0
        pbldpth=0.0  ! Set the initial depth to zero.
                            ! pbldpth also acts as a flag.

    eps = 1.0E-6
    
    ALLOCATE(diffpt(nz))
    diffpt=0.
!
    DO k=kcanopee,nz-2

            ptvk1=(ptbar(k+1  ) + ptprt(k+1  ))                     &
                       * (1. + 0.608*qv(k+1  ))
            ptvk0=(ptbar(k-1) + ptprt(k-1))                     &
                       * (1. + 0.608*qv(k-1))
            
            zptk0 = 0.5*(zp(k)+zp(k-1))
            zptk1 = 0.5*(zp(k+2)+zp(k+1))

            diffpt(k)= (ptvk1-ptvk0)/(zptk1-zptk0)

    END DO
    
    !kmax=MAXLOC(diffpt)
    !pbldpth = zp(kmax(1)) + 0.5*(zp(kmax(1)+1)-zp(kmax(1)))

    kmax=MINLOC(wpt(kcanopee+1:nz-2))+kcanopee
    pbldpth = zp(kmax(1)) + 0.5*(zp(kmax(1)+1)-zp(kmax(1)))

    DEALLOCATE(diffpt)

!-----------------------------------------------------------------------
!
!  When no stable layer is found above, the PBL top is at the model top.
!  The minimum PBL top height is at the first scalar point above ground.
!
!-----------------------------------------------------------------------

    pbldepth_set = 1

        IF(pbldpth == 0.0) THEN
          pbldpth=zp(nz-1)-zp(2)

          WRITE(6,'(/1x,a,a,2i4, 2(/1x,a,a))')                          &
              'Warning: The PBL is found to extend ',                   &
              'the entire model domain',                    &
              'The atmosphere is either neutral or ',                   &
              'unstable throughout the domain depth.',                  &
              'In this case, PBL parameterization, if used, will operate', &
              ' on the entire domain depth.'
          pbldepth_set = 0
        END IF
        pbldpth =                                                &
               MAX(pbldpth, 0.5*(zp(3)-zp(2)))

!    IF(pbldepth_set == 0)THEN
!      CALL a3dmax0(ptv0,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
!      WRITE(6,'(1x,2(a,e13.6))')'Max sfc virtual temperature =',amax
!    END IF

!  ELSE IF ( pbldopt == 3 ) THEN

!    WRITE(6,'(/5x,a,i3,a,2(/5x,a))')                                    &
!        'PBL depth calculation option=',pbldopt,' not avaiable.',       &
!        'please reset parameter pbldopt in input file. ',               &
!        'Program stopped in PBLDEPTH.'

!    CALL arpsstop('arpsstop called from PBLDEPTH pbldopt incorrect ',1)

!  END IF


  RETURN
    END SUBROUTINE pbldepth_moy

    !
!##################################################################
!##################################################################
!######                                                      ######
!######                 SUBROUTINE PBLDEPTH                  ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE pbldepth_moy_old(nz,ptprt,qv,ptbar,zp,pbldpth,kcanopee)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Calcualte time-dependent PBL depth.
!
!-----------------------------------------------------------------------
!
!  AUTHORS: V. Wong and X. Song
!  8/27/1994
!
!  Reference for option pbldopt=3 (not included yet):
!
!  1)" Simple Model of the Daytime Boundary Layer Height" by S-E.
!      Gryning and E. Batchvarova in 9th Symposium on Turbulence and
!      Diffusion, 379-382 (1990).
!  2) "A Rate Equation for the Nocturnal Boundary-Layer Height" by
!      F.T.M. Nieuwatadt and H. Tennekes in J. of Atmospheric Sciences
!      July 1981, pp. 1418-1428.
!
!  MODIFICATIONS:
!
!  3/6/1996 (M. Xue, V. Wong and Y. Liu)
!  Added option 2 for diagnostic calculatin of PBL depth.
!
!  06/06/96 (Ming Xue and Jinxing Zong)
!  PBL depth is now determined to be at the level where environmental
!  virtual potential temperate equals that at the first grid level.
!  Subroutine PBLDEPTH in sfcphy3d.f was modified.
!
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    nx       Number of grid points in the x-direction (east/west)
!    ny       Number of grid points in the y-direction (north/south)
!    nz       Number of grid points in the vertical
!
!
!    u        Total u-velocity (m/s)
!    v        Total v-velocity (m/s)
!    w        Total w-velocity (m/s)
!    ptprt    Perturbation potential temperature (K)
!    qv       Specific humidity (kg/kg)
!
!    ptbar    Base state potential temperature (K)
!
!    zp       The physical height coordinate defined at w-point of
!             staggered grid.
!    j3       Coordinate transformation Jacobian d(zp)/d(z)
!
!  OUTPUT:
!
!    pbldpth  Planetary boundary layer depth (m)
!
!  TEMPORARY:
!
!    ptv0     Work array for virtual pot. temp. at k=2 for scalar
!    ptv      Work array for virtual pot. temp.
!    parea    Work array for positive area
!    narea    Work array for negative area
!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: nz          ! The number grid points in 3 directions
  INTEGER :: kcanopee

  REAL :: ptprt  (nz) ! Perturbation potential temperature (K)
  REAL :: qv     (nz) ! Specific humidity (kg/kg)

  REAL :: ptbar  (nz) ! Base state potential temperature (K)

  REAL :: zp     (nz) ! The physical height coordinate defined at
                            ! w-point of staggered grid.
  REAL :: pbldpth ! Planetary boundary layer depth (m)

  REAL :: ptv0    ! Temporary work array
  REAL :: ptv    ! Temporary work array
  REAL :: parea    ! Temporary work array
  REAL :: narea    ! Temporary work array
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: k
  REAL :: zptk0,ptvk0,zptk1,ptvk1,eps, amax,amin
  INTEGER :: pbldepth_set
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'phycst.inc'
  INCLUDE 'globcst.inc'
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!
!  IF ( pbldopt == 1 ) THEN

!    DO j=1,ny-1
!      DO i=1,nx-1
!        pbldpth(i,j,2)=pbldpth0
!      END DO
!    END DO

!  ELSE IF ( pbldopt == 2 ) THEN
!
!-----------------------------------------------------------------------
!
!  Diagnose the PBL depth based on the virtual potential temperature
!  profile. The PBL top is assumed to be at the level where the
!  environmental virtual potential temperature exceeds that at the
!  surface (first level above ground). If the atmosphere is stable
!  right above ground, the PBL depth is set to the thickness of the
!  layer below the first scalar point above ground.
!
!-----------------------------------------------------------------------
!
        ptv0=(ptbar(kcanopee)+ptprt(kcanopee))*(1.+0.608*qv(kcanopee))
        parea = 0.0
        narea = 0.0
        pbldpth=0.0  ! Set the initial depth to zero.
                            ! pbldpth also acts as a flag.

    eps = 1.0E-6
!
    DO k=kcanopee,nz-1

          IF( ABS(pbldpth) < eps ) THEN
                              ! Check if pbldpth has been set.

            ptvk1=(ptbar(k  ) + ptprt(k  ))                     &
                       * (1. + 0.608*qv(k  ))
            ptvk0=(ptbar(k-1) + ptprt(k-1))                     &
                       * (1. + 0.608*qv(k-1))

            zptk0 = 0.5*(zp(k)+zp(k-1))
            zptk1 = 0.5*(zp(k+1)+zp(k))

            IF( ptvk1 > ptv0 ) THEN

              pbldpth = zptk0 + (zptk1-zptk0)*                   &
                  (ptv0-ptvk0)/(ptvk1-ptvk0) - zp(2)

            END IF

          END IF

    END DO

!-----------------------------------------------------------------------
!
!  When no stable layer is found above, the PBL top is at the model top.
!  The minimum PBL top height is at the first scalar point above ground.
!
!-----------------------------------------------------------------------

    pbldepth_set = 1

        IF(pbldpth == 0.0) THEN
          pbldpth=zp(nz-1)-zp(2)

          WRITE(6,'(/1x,a,a,2i4, 2(/1x,a,a))')                          &
              'Warning: The PBL is found to extend ',                   &
              'the entire model domain',                    &
              'The atmosphere is either neutral or ',                   &
              'unstable throughout the domain depth.',                  &
              'In this case, PBL parameterization, if used, will operate', &
              ' on the entire domain depth.'
          pbldepth_set = 0
        END IF
        pbldpth =                                                &
               MAX(pbldpth, 0.5*(zp(3)-zp(2)))

!    IF(pbldepth_set == 0)THEN
!      CALL a3dmax0(ptv0,1,nx,1,nx-1,1,ny,1,ny-1,1,1,1,1,amax,amin)
!      WRITE(6,'(1x,2(a,e13.6))')'Max sfc virtual temperature =',amax
!    END IF

!  ELSE IF ( pbldopt == 3 ) THEN

!    WRITE(6,'(/5x,a,i3,a,2(/5x,a))')                                    &
!        'PBL depth calculation option=',pbldopt,' not avaiable.',       &
!        'please reset parameter pbldopt in input file. ',               &
!        'Program stopped in PBLDEPTH.'

!    CALL arpsstop('arpsstop called from PBLDEPTH pbldopt incorrect ',1)

!  END IF


  RETURN
    END SUBROUTINE pbldepth_moy_old
    
!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE A3DMAX0                    ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE a3dmax0(a,m1,m2,i1,i2,n1,n2,j1,j2,l1,l2,k1,k2,               &
           amax,amin)
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Find the maximum and minimum of a 3-D array, a, in a specified
!  subdomain.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Ming Xue
!  10/01/91.
!
!  MODIFICATION HISTORY:
!
!  5/06/92 (M. Xue)
!  Added full documentation.
!
!  9/10/94 (Weygandt & Y. Lu)
!  Cleaned up documentation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    a        A 3-D array whose max. and min. values are sought here.
!
!    m1,m2    i-index of array, a.
!    i1,i2    i-index defining a subdomain of array, a, where
!             the max. and min. of the array is sought
!
!    n1,n2    j-index of array, a.
!    j1,j2    j-index defining a subdomain of array, a, where
!             the max. and min. of the array is sought
!
!    l1,l2    k-index of array, a.
!    k1,k2    k-index defining a subdomain of array, a, where
!             the max. and min. of the array is sought
!
!
!  OUTPUT:
!
!    amax     The maximum value of an array, a, in a specified
!             subdomain.
!    amin     The minimum value of an array, a, in a specified
!             subdomain.
!
!-----------------------------------------------------------------------
!

!
!-----------------------------------------------------------------------
!
!  Variable Declarations.
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: m1,n1,l1,m2,n2,l2
  REAL :: a(m1:m2,n1:n2,l1:l2)

  REAL :: amin, amax
!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  INTEGER :: i1,i2,j1,j2,k1,k2,i,j,k
!
!-----------------------------------------------------------------------
!
!  Include files:
!
!-----------------------------------------------------------------------
!
  INCLUDE 'globcst.inc'
  INCLUDE 'mp.inc'            ! Message passing parameters.
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  amax=a(i1,j1,k1)

  DO k=k1,k2
    DO j=j1,j2
      DO i=i1,i2
        amax = MAX(amax, a(i,j,k))
      END DO
    END DO
  END DO

  amin=a(i1,j1,k1)

  DO k=k1,k2
    DO j=j1,j2
      DO i=i1,i2
        amin = MIN(amin, a(i,j,k))
      END DO
    END DO
  END DO

!  IF (mp_opt > 0) CALL mpmax0(amax,amin)

  RETURN
END SUBROUTINE a3dmax0

!
!##################################################################
!##################################################################
!######                                                      ######
!######                SUBROUTINE JULDAY                     ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!

SUBROUTINE julday( year, month, day, jday )
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Compute Julian day from year, month, and day
!
!  Start from 1 (Jan. 1) to 365, or 366 for leap year (Dec. 31)
!
!  The rule is that a year will be a leap year if
!
!    the year can be divided by 400, or
!    the year can by divided by 4, but not by 100
!
!  Form this rule year 1972, 1984, 1996, and 2000 are leap years,
!  but 1700, 1800 and 1900 are not.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Yuhe Liu
!  07/29/93
!
!  MODIFICATIONS:
!
!  05/06/1998 (Yuhe Liu)
!  Corrected the leap year calculation.
!
!-----------------------------------------------------------------------
!
!  INPUT:
!
!    year       Reference calendar year
!    month      Reference monthe of the year
!    day        Reference day of the month
!
!    OUTPUT:
!
!    jday       Julian day, start from 1 -- Jan. 1 to 365 -- Dec. 31
!
!-----------------------------------------------------------------------
!
  IMPLICIT NONE

  INTEGER :: year, month, day, jday
  INTEGER :: lpyear, lp

  INTEGER :: mndys(12)     ! Day numbers for each month
  DATA mndys/0,31,59,90,120,151,181,212,243,273,304,334/
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!  Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
  IF ( MOD(year,400) == 0 .OR.                                          &
         (MOD(year,4) == 0 .AND. MOD(year,100) /= 0 ) ) THEN
    lpyear = 1
  ELSE
    lpyear = 0
  END IF

  lp = 0
  IF ( month > 2 ) lp = lpyear

  jday = mndys(month) + day + lp

  RETURN
END SUBROUTINE julday
!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                 SUBROUTINE INTERP                    ######
!######                                                      ######
!######                     Developed by                     ######
!######                    Sylvain Dupont                    ######
!######                         INRAE                        ######
!######                                                      ######
!##################################################################
!##################################################################


subroutine INTERP(nx,nq,dx,dy,x,y,xs,ys,table,table_s)

implicit none

! local variables
integer, parameter               :: iprec=4
integer                          :: nx,nq
real(kind=iprec), dimension(nx)    :: x,y
real(kind=iprec)               :: dx,dy
real(kind=iprec), dimension(nq)   :: xs,ys
real(kind=iprec), dimension(nx*nx)   :: table
real(kind=iprec), dimension(nq)       :: table_s
integer :: ii,jj,k

DO k=1,nq
ii = int((xs(k)-x(1))/dx) + 1  
jj = int((ys(k)-y(1))/dy) + 1

CALL PONDER_2D(dx,dy,xs(k),ys(k),table((jj-1)*nx+ii),table((jj-1)*nx+ii+1),table((jj+1-1)*nx+ii+1), &
                           table((jj+1-1)*nx+ii),x(ii),y(jj),ii,jj,table_s(k))
!CALL PONDER_2D(xs,ys,table(ii,jj),table(ii+1,jj),table(ii+1,jj+1), &
!                     table(ii,jj+1),x(ii)+0.5*dx,y(jj)+0.5*dy,ii,jj,table_s)

!print *,'table_s=',table_s
ENDDO

return
end subroutine INTERP

!
!##################################################################
!##################################################################
!######                                                      ######
!######                 SUBROUTINE PONDER                    ######
!######                                                      ######
!######                     Developed by                     ######
!######                    Sylvain Dupont                    ######
!######                         INRAE                        ######
!######                                                      ######
!##################################################################
!##################################################################

SUBROUTINE PONDER_2D(dx,dy,xx,yy,a,b,c,d,ax,ay,ii,jj,apond)

!
!#######################################################################
!
!     PURPOSE:
!
!     Ponderation of a variable of the grid in function
!     of the fluid particles positions by root distance of the nodes.
!
!#######################################################################
!
!     AUTHOR: C. A. Aguirre
!     9/2002 
!
!#######################################################################
!
!     INPUT:
!
! a    value of the array at ponderer first positions (ii,jj,kk)
! b       .  .   .    .    .     .    second    .     (ii+1,jj,kk)
! c       .  .   .    .    .     .    three     .     (ii+1,jj+1,kk)
! d       .  .   .    .    .     .    four      .     (ii,jj+1,kk)
! e       .  .   .    .    .     .    fove      .     (ii,jj,kk+1)
! f       .  .   .    .    .     .    six       .     (ii+1,jj,kk+1)
! g       .  .   .    .    .     .    seven     .     (ii+1,jj+1,kk+1)
! h       .  .   .    .    .     .    eigth     .     (ii,jj+1,kk+1)
!
!       xx   x position of the fluid particles in physical space (m)
!       yx   y position of the fluid particles in physical space (m)
!       zx   z position of the fluid particles in physical space (m)
!
!       x    x coordinate of grid points in physical/comp. space (m)
!       y    y coordinate of grid points in physical/comp. space (m)
!       zp   Vertical coordinate of grid points in physical space (m)
!       
!       ii   x position of the fluid particle into the grid
!       jj   y position of the fluid particle into the grid
!       kk   z position of the fluid particle into the grid
!
!     OUTPUT:
!
!       apond  array pondere by root of distance at the eight nodes grid
!
!
!#######################################################################
!
!     Variable Declarations:
!
!#######################################################################
!
  IMPLICIT NONE
  
  REAL :: a,b,c,d     ! eigth positions array  
  INTEGER :: ii,jj,kk          ! position of the solid particles
  
!#######################################################################
!
!     Include files:
!
!#######################################################################
!

  REAL :: apond      
  REAL :: xx,yy,zz
  REAL :: ax,ay
  REAL :: dx,dy

!
!-----------------------------------------------------------------------
!
!  Misc. local variables:
!
!-----------------------------------------------------------------------
!
  REAL :: C1,C2,C3,C4,DT
  REAL :: C1a,C2a,C3a,C4a
      
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!
!     Beginning of executable code...
!
!@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
!

  C1=(xx-ax)**2.+(yy-ay)**2.
  C2=(xx-(ax+dx))**2.+(yy-ay)**2.
  C3=(xx-(ax+dx))**2.+(yy-(ay+dy))**2.
  C4=(xx-ax)**2.+(yy-(ay+dy))**2.

  IF (C1.eq.0.0) THEN
     apond=a
  ELSEIF (C2.eq.0.0) THEN
     apond=b
  ELSEIF (C3.eq.0.0) THEN
     apond=c
  ELSEIF (C4.eq.0.0) THEN
     apond=d
  ELSE
     
     C1a=a/C1
     
     C2a=b/C2
     
     C3a=c/C3
     
     C4a=d/C4
     
     DT=1./C1+1./C2+1./C3+1./C4
     
     apond =(C1a+C2a+C3a+C4a)/DT

  ENDIF
       
  RETURN
    END SUBROUTINE PONDER_2D

    !
!
!##################################################################
!##################################################################
!######                                                      ######
!######             SUBROUTINE AUTOCORRELATION               ######
!######                                                      ######
!######                     Developed by                     ######
!######                    Sylvain Dupont                    ######
!######                         INRAE                        ######
!######                                                      ######
!##################################################################
!##################################################################


subroutine AUTOCORRELATION(nxx,nz,Nline,nq,dx,zpscal,u_interp,w_interp,curtim)

implicit none

integer                          :: nxx,nz,Nline
integer, dimension(Nline)     :: nq
real, dimension(nz)              :: zpscal
real, dimension(nxx,nz,Nline)   :: u_interp,w_interp
real                             :: dx,curtim

integer :: i,k,line,ip,nx,nx_tot,np
integer :: icorrel,kcorrel
real, allocatable, dimension(:,:,:) :: u,w
real, allocatable, dimension(:,:) :: Ruu2d,u2d,uu2d,Ruu2d_tot
real, allocatable, dimension(:,:,:) :: Ruu2d_line
real, allocatable, dimension(:,:) :: Rww2d,w2d,ww2d,Rww2d_tot
real, allocatable, dimension(:,:,:) :: Rww2d_line

CHARACTER *6 timsnd	! string contain time in second format.

!--------------------------------------------------------

nx=201
icorrel=100
kcorrel=10

nx_tot=minval(nq)
np=int(nx_tot/nx)
print *,'np, nx_tot=',np,nx_tot

allocate(u(nx,nz,np),w(nx,nz,np))

allocate(Ruu2d(nx,nz),u2d(nx,nz),uu2d(nx,nz))
allocate(Ruu2d_line(nx,nz,Nline),Ruu2d_tot(nx,nz))
allocate(Rww2d(nx,nz),w2d(nx,nz),ww2d(nx,nz))
allocate(Rww2d_line(nx,nz,Nline),Rww2d_tot(nx,nz))
Ruu2d_line=0.
Ruu2d_tot=0.
Rww2d_line=0.
Rww2d_tot=0.

DO line=1,Nline
    
  Ruu2d=0.
  u2d=0.
  uu2d=0.
  Rww2d=0.
  w2d=0.
  ww2d=0.

  DO k=2,nz-1
    DO ip=1,np
    u(1:nx,k,ip)=u_interp(nx*(ip-1)+1:nx*ip,k,line)
    w(1:nx,k,ip)=w_interp(nx*(ip-1)+1:nx*ip,k,line)
    ENDDO
  ENDDO
  

  DO ip=1,np
  DO k=2,nz-1
  DO i=1,nx
     Ruu2d(i,k)=Ruu2d(i,k)+u(icorrel,kcorrel,ip)*u(i,k,ip)
     u2d(i,k)=u2d(i,k)+u(i,k,ip)
     uu2d(i,k)=uu2d(i,k)+u(i,k,ip)*u(i,k,ip)
     Rww2d(i,k)=Rww2d(i,k)+w(icorrel,kcorrel,ip)*w(i,k,ip)
     w2d(i,k)=w2d(i,k)+w(i,k,ip)
     ww2d(i,k)=ww2d(i,k)+w(i,k,ip)*w(i,k,ip)
  ENDDO
  ENDDO      
  ENDDO
  Ruu2d=Ruu2d/np
  u2d=u2d/np
  uu2d=uu2d/np
  Rww2d=Rww2d/np
  w2d=w2d/np
  ww2d=ww2d/np
            
  DO k=2,nz-1
  DO i=1,nx
     Ruu2d(i,k)=Ruu2d(i,k) - u2d(icorrel,kcorrel)*u2d(i,k)
     uu2d(i,k)=uu2d(i,k) - u2d(i,k)*u2d(i,k)
     Ruu2d(i,k)=Ruu2d(i,k)/sqrt(abs(uu2d(icorrel,kcorrel)*uu2d(i,k)))
     Rww2d(i,k)=Rww2d(i,k) - w2d(icorrel,kcorrel)*w2d(i,k)
     ww2d(i,k)=ww2d(i,k) - w2d(i,k)*w2d(i,k)
     Rww2d(i,k)=Rww2d(i,k)/sqrt(abs(ww2d(icorrel,kcorrel)*ww2d(i,k)))
  ENDDO
  ENDDO
  Ruu2d_line(:,:,line)=Ruu2d(:,:)
  Ruu2d_tot=Ruu2d_tot+Ruu2d_line(:,:,line)/Nline
  Rww2d_line(:,:,line)=Rww2d(:,:)
  Rww2d_tot=Rww2d_tot+Rww2d_line(:,:,line)/Nline

ENDDO !line

deallocate(u,w)
deallocate(Ruu2d,u2d,uu2d,Rww2d,w2d,ww2d)
deallocate(Ruu2d_line,Rww2d_line)

WRITE ( UNIT = timsnd, FMT = '(i6.6)') Nint( curtim)

OPEN ( 11, FILE = trim('Autocorrelation_'//timsnd//'.plt'),FORM = 'formatted', STATUS = 'unknown')
WRITE (11,*)'TITLE = "ARPS"'
WRITE (11,'(a)')'VARIABLES="x","z","Ruu","Rww"&
	   '
WRITE (11,*)'ZONE T="ARPS", I=', nx,'J=',nz-2
DO k=2,nz-1
DO i=1,nx
   WRITE(11,*) (i-icorrel)*dx,zpscal(k),Ruu2d_tot(i,k),Rww2d_tot(i,k)
ENDDO
ENDDO
CLOSE(11)

deallocate(Ruu2d_tot,Rww2d_tot)


return
end subroutine AUTOCORRELATION
