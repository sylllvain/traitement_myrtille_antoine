!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                       POLLEN.INC                     ######
!######                                                      ######
!######                     Developed by                     ######
!######     Center for Analysis and Prediction of Storms     ######
!######                University of Oklahoma                ######
!######                                                      ######
!##################################################################
!##################################################################
!
!
!-----------------------------------------------------------------------
!
!  PURPOSE:
!
!  Include file 'pollen.inc' for ARPS
!
!  This file defines the parameters and common blocks for the
!  pollen concentration computation.
!
!-----------------------------------------------------------------------
!
!  AUTHOR: Yuhe Liu
!  08/22/1994
!
!  MODIFICATION HISTORY:
!
!  05/09/1995 (Yuhe Liu)
!  Added a new namelist input parameter, brlxhw.
!  Changed definition of ngbrz from PARAMETER to NAMELIST input.
!  (See initpara3d.f)
!
!-----------------------------------------------------------------------
!
   INTEGER :: nbin ! number of dust bins
   PARAMETER( nbin = 9 )    

   REAL :: rhosolid_pol !solid particle density
   REAL :: dpsolid_pol(nbin) !solid particle density
   REAL :: edust(3) !binding energy

   PARAMETER( rhosolid_pol = 2380. )    
   PARAMETER( dpsolid_pol = (/0.33e-6,0.96e-6,1.97e-6,3.06e-6,4.20e-6,5.18e-6,6.54e-6,10.43e-6,19.42e-6/)) !in meter
   !PARAMETER( edust = (/3.61e-7,3.52e-7,3.46e-7/)) !in kgm²/s²
   PARAMETER( edust = (/1.81e-9,1.76e-9,1.73e-9/)) !in 10^-3 kgm²/s²
!
!-----------------------------------------------------------------------
!
!  When EXBC option is turned on, i.e., lbcopt=2, set
!
!    nxebc=nx, nyebc=ny, nzebc=nz.
!
!  They are defined in dims.inc.
!
!-----------------------------------------------------------------------
!
!
!-----------------------------------------------------------------------
!
!  Pointers to EXBC varaiables in the EXBC buffer array
!
!-----------------------------------------------------------------------
!
  INTEGER :: npol0exb

  COMMON /pollen0/npol0exb
!
!-----------------------------------------------------------------------
!
!  Pointers to EXBC time tendencies in the EXBC buffer array
!
!-----------------------------------------------------------------------
!
  INTEGER :: npoldtexb

  COMMON /exbcompol1/npoldtexb

!-----------------------------------------------------------------------
  INTEGER :: pollen         ! Particle option.
                             ! = 0, no pollen.
                             ! = 1, pollen.
  
  COMMON /pollen2/ pollen

!-----------------------------------------------------------------------

  INTEGER :: polin
  COMMON /pollen3/ polin 

!-----------------------------------------------------------------------

  INTEGER :: polout          ! Moist variable output option.
                             ! = 0, no pollen variables output
                             ! = 1, pol output.
  COMMON /pollen4/ polout

!-----------------------------------------------------------------------

  INTEGER :: nudgpol

  COMMON /pollen5/ nudgpol

!-----------------------------------------------------------------------

  INTEGER :: polbcrd                ! Flag for pol in EXBC file

  COMMON /pollen6/polbcrd

!-----------------------------------------------------------------------

  REAL :: pol_source_int,vset(nbin),Rsusp,Lveg                

  COMMON /pollen7/pol_source_int,vset,Rsusp,Lveg

!-----------------------------------------------------------------------

  INTEGER :: polexout         ! Flag to dump pol into EXBC file
                             ! = 0, no EXBC dumping
                             ! = 1, EXBC dumping if exbcdmp \= 0

  COMMON /pollen8/polexout

!-----------------------------------------------------------------------
  INTEGER :: polebc    ! east   boundary condition option for pollen.
  INTEGER :: polwbc    ! west   boundary condition option for pollen.
  INTEGER :: polnbc    ! north  boundary condition option for pollen.
  INTEGER :: polsbc    ! south  boundary condition option for pollen.

  INTEGER :: polebc_global    ! east   boundary condition option for pollen.
  INTEGER :: polwbc_global    ! west   boundary condition option for pollen.
  INTEGER :: polnbc_global    ! north  boundary condition option for pollen.
  INTEGER :: polsbc_global    ! south  boundary condition option for pollen.

  COMMON /pollen9/polebc,polwbc,polnbc,polsbc,polebc_global,polwbc_global,&
                  polnbc_global,polsbc_global

