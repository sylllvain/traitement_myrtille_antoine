!
!
!##################################################################
!##################################################################
!######                                                      ######
!######                    INDTFLG.INC                       ######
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
!  Common block holding the input data flags (control parameters).
!
!  Modifications:
!
!  3/12/96 (Ming Xue)
!  Added parameter tkein.
!
!-----------------------------------------------------------------------
!
  INTEGER :: grdin,basin,varin,mstin,rainin,prcin,icein,tkein,trbin,    &
          sfcin,landin,totin,radin,flxin,snowcin,snowin
  COMMON /inflags/ grdin,basin,varin,mstin,rainin,prcin,icein,          &
          tkein,trbin,sfcin,landin,totin,radin,flxin,snowcin,snowin

