!=======================================================================
!  Module TECIO_M999
!
!  Convention des sorties (comme ../traitement_musica_vortex) : les
!  valeurs non definies (NaN, +/-Inf) sont ecrites -999.
!
!  TECDAT_M999 remplace TECDAT112 (API TecIO 112, donnees REAL(4),
!  IsDouble = 0) : copie des N valeurs, NaN/Inf -> -999, puis TECDAT112.
!  Les tableaux du programme ne sont pas modifies.
!
!  Les fichiers texte sont traites par nan2m999.sh (appele par run.sh).
!=======================================================================
MODULE tecio_m999

  USE I_TECIO
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite

  IMPLICIT NONE

  REAL(4), PARAMETER :: undef_m999 = -999.

CONTAINS

  INTEGER(4) FUNCTION tecdat_m999(N, FieldData, IsDouble)
    INTEGER(4), INTENT(IN) :: N
    REAL(4),    INTENT(IN) :: FieldData(*)
    INTEGER(4), INTENT(IN) :: IsDouble

    REAL(4), ALLOCATABLE :: buf(:)
    INTEGER(4) :: n_loc, isd_loc

    IF (IsDouble /= 0) STOP 'TECDAT_M999 : seules les donnees REAL(4) (IsDouble=0) sont prevues'

    n_loc   = N
    isd_loc = IsDouble
    ALLOCATE(buf(n_loc))
    buf(1:n_loc) = FieldData(1:n_loc)
    WHERE (.NOT. ieee_is_finite(buf)) buf = undef_m999
    tecdat_m999 = TECDAT112(n_loc, buf, isd_loc)
    DEALLOCATE(buf)
  END FUNCTION tecdat_m999

END MODULE tecio_m999
