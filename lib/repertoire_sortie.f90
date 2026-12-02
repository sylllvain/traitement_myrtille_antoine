!=======================================================================
!  Module REPERTOIRE_SORTIE
!
!  Repertoire ou sont ecrits TOUS les fichiers produits par le programme
!  (directory_output de la namelist, fixe par lire_parametres).
!
!  fsortie(nom) : chemin du fichier nom dans le repertoire de sortie
!  dsortie()    : repertoire de sortie ('.' s'il est vide), par exemple
!                 pour le repertoire des fichiers temporaires de TecIO
!=======================================================================
MODULE repertoire_sortie

  IMPLICIT NONE

  CHARACTER(LEN=666) :: dir_sortie = ''   ! termine par '/' (ou vide)

CONTAINS

  FUNCTION fsortie(nom) RESULT(chemin)
    CHARACTER(LEN=*), INTENT(IN) :: nom
    CHARACTER(LEN=:), ALLOCATABLE :: chemin
    chemin = trim(dir_sortie)//trim(adjustl(nom))
  END FUNCTION fsortie

  FUNCTION dsortie() RESULT(rep)
    CHARACTER(LEN=:), ALLOCATABLE :: rep
    IF (len_trim(dir_sortie) == 0) THEN
      rep = '.'
    ELSE
      rep = trim(dir_sortie)
    ENDIF
  END FUNCTION dsortie

END MODULE repertoire_sortie
