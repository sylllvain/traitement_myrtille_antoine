#!/bin/bash
#=======================================================================
#  Lancement du traitement statistique ARPS-MuSICA sur Irene-Rome (TGCC)
#  Programme : Statistic_ARPS_full_SD.f90  ->  ./statistic_arps_full
#
#  Partition rome : noeuds AMD de 128 coeurs, ~228 Go utilisables,
#  soit ~1.8 Go par coeur.
#
#  Soumission :  ccc_msub run_irene.sh     Suivi : ccc_mpp -u $USER
#  Bilan (memoire, temps) apres le job :  ccc_macct <jobid>
#
#  Le code est sequentiel (un seul processus, pas encore d'OpenMP) : on
#  demande des coeurs uniquement pour la memoire, que le TGCC attribue au
#  prorata du nombre de coeurs (-c). -c 32 = ~57 Go ; -c 128 = noeud entier.
#  Si le job est tue faute de memoire (OOM), augmenter -c.
#
#  Variables lues par le programme : directory_input (termine par '/'),
#  prefix_string, tintv_dmpin_string, tbgn_dmpin_string, tend_dmpin_string,
#  nb_fil_string (vide = calcule ; sinon doit valoir (tend-tbgn)/tintv+1),
#  moy_temps_string (0/1/2, defaut 1) et duree_moy_string (s, defaut 1800).
#  Les autres options restent codees en dur dans le programme principal.
#  Les sorties sont ecrites dans OUTDIR (par defaut le repertoire de soumission) ;
#  NaN/Inf y sont ecrits -999. (nan2m999.sh et TECDAT_M999).
#=======================================================================
#MSUB -r stat_arps_full
#MSUB -q rome
#MSUB -n 1
#MSUB -c 32
#MSUB -T 14400
#MSUB -A <projet>
#MSUB -m scratch,work,store
#MSUB -o stat_arps_full_%I.o
#MSUB -e stat_arps_full_%I.e

set -u
SUBMIT_DIR="${BRIDGE_MSUB_PWD:-$(cd "$(dirname "$0")" && pwd)}"
cd "$SUBMIT_DIR" || exit 1

# Environnement : memes modules que pour 'make' (bibliotheques Intel et MKL)
module load intel mkl 2>/dev/null || echo "Attention : 'module load intel mkl' a echoue" >&2

# 1. Parametres du programme ; directory_input doit se terminer par '/'
#    Mettre les donnees sur le scratch (Lustre), pas sur le home.
export directory_input="${directory_input:-$CCCSCRATCHDIR/BRfoc/}"
case "$directory_input" in */) ;; *) directory_input="$directory_input/" ;; esac
export prefix_string=${prefix_string:-BRfoc}
export tintv_dmpin_string=${tintv_dmpin_string:-300}
export tbgn_dmpin_string=${tbgn_dmpin_string:-0}
export tend_dmpin_string=${tend_dmpin_string:-300}
export nb_fil_string=${nb_fil_string:-}
# Moyenne temporelle des sorties HETEROGENY (Champs_y, Champs_y_soil, Profil_moy_y) :
#   0 = pas de moyenne (une zone par fichier), 1 = moyenne sur tous les fichiers,
#   2 = moyenne par periodes de duree_moy_string secondes (periode incomplete ignoree)
export moy_temps_string=${moy_temps_string:-1}
export duree_moy_string=${duree_moy_string:-1800}

OUTDIR="${OUTDIR:-$SUBMIT_DIR}"
mkdir -p "$OUTDIR" || exit 1

# 2. OpenMP (sans effet tant que le code n'a pas de region parallele) ;
#    MKL en version sequentielle
export OMP_NUM_THREADS=${BRIDGE_MSUB_NCORE:-1}
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_STACKSIZE=512M
export KMP_BLOCKTIME=0
ulimit -s unlimited

EXE="$SUBMIT_DIR/statistic_arps_full"
if [ ! -x "$EXE" ]; then
    echo "Executable $EXE introuvable : lancer 'make' d'abord." >&2
    exit 1
fi
if [ ! -d "$directory_input" ]; then
    echo "Repertoire de donnees $directory_input introuvable." >&2
    exit 1
fi

echo "Debut : $(date)   donnees : $directory_input   sorties : $OUTDIR"

# 3. Lancement dans OUTDIR (/usr/bin/time -v donne le pic memoire dans le fichier .e)
cd "$OUTDIR" || exit 1
stamp=$(mktemp "$OUTDIR/.debut_calcul.XXXXXX")
if [ -x /usr/bin/time ]; then
    ccc_mprun /usr/bin/time -v "$EXE" < /dev/null
else
    ccc_mprun "$EXE" < /dev/null
fi
status=$?

# Valeurs non definies (NaN, Inf) -> -999. dans les sorties texte de ce calcul
"$SUBMIT_DIR/nan2m999.sh" -newer "$stamp" "$OUTDIR"
rm -f "$stamp"

echo "Fin : $(date)   code de retour : $status"
exit $status
