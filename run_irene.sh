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
#  Parametres : namelist stat_arps.nml du repertoire de soumission (ou
#  namelist_file=...) ; y mettre directory_input en chemin absolu sur le
#  scratch. Les variables d'environnement directory_input, prefix_string,
#  tintv/tbgn/tend_dmpin_string, nb_fil_string, moy_temps_string et
#  duree_moy_string, si elles sont definies, remplacent la namelist.
#  Les sorties sont ecrites dans directory_output (namelist, de preference en
#  chemin absolu sur le scratch), ou dans directory_output / OUTDIR si l'une de
#  ces variables d'environnement est definie ;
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

# 1. Fichier de parametres (namelist) ; directory_input y est en chemin absolu
#    (donnees sur le scratch Lustre, pas sur le home)
export namelist_file="${namelist_file:-$SUBMIT_DIR/stat_arps.nml}"
case "$namelist_file" in /*) ;; *) namelist_file="$SUBMIT_DIR/$namelist_file" ;; esac
if [ ! -f "$namelist_file" ]; then
    echo "Fichier namelist $namelist_file introuvable." >&2
    exit 1
fi

# Repertoire des sorties : directory_output de la namelist (chemin relatif =
# relatif au repertoire de la namelist), sauf si la variable d'environnement
# directory_output ou OUTDIR est definie (chemin relatif = relatif a SUBMIT_DIR).
# Le programme y ecrit TOUS ses fichiers ; il est lance depuis ce repertoire.
if [ -n "${directory_output:-}" ]; then
    OUTDIR="$directory_output"
elif [ -z "${OUTDIR:-}" ]; then
    OUTDIR=$(sed -n "s/^[[:space:]]*directory_output[[:space:]]*=[[:space:]]*['\"]\([^'\"]*\)['\"].*/\1/Ip" "$namelist_file" | tail -n 1)
    if [ -z "$OUTDIR" ]; then
        echo "directory_output absent de $namelist_file (groupe &fichiers)." >&2
        exit 1
    fi
    case "$OUTDIR" in /*) ;; *) OUTDIR="$(dirname "$namelist_file")/$OUTDIR" ;; esac
fi
case "$OUTDIR" in /*) ;; *) OUTDIR="$SUBMIT_DIR/$OUTDIR" ;; esac
mkdir -p "$OUTDIR" || exit 1
OUTDIR="$(cd "$OUTDIR" && pwd)" || exit 1
export directory_output="$OUTDIR"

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
if [ -n "${directory_input:-}" ] && [ ! -d "$directory_input" ]; then
    echo "Repertoire de donnees $directory_input introuvable." >&2
    exit 1
fi

echo "Debut : $(date)   namelist : $namelist_file   sorties : $OUTDIR"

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
