#!/usr/bin/env bash
#=======================================================================
#  Lancement du traitement statistique ARPS-MuSICA sous Linux
#  Programme : Statistic_ARPS_full_SD.f90  ->  ./statistic_arps_full
#
#  Variables lues dans l'environnement par le programme :
#    directory_input    : repertoire des fichiers ARPS/MuSICA, termine par '/'
#    prefix_string      : prefixe des fichiers (<prefix>.bingrdbas, <prefix>.bin<temps>)
#    tintv_dmpin_string : intervalle entre fichiers (s)
#    tbgn_dmpin_string  : temps du premier fichier (s)
#    tend_dmpin_string  : temps du dernier fichier (s)
#    nb_fil_string      : nombre de fichiers ; vide = calcule par le programme,
#                         sinon doit valoir (tend-tbgn)/tintv+1 (arret sinon)
#    moy_temps_string   : moyenne temporelle des sorties HETEROGENY (0 aucune,
#                         1 tous les fichiers [defaut], 2 par periodes de duree_moy)
#    duree_moy_string   : duree des periodes pour moy_temps_string=2 (s, 1800)
#  Les autres options (spectre/wavelet/...) restent codees en dur dans le
#  programme principal : les modifier impose de recompiler.
#
#  Les fichiers de sortie (.plt, .dat, arps.txt...) sont ecrits dans le
#  repertoire courant du programme, ici OUTDIR (par defaut : celui du script).
#  Les valeurs non definies (NaN, Inf) y sont ecrites -999. (nan2m999.sh pour
#  les fichiers texte, TECDAT_M999 dans le programme pour les .plt binaires).
#
#  Exemple :
#    directory_input=$PWD/data/BRfoc/ tbgn_dmpin_string=3600 tend_dmpin_string=5400 \
#      OUTDIR=$PWD/sorties ./run.sh
#=======================================================================

# Repertoire du script (les chemins relatifs fonctionnent d'ou qu'on le lance)
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)" || exit 1
cd "$SCRIPT_DIR" || exit 1

# 1. Parametres du programme (directory_input doit se terminer par '/')
export directory_input="${directory_input:-$SCRIPT_DIR/data/}"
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

OUTDIR="${OUTDIR:-$SCRIPT_DIR}"
mkdir -p "$OUTDIR" || exit 1

# OpenMP : nombre de threads (par defaut tous les coeurs) et pile par thread
# (le programme n'a pas encore de region parallele : sans effet pour l'instant)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-$(nproc)}
export OMP_STACKSIZE=${OMP_STACKSIZE:-512M}
# Threads en sommeil entre deux regions paralleles (evite l'attente active)
export KMP_BLOCKTIME=${KMP_BLOCKTIME:-0}
ulimit -s unlimited 2>/dev/null

EXE="$SCRIPT_DIR/statistic_arps_full"

if [ ! -x "$EXE" ]; then
    echo "Executable $EXE introuvable : lancer 'make' d'abord." >&2
    exit 1
fi
if [ ! -d "$directory_input" ]; then
    echo "Repertoire de donnees $directory_input introuvable." >&2
    exit 1
fi

# 2. Lancement du programme executable (dans OUTDIR)
echo "Lancement du programme Fortran..."
echo "  donnees : $directory_input"
echo "  sorties : $OUTDIR"
echo "  prefixe : $prefix_string   temps : $tbgn_dmpin_string -> $tend_dmpin_string s, pas $tintv_dmpin_string s"
cd "$OUTDIR" || exit 1
stamp=$(mktemp "$OUTDIR/.debut_calcul.XXXXXX")
"$EXE" < /dev/null
status=$?

# Valeurs non definies (NaN, Inf) -> -999. dans les sorties texte de ce calcul
"$SCRIPT_DIR/nan2m999.sh" -newer "$stamp" "$OUTDIR"
rm -f "$stamp"

# 3. Code de retour
if [ $status -ne 0 ]; then
    echo "Le programme s'est arrete avec le code $status" >&2
fi
exit $status
