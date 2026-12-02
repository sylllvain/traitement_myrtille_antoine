#!/usr/bin/env bash
#=======================================================================
#  Lancement du traitement statistique ARPS-MuSICA sous Linux
#  Programme : Statistic_ARPS_full_SD.f90  ->  ./statistic_arps_full
#
#  Parametres : fichier namelist stat_arps.nml (a cote de ce script ; un
#  autre fichier : namelist_file=/chemin/fichier.nml ./run.sh). Les variables
#  d'environnement suivantes, si elles sont definies, remplacent les valeurs
#  de la namelist :
#    directory_input    : repertoire des fichiers ARPS/MuSICA
#    prefix_string      : prefixe des fichiers (<prefix>.bingrdbas, <prefix>.bin<temps>)
#    tintv_dmpin_string : intervalle entre fichiers (s)
#    tbgn_dmpin_string  : temps du premier fichier (s)
#    tend_dmpin_string  : temps du dernier fichier (s)
#    nb_fil_string      : nombre de fichiers (doit valoir (tend-tbgn)/tintv+1)
#    moy_temps_string   : moyenne temporelle des sorties HETEROGENY (0, 1, 2)
#    duree_moy_string   : duree des periodes pour moy_temps_string=2 (s)
#    directory_output   : repertoire des sorties (ou OUTDIR)
#  Les valeurs utilisees sont ecrites dans <sorties>/parametres_utilises.nml.
#
#  Tous les fichiers produits (.plt, .dat, arps.txt...) sont ecrits dans le
#  repertoire des sorties : directory_output de la namelist, ou la variable
#  d'environnement directory_output ou OUTDIR si elle est definie.
#  Les valeurs non definies (NaN, Inf) y sont ecrites -999. (nan2m999.sh pour
#  les fichiers texte, TECDAT_M999 dans le programme pour les .plt binaires).
#
#  Exemple :
#    tbgn_dmpin_string=3600 tend_dmpin_string=5400 OUTDIR=$PWD/sorties ./run.sh
#=======================================================================

# Repertoire du script (les chemins relatifs fonctionnent d'ou qu'on le lance)
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)" || exit 1
cd "$SCRIPT_DIR" || exit 1

# 1. Fichier de parametres (namelist)
export namelist_file="${namelist_file:-$SCRIPT_DIR/stat_arps.nml}"
case "$namelist_file" in /*) ;; *) namelist_file="$PWD/$namelist_file" ;; esac
if [ ! -f "$namelist_file" ]; then
    echo "Fichier namelist $namelist_file introuvable." >&2
    exit 1
fi

# Repertoire des sorties : directory_output de la namelist (chemin relatif =
# relatif au repertoire de la namelist), sauf si la variable d'environnement
# directory_output ou OUTDIR est definie (chemin relatif = relatif a SCRIPT_DIR).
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
case "$OUTDIR" in /*) ;; *) OUTDIR="$SCRIPT_DIR/$OUTDIR" ;; esac
mkdir -p "$OUTDIR" || exit 1
OUTDIR="$(cd "$OUTDIR" && pwd)" || exit 1
export directory_output="$OUTDIR"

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
if [ -n "${directory_input:-}" ] && [ ! -d "$directory_input" ]; then
    echo "Repertoire de donnees $directory_input introuvable." >&2
    exit 1
fi

# 2. Lancement du programme executable (dans OUTDIR)
echo "Lancement du programme Fortran..."
echo "  namelist : $namelist_file"
echo "  sorties  : $OUTDIR"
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
