#!/usr/bin/env bash
#=======================================================================
#  nan2m999.sh : remplace les valeurs non definies (NaN, +/-Infinity)
#  par -999. dans les fichiers de sortie TEXTE (.plt, .dat, .txt).
#  Convention des sorties de ../traitement_musica_vortex.
#
#  Usage :
#    ./nan2m999.sh fichier...                 (fichiers donnes)
#    ./nan2m999.sh -newer repere repertoire   (fichiers du repertoire plus
#                                              recents que 'repere')
#
#  Les fichiers binaires (Tecplot ecrits par TecIO) sont ignores : ils
#  sont deja traites dans le programme (TECDAT_M999).
#  Seuls les mots entiers sont remplaces : NaN, -NaN, Infinity, -Infinity,
#  Inf, -Inf (separes par des blancs).
#=======================================================================

set -u

files=()
if [ "${1:-}" = "-newer" ]; then
    stamp=$2; dir=$3
    while IFS= read -r -d '' f; do files+=("$f"); done < <(
        find "$dir" -maxdepth 1 -type f \( -name '*.plt' -o -name '*.dat' -o -name '*.txt' \) \
             -newer "$stamp" -print0)
else
    files=("$@")
fi

n=0
for f in "${files[@]}"; do
    [ -f "$f" ] || continue
    grep -Iq . "$f" || continue                       # binaire : ignore
    grep -Eqi '(^|[[:space:]])[-+]?(nan|inf|infinity)([[:space:]]|$)' "$f" || continue
    sed -E -i ':a; s/(^|[[:space:]])[-+]?([Nn][Aa][Nn]|[Ii]nf|[Ii]nfinity)([[:space:]]|$)/\1-999.\3/; ta' "$f"
    n=$((n+1))
done
echo "nan2m999 : NaN/Inf remplaces par -999. dans $n fichier(s) texte"
