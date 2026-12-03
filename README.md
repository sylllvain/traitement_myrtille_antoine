# Traitement statistique des sorties ARPS-MuSICA

Post-traitement des simulations LES **ARPS-MuSICA** (cas forêt/clairière `BRfoc`).
Le programme `Statistic_ARPS_full_SD.f90` lit les fichiers d'histoire ARPS
(dynamique) et MuSICA (végétation, sol) et calcule des statistiques de turbulence :

- profils moyens (moyenne horizontale x-y), variances, moments d'ordre 3 et 4, flux résolus et sous-maille ;
- analyse en quadrants, hauteur de la couche limite, échelles u\*, w\*, θ\*, q\*, c\* ;
- séries temporelles des flux de surface et de canopée ;
- en option : spectres et ondelettes, autocorrélations, champs moyennés en y seulement
  (*HETEROGENY* : profils à x fixés, coupes x-z et x-y), fichiers d'animation.

Les sorties sont au format Tecplot (`.plt`, texte ou binaire via TecIO) et texte (`.dat`, `.txt`).

## Contenu du répertoire

| Fichier / répertoire | Rôle |
|---|---|
| `Statistic_ARPS_full_SD.f90` | programme principal `moyenne` et ses sous-programmes |
| `stat_arps.nml` | **paramètres** du traitement (namelist commentée) |
| `Makefile` | compilation locale et sur Irene-Rome (TGCC) |
| `run.sh` | lancement sous Linux |
| `run_irene.sh` | soumission sur Irene-Rome (`ccc_msub`) |
| `nan2m999.sh` | remplace NaN/Inf par `-999.` dans les sorties texte (appelé par les scripts) |
| `lib/` | sources auxiliaires : FFT (FFTPACK), ondelettes, interface TecIO (`tecio.f90`, `tecio_x86_64.a`), `tecio_m999.f90`, `repertoire_sortie.f90` |
| `include/` | blocs COMMON d'ARPS (`globcst.inc`, `grid.inc`...) |
| `data/` | données d'exemple (non versionnées) |
| `CLAUDE.md` | notes techniques détaillées (conventions, corrections, vérification) |

## Compilation

Compilateur Intel (`ifx` par défaut, ou `ifort`) avec Intel MKL (LAPACK).

En local :

```bash
source /opt/intel/oneapi/setvars.sh   # si ifx n'est pas dans le PATH
make
```

Sur Irene-Rome :

```bash
module load intel mkl
make                 # ou : make FC=ifort
```

Le profil Rome est détecté automatiquement (variable `CCCHOME`). `make` affiche
le compilateur et la ligne MKL utilisés. Autres cibles : `make DEBUG=1`
(`-check all`, `-fpe0`), `make OMP=0`, `make clean`, `make distclean`.
L'exécutable produit est `statistic_arps_full`.

## Paramètres : `stat_arps.nml`

Tous les paramètres se règlent dans la namelist `stat_arps.nml`, sans recompiler.
Chaque paramètre y est décrit. Groupes :

| Groupe | Contenu |
|---|---|
| `&fichiers` | répertoire des données, **répertoire des sorties** (`directory_output`), préfixe (`BRfoc`), temps du premier et du dernier fichier, intervalle, nombre de fichiers |
| `&moyenne` | moyenne temporelle des sorties HETEROGENY : `moy_temps` = 0 (aucune), 1 (tous les fichiers), 2 (périodes de `duree_moy` s) |
| `&site` | hauteur de canopée, pas vertical, niveaux `kcanopee` / `kref`, couches et espèces MuSICA |
| `&sous_maille` | `dtbig`, `prantl`, `trbisotp` (coefficients sous-maille) |
| `&options` | interrupteurs : `spectre`, `wavelet`, `autocorrel`, `heterogeny`, `animation`, `rotation`, `coupe`, `musica` |
| `&ondelettes` | résolution des spectres, type d'ondelette, voix par octave |
| `&autocorrelation` | niveaux de référence, centres et largeur des zones |
| `&heterogeny_par` | positions x (`txtraces`) des profils moyennés en y |

Fichiers d'entrée attendus dans `directory_input` : `<prefix>.bingrdbas` (grille
et état de base), `<prefix>.binNNNNNN` (ARPS) et `<prefix>.musNNNNNN` (MuSICA),
`NNNNNN` étant le temps en secondes. Tous les fichiers produits par le programme
sont écrits dans `directory_output` (obligatoire, créé s'il n'existe pas), quel
que soit le répertoire courant. Pour ces deux répertoires, un chemin relatif est
pris par rapport au répertoire de la namelist.

Certaines **variables d'environnement**, si elles sont définies, remplacent les
valeurs de la namelist : `directory_input`, `directory_output`, `prefix_string`, `tbgn_dmpin_string`,
`tend_dmpin_string`, `tintv_dmpin_string`, `nb_fil_string`, `moy_temps_string`,
`duree_moy_string`. Une autre namelist peut être choisie avec `namelist_file`.

Les valeurs réellement utilisées sont recopiées dans `parametres_utilises.nml`
(dans `directory_output`) ; ce fichier peut être relu comme namelist pour refaire
exactement le même calcul.

## Exécution

En local :

```bash
./run.sh                                                     # paramètres et directory_output de stat_arps.nml
OUTDIR=$PWD/sorties2 ./run.sh                                # sorties dans un autre répertoire
tend_dmpin_string=1500 moy_temps_string=2 OUTDIR=$PWD/sorties2 ./run.sh
namelist_file=$PWD/autre.nml ./run.sh
```

`OUTDIR` (ou la variable `directory_output`) remplace `directory_output` de la
namelist ; un chemin relatif est alors pris par rapport au répertoire du script.

Sur Irene-Rome : dans `stat_arps.nml`, mettre `directory_input` et
`directory_output` en chemins absolus (sur le scratch), renseigner `#MSUB -A <projet>` dans `run_irene.sh`, puis :

```bash
ccc_msub run_irene.sh
```

Le code est séquentiel : les cœurs demandés (`#MSUB -c`) servent uniquement à
obtenir de la mémoire (~1,8 Go par cœur sur rome). Augmenter `-c` si le job est
tué faute de mémoire ; le pic mémoire est indiqué dans le fichier `.e`.
L'essentiel de la mémoire va aux ~65 champs 3D (nx×ny×nz) : environ 1,4 Go pour
la grille d'exemple 171×171×140. Avec HETEROGENY, une cinquantaine de tableaux
(nx×nz) en double précision s'y ajoutent par fichier traité.

## Sorties

Toutes écrites dans `directory_output` (namelist, ou `OUTDIR`) :

| Fichier | Contenu |
|---|---|
| `STAT_BRAY_ARPS_<t>.plt`, `Profile_time.plt` | profils verticaux moyens (x-y), moments, flux, normalisations |
| `Quadrant_time.plt` | analyse en quadrants |
| `PBL_height.dat`, `hauteur.dat` | hauteur de la CLA ; hauteurs des niveaux |
| `Flux_time.plt`, `Profil_correlation.plt` | séries temporelles des flux (MuSICA) ; corrélations flux/variables |
| `input_musica.dat`, `input_musica_sol.dat` | forçages et variables du sol au point de mesure |
| `as_veg.plt` | densité de surface de végétation `as_veg` (coupe x-z moyennée en y) |
| `Flux_time_y.plt`, `Champs_y.plt`, `Champs_y_soil.plt`, `Profil_moy_y.plt` | HETEROGENY : grandeurs moyennées en y (par période de moyenne) |
| `coupes_xz.plt`, `coupes_xy_*.plt` | HETEROGENY : coupes instantanées (premier fichier de chaque période) |
| `cospectra.plt`, `cospectra_wavelet.plt` | spectres et ondelettes (si activés) |
| `Autocorrelation.plt` | autocorrélations (si activées) |
| `animation_*.plt`, `Champs2D_*.plt` | animation (si activée) |
| `arps.txt`, `parametres_utilises.nml` | périodes de moyenne ; paramètres utilisés |

**Valeurs non définies.** Elles sont écrites `-999.` : divisions par une variance
nulle (premier fichier, sans turbulence), `w*` quand le flux de flottabilité est
négatif... Pour les `.plt` binaires, la conversion est faite dans le programme
(`TECDAT_M999`) ; pour les fichiers texte, par `nan2m999.sh` en fin de
`run.sh` / `run_irene.sh`. Si l'exécutable est lancé directement :
`./nan2m999.sh <fichiers>`.

## Modifications affectant les résultats

À garder en tête pour comparer avec des sorties produites par une version
antérieure (détails dans `git log` et `CLAUDE.md`) :

| Commit | Modification | Sorties concernées |
|---|---|---|
| `3d5b07a` | moyennes HETEROGENY par périodes (`moy_temps`, `duree_moy`) au lieu de l'ancien découpage `tttraces` | `Champs_y*.plt`, `Profil_moy_y.plt`, `arps.txt` |
| `363583a` | gradient `ptgrad` calculé pour chaque fichier (indice hors bornes auparavant) | `Profile_time.plt` |
| `dfea7af` | humidité relative : `e = qvtot·101325/(qvtot·0,378 + 0,622)` (parenthèses fausses auparavant, < 0,2 %) | `RH`, `RH2`, `vpd` de `Champs_y.plt` |
| `12a601c` | calculs HETEROGENY en double précision : les moments centrés obtenus par différence de moments bruts étaient dominés par les erreurs d'arrondi | surtout `u3norm`, `ruw`, `zsurl`, `u2_nonnorm`, `Tair2`, `RH2` (`Champs_y.plt`, `Profil_moy_y.plt`) |
| `c42b900` | écarts-types `SQRT(variance + 2/3·TKE sous-maille)` : `2/3` était une division entière (= 0) | `u2 v2 w2`, `u2_nonnorm v2_nonnorm w2_nonnorm` de `Champs_y.plt` |
| `bced216` | conversion en degrés avec π au lieu de 3,14 (0,05 %) | `wind_dir1`, `wind_dir2` de `Profile_time.plt` |

Les autres modifications récentes ne changent les résultats qu'au niveau de
l'arrondi : section 4.11 réécrite (calcul environ 2 fois plus rapide, `59bd35c`),
tableaux des quadrants réduits à des sommes sur les fichiers (mémoire
indépendante du nombre de fichiers, `34dc5c6`), sorties dans `directory_output`
(`58b6bf2`).

## Organisation du programme principal

Le programme principal est découpé en sections numérotées (plan en tête du fichier) :

1. Déclarations
2. Paramètres (namelist, environnement) et périodes de moyenne
3. Grille, allocations, initialisations, ouverture des fichiers
4. Boucle sur les fichiers : lecture ARPS et MuSICA, rotation, flux sous-maille, spectres, statistiques par fichier, sommes en y, coupes
5. Moyennes temporelles et statistiques finales
6. Écriture des sorties
7. Libération de la mémoire
8. Sous-programmes internes (lecture des paramètres)

## Vérification

Il n'y a pas de suite de tests. Après une modification, recompiler, relancer
`run.sh` sur `data/` dans un `OUTDIR` séparé et comparer les fichiers produits
(`cmp`) avec ceux d'un calcul de référence.
