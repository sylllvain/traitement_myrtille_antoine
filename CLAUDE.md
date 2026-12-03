# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

Statistical post-processing of ARPS-MuSICA LES outputs (forest/clearing case `BRfoc`): `Statistic_ARPS_full_SD.f90` (~13 700 lines, `Program moyenne` followed by all its subroutines in the same file) reads ARPS binary history files plus MuSICA (vegetation/soil) history files and computes turbulence statistics: mean profiles, higher moments, fluxes, quadrant analysis, PBL height, spectra/wavelets, autocorrelations, x-z / x-y cuts, with optional "heterogeny" outputs (fields averaged along y only, at chosen x positions). Outputs are Tecplot (`.plt`, via TecIO API 112) and text (`.dat`). Code comments and messages are in French. Git repository (branch `main`, remote github.com/sylllvain/traitement_myrtille_antoine); user documentation in `README.md` (French).

A close relative of `../traitement_musica_vortex` (same ARPS reader, same build conventions), but **without** the vortex/plume/scale-split modules and without OpenMP.

## Build

Intel oneAPI `ifx` + MKL. Locally: `source /opt/intel/oneapi/setvars.sh` if `ifx` is not on PATH. On Irene-Rome (TGCC): `module load intel mkl` before `make` and before running.

```bash
make              # -O2 -traceback -heap-arrays -mcmodel=medium -shared-intel -qopenmp
make DEBUG=1      # -g -O0 -check all -fpe0 (out-of-bounds / FP errors)
make OMP=0        # no -qopenmp (the code has no OpenMP regions anyway)
make MACHINE=rome # forced; auto-detected at TGCC through $CCCHOME
make FC=ifort     # if ifx is unavailable
make clean        # removes build/; distclean also removes the executable
```

Executable: `statistic_arps_full`. Compile flags are kept identical to `../traitement_musica_vortex`. `-heap-arrays -mcmodel=medium` are required (large 3D/4D arrays).

- Objects and `.mod` go to `build/`. The `module/` directory contains stale `__genmod` files and `.mod` from an old ifort build — not used, do not add it to the include path.
- `lib/` holds the auxiliary sources compiled by the Makefile: `fourier_transform_v2.f90` (module `precision`) → `Wavelet_analysis_function4_sonic_short7.f90` (module `fitting`, `polyfit` calls LAPACK `dgetrf`/`dgetri`, hence sequential MKL: if `MKLROOT` is set — `module load mkl` on Rome, `setvars.sh` locally — explicit link `-L$MKLROOT/lib[/intel64] -lmkl_intel_lp64 -lmkl_sequential -lmkl_core`, which works with any compiler; otherwise `-mkl=sequential` for `FC=ifort` (old ifort on Rome ignores `-qmkl` → undefined `dgetrf_`) or `-qmkl=sequential` for ifx; `make` prints the MKL line used) → `Wavelet_subroutine_v1.f90` (module `precision_wavelet`), plus FFTPACK/wavelet routines (`cfftpack.f`, `rfft*.F`, `mradf*`, `cmf*kf`, ...). Other files in `lib/` (`*_short4..6`, `fourier_transform.f90`, `calcul_wavelet_v4.f90`, `poub.f90`) are older variants, not compiled.
- TecIO: the program uses the **old API** (`TECINI112`, `TECZNE112`, `TECDAT112`...). Interface `lib/tecio.f90` (copied from `../arps_diagpol_fast/traitement/src/`) + `lib/tecio_x86_64.a`. Do not switch to `../test_tecio` (API 142 only: compile errors). The directory is self-contained and can be copied as-is to Rome.
- `include/*.inc` are the ARPS common blocks (`globcst.inc`, `grid.inc`, ...).
- `lib/tecio_m999.f90` (module `tecio_m999`, uses `I_TECIO`) is compiled first; see "Undefined values" below.
- `Makefile_arpsmusica_stat_full` is the original ifort Makefile, kept for reference.

## Run

```bash
./run.sh                                   # local, parameters from stat_arps.nml (data in data/)
tend_dmpin_string=1500 moy_temps_string=2 OUTDIR=$PWD/out ./run.sh   # env overrides
namelist_file=/path/other.nml ./run.sh     # another namelist
ccc_msub run_irene.sh                      # Irene, partition rome (set -A <projet>, adjust -c for memory)
```

**Parameters: namelist `stat_arps.nml`** (read by the internal subroutine `lire_parametres`, after `CONTAINS` at the end of `Program moyenne`). Order: defaults in `lire_parametres` → namelist file `$namelist_file` (default `stat_arps.nml` in the current directory; the run scripts set it to the one next to the script, absolute path) → environment variables if set and non-empty. A missing group keeps its defaults; an unreadable group stops the program. The values used are written to `parametres_utilises.nml` in the output directory (readable back as a namelist). Groups:

- `&fichiers`: `directory_input` (relative path = relative to the namelist's directory; `/` added if missing), `directory_output` (required, same path rule, created with `mkdir -p`; **every** file the program writes goes there, see below), `prefix` (`<prefix>.bingrdbas` grid/base state, `<prefix>.binNNNNNN` ARPS history, `<prefix>.musNNNNNN` MuSICA history, NNNNNN = time in s), `tbgn_dmpin`, `tend_dmpin`, `tintv_dmpin`, `nb_fil` (0 = `(tend−tbgn)/tintv+1`; any other value must equal it, else stop: arrays are allocated with `nb_fil` but `gthinfns` recomputes the count from the times).
- `&moyenne`: `moy_temps` — time averaging of the HETEROGENY outputs (`Champs_y.plt`, `Champs_y_soil.plt`, `Profil_moy_y.plt`): `0` = none (one zone per file), `1` = all files, `2` = periods of `duree_moy` s. Period length = `NINT(duree_moy/tintv_dmpin)` files; an incomplete last period is ignored (warning); stop if no complete period and `heterogeny = 1`. `coupes_xz` and `coupes_xy_*` instants = first file of each period. Periods are listed in `arps.txt`.
- `&site` (`Hcanopee`, `dz` used by the subgrid fluxes, `kcanopee`, `kref`, `n_veg_layer`, `n_species_max`), `&sous_maille` (`dtbig`, `prantl`, `trbisotp`: COMMON variables of `globcst.inc` used by `cftmix`), `&options` (switches `spectre`, `wavelet`, `autocorrel`, `heterogeny`, `animation`, `rotation`, `coupe`, `musica`), `&ondelettes` (`MMM`, `wavname`, `nv`), `&autocorrelation` (`kkcorrel`, `txcorrel`, `centers`, `demi_largeur_zone`, `height_max`), `&heterogeny_par` (`txtraces`). Array lengths (`Nkcorrel`, `Nxcorrel`, `Ncenters`, `Nxtraces`) = number of values given (arrays are pre-filled with a sentinel, max 500 values). Indices `txtraces`, `centers` assume the BRfoc domain.
- Environment overrides: `directory_input`, `directory_output`, `prefix_string`, `tintv_dmpin_string`, `tbgn_dmpin_string`, `tend_dmpin_string`, `nb_fil_string`, `moy_temps_string`, `duree_moy_string`.
- Fixed in the code: `hdmpinopt = 1` (2 would read file names from stdin), `hdmpftrailer = ''`.

Outputs (`arps.txt`, `Profile_time.plt`, `Quadrant_time.plt`, `STAT_BRAY_ARPS_<t>.plt`, `PBL_height.dat`, `coupes_*.plt`, `Champs_y*.plt`, `Profil_moy_y.plt`, `input_musica*.dat`, `parametres_utilises.nml`, ...) are written to `directory_output`, whatever the current directory: module `repertoire_sortie` (`lib/repertoire_sortie.f90`, first in `MOD_SRC`) holds `dir_sortie` (set by `lire_parametres`), `fsortie(nom)` (= `dir_sortie//nom`) and `dsortie()` (directory or `'.'`). Every output `OPEN(...FILE=...)` and every TecIO file name uses `fsortie(...)`, and the TecIO scratch directory argument of `TECINI112` is `dsortie()//NULCHAR`; **any new output file must do the same**. `filename` is `LEN=666` (main program and FOURIERTEC). The run scripts take the output directory from `directory_output` (env), else `OUTDIR`, else parse `directory_output` from the namelist (sed), export it as `directory_output`, `cd` there and run `nan2m999.sh` on it. Scripts redirect stdin from `/dev/null` because some error paths do `READ(*,*)` (and `hdmpinopt=2` would read file names from stdin).

`run_irene.sh`: the code is serial, so cores (`-c`) are requested only for memory (~1.8 GB/core on rome); `/usr/bin/time -v` reports the peak memory in the `.e` file.

## Main program layout

`Program moyenne` is split into numbered sections (banners `!  N. TITLE` / `!  N.M title`, table of contents in the file header): 1 declarations, 2 parameters + averaging periods, 3 grid/allocations/initialisations/opening of output files, 4 loop over files (4.1 ARPS read … 4.13 instantaneous cuts), 5 time averages and final statistics, 6 outputs (FOURIERTEC/SORTIDYNTEC, flux time series, HETEROGENY files, autocorrelations), 7 deallocation, 8 internal subroutines (`lire_parametres`, `verif_nml`, `nb_donnes`, `env_reel`, `env_entier`). The main program has no `IMPLICIT NONE`: declare new variables explicitly. After the file loop, `l` is `nb_fil+1`: any use of `(…,l)` there must be inside its own `DO l` loop.

Cleanup (2026-12-02): removed commented-out code of the main program, variables never referenced (ifx `-warn unused`), and never-called routines (`SPECTRE_2D`, `init0`, `pbldepth`, `pbldepth_moy`, `INTERP`, `PONDER_2D`, `AUTOCORRELATION`); `typ`, `icorrel`, `jcorrel` were set but never used (removed). Outputs were checked byte-identical, except `zsurl` in `Profil_moy_y.plt` (1 ulp: `Hcanopee` is no longer a compile-time constant) and the `ptgrad` column of `Profile_time.plt` (now computed for every file: the gradients after the loop used `l` = `nb_fil+1`, out of bounds; before the period refactor a zero-trip `DO l=1,N30min` left `l` = 1, so only one file was computed).

Section 4.11 (HETEROGENY sums over y, ~50 % of the CPU time before 2026-12-03) is written as loops `k`, `j`, `i` (i innermost, contiguous) accumulating into `*xkl(2:nx-1,k,l)`, with `t_air`, `esat_air`, `rh_air` computed once per point (RH uses `e = qvtot*101325/(qvtot*0.378+0.622)`; until 2026-12-03 the code had `qv + qvbar*0.378`, a parenthesis error fixed then, which changes `RH`, `RH2`, `vpd` in `Champs_y.plt` by < 0.2 %) (the former 3D arrays `t_3dmyr`, `rh_3dmyr` and the per-(i,k) strided `SUM(x(i,2:ny-1,k))` were removed): run time on `data/` went from 16 s to 9 s. Outputs changed only by rounding (~1e-7 relative), except quantities obtained by subtracting nearly equal raw moments, which were then dominated by single-precision cancellation (fixed by the double-precision change below). The full-array zeroings before `dtaread` are needed (`binread` only fills the fields whose flag is set in the file), and `uscalcart`/`vscalcart` hold the unrotated wind.

HETEROGENY in double precision (2026-12-03): the `*xkl` arrays are `REAL(8)` (except `thetaxkl`, `tsoilxkl`, `qsoilxkl`), section 4.11 accumulates in double (`u_8`, `v_8`, `w_8`, `pt_8`, `qv_8`, `pol_8`, `t_air`, `esat_air`, `rh_air`), and `fper`, `rden` are `REAL(8)`, so the period block and the `Flux_time_y` covariances (raw moments minus products of means) no longer lose their digits to single-precision cancellation. Outputs stay single precision: every item of the `Champs_y.plt` and `Profil_moy_y.plt` WRITE statements is wrapped in `REAL(...)` (keep doing so when adding a column, or list-directed output switches to the double format); `fcov` is `REAL`. Check: between `-O2` and `-fp-model precise`, `u3norm` / `ruw` now differ by ~1e-4 of their maximum (instead of 3 and 1.4 in single precision), `u2_nonnorm`, `Tair2`, `RH2` by ~1e-7. Remaining sensitivity of `v`/`v3norm` comes from the single-precision wind rotation upstream, not from HETEROGENY. Known pre-existing bug, not fixed: `SQRT(u2xkl+2/3*tkemoyxkl)` in `Champs_y.plt` uses the integer division `2/3` = 0.

Quadrant analysis (2026-12-03): the 64 arrays `uwI`…`wcIVnbm` are `(nx,nz)` **sums over the files** of the per-file fractions (formerly `(nx,nz,nb_fil)`, of which only the time mean was written). `Quadrant` computes the fractions of the current file in local arrays and adds them to its `suw*` arguments; it also accumulates the per-file ratios IV/II into `uwIVII`, `uwIVIIm`, `uwIVIInb`, `uwIVIInbm` (written in `Quadrant_time.plt`; the wt/wq/wc calls pass the scratch arrays `rpoub1`, `rpoub2`). `SORTIDYNTEC` divides by `nb_fil`. Outputs changed by rounding only (≤ 1e-6 relative).

HETEROGENY time averaging (block `MOYENNES PAR PERIODE`, just before `Champs_y.plt` is written): during the file loop `*xkl(i,k,l)` hold per-file **sums over y** (raw moments); `Flux_time_y.plt` (written before) computes per-file centred covariances from these sums; the block then overwrites index `iper` in place with period means (y and files), centred variances/covariances/3rd moments around the period mean, skewness, `r*` correlations, `zsurl`, mean wind angle, and `*_per(iper)` scales (`ustar`, `wstarm`, ... averaged over the period's files). This replaced the former `tttraces`/`N5min`/`N30min` scheme (2026-12-02), which divided by `N30min = 0` with fewer than 6 files and overwrote `ustar(l)`... in place.

Fixes made after a `-check all` / `-fpe0` debug run on `data/` (2026-12-02): `nstyp = nstyps` after `get_dims_from_data` (COMMON `nstyp` was 0 → out-of-bounds on `stypfrct`); `cftmix` guarded against `prantl = 0` / `dtbig = 0` (COMMON values, now set in the namelist `&sous_maille`: `dtbig = 0.3`, `prantl = 1.`; output `rprntl` does not depend on them); `SQRT(tmp_vent2) - ventmoy` parenthesis in the `*_vent_moytp` covariances (8 places, same fix as in vortex); `Quadrant` fractions set to 0 when `uw_tot = 0` (as in vortex); `z/zi` in `Quadrant_time.plt` uses the time-mean zi (index `l` was `nb_fil+1`); stray trailing comma in the `CALL SORTIDYNTEC`; JtAir/JqAir (not written) computed only if `tend_dmpin > tbgn_dmpin` (division by zero with a single file). The same fixes (where applicable) were applied to `../traitement_musica_vortex`. In debug mode, `lib/` is compiled with `-warn nointerfaces` (`raPsd2d_SD2_uw` passes `intent(in)` arrays to `FourierTransform2D`, which overwrites them — harmless, local copies). NaN in the computations come mostly from the first file (t = 0, no turbulence: normalisations by zero variances/fluxes) and from `wstar = (negative buoyancy flux)**(1/3)`.

**Undefined values are written as `-999.`** (convention of `../traitement_musica_vortex`), but only at output time: computations keep NaN, so anything normalised by an undefined quantity (e.g. `wstar`) stays undefined instead of becoming a wrong finite value (vortex sets `wstar = -999` inside the computation). Binary Tecplot files: every `TECDAT112(III,...)` call goes through `TECDAT_M999` (module `tecio_m999`, `lib/tecio_m999.f90`: copy, NaN/±Inf → -999, then `TECDAT112`; REAL(4) data only). Text files: `nan2m999.sh` replaces the words `NaN`/`Inf`/`Infinity` (± sign) by `-999.` in the `.plt/.dat/.txt` text files written by the run; `run.sh`/`run_irene.sh` call it at the end (`-newer` timestamp file in `OUTDIR`). Running the executable directly skips this step: then run `./nan2m999.sh <files>`.

Debug build without FP traps, to look for out-of-bounds only: `make DEBUG=1 BUILD=build_debug_nofpe EXE=statistic_arps_full_debug_nofpe FFLAGS="-g -O0 -traceback -check all -fpe3 -warn all,nounused -heap-arrays -mcmodel=medium -shared-intel -qopenmp -module build_debug_nofpe -Ibuild_debug_nofpe -Iinclude -I."`

## Verification

No test suite. Verification = rebuild, run `./run.sh` on the sample data in `data/` (`BRfoc`, times 0 to 1500 s every 300 s, ~3.5 GB; `tend_dmpin_string=1500` for all 6 files) into a separate `OUTDIR`, and compare the produced files and console output with a previous run.

## Conventions

ARPS grid: Arakawa C staggering, terrain-following `zp(nx,ny,nz)`, base state (`*bar`) + perturbation (`*prt`); physical interior is typically `2..nx-1`, `2..ny-1`, `2..nz-1`. The source file is UTF-8, free-form Fortran. `Program moyenne` (including its internal subroutines) is indented with spaces only: statements at column 7, +2 per nesting level (`DO`, `IF … THEN`, `WHERE`, `SELECT CASE`/`CASE`), banners and section comments at column 1, continuation lines aligned under their statement (lines continuing a character string are left untouched: their leading blanks are part of the string). The other subroutines keep their original mixed tabs/spaces style; keep edits there minimal.
