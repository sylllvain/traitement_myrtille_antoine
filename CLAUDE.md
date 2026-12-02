# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

Statistical post-processing of ARPS-MuSICA LES outputs (forest/clearing case `BRfoc`): `Statistic_ARPS_full_SD.f90` (~15 000 lines, `Program moyenne` followed by all its subroutines in the same file) reads ARPS binary history files plus MuSICA (vegetation/soil) history files and computes turbulence statistics: mean profiles, higher moments, fluxes, quadrant analysis, PBL height, spectra/wavelets, autocorrelations, x-z / x-y cuts, with optional "heterogeny" outputs (fields averaged along y only, at chosen x positions). Outputs are Tecplot (`.plt`, via TecIO API 112) and text (`.dat`). Code comments and messages are in French. Not a git repository.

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
- `lib/` holds the auxiliary sources compiled by the Makefile: `fourier_transform_v2.f90` (module `precision`) → `Wavelet_analysis_function4_sonic_short7.f90` (module `fitting`, `polyfit` calls LAPACK `dgetrf`/`dgetri`, hence MKL `-qmkl=sequential`) → `Wavelet_subroutine_v1.f90` (module `precision_wavelet`), plus FFTPACK/wavelet routines (`cfftpack.f`, `rfft*.F`, `mradf*`, `cmf*kf`, ...). Other files in `lib/` (`*_short4..6`, `fourier_transform.f90`, `calcul_wavelet_v4.f90`, `poub.f90`) are older variants, not compiled.
- TecIO: the program uses the **old API** (`TECINI112`, `TECZNE112`, `TECDAT112`...). Interface `lib/tecio.f90` (copied from `../arps_diagpol_fast/traitement/src/`) + `lib/tecio_x86_64.a`. Do not switch to `../test_tecio` (API 142 only: compile errors). The directory is self-contained and can be copied as-is to Rome.
- `include/*.inc` are the ARPS common blocks (`globcst.inc`, `grid.inc`, ...).
- `lib/tecio_m999.f90` (module `tecio_m999`, uses `I_TECIO`) is compiled first; see "Undefined values" below.
- `Makefile_arpsmusica_stat_full` is the original ifort Makefile, kept for reference.

## Run

```bash
./run.sh                                   # local, sample data in data/
directory_input=$PWD/data/ tbgn_dmpin_string=0 tend_dmpin_string=300 OUTDIR=$PWD/out ./run.sh
ccc_msub run_irene.sh                      # Irene, partition rome (set -A <projet>, adjust -c for memory)
```

Environment variables read by the program (block starting at `Statistic_ARPS_full_SD.f90:590`, defaults = former hard-coded values):

- `directory_input` — must end with `/` (the scripts add it). Inputs: `<prefix>.bingrdbas` (grid/base state), `<prefix>.binNNNNNN` (ARPS history), `<prefix>.musNNNNNN` (MuSICA history), NNNNNN = time in s.
- `prefix_string` (`BRfoc`), `tintv_dmpin_string` (300), `tbgn_dmpin_string` (0), `tend_dmpin_string` (300).
- `nb_fil_string` — empty = computed as `(tend−tbgn)/tintv+1`; if given and different, the program stops. Reason: arrays are allocated with `nb_fil`, but `gthinfns` later recomputes the file count from the times.
- `moy_temps_string` — time averaging of the HETEROGENY outputs (`Champs_y.plt`, `Champs_y_soil.plt`, `Profil_moy_y.plt`): `0` = none (one zone per file), `1` = all files (default), `2` = periods of `duree_moy_string` s (default 1800). Period length = `NINT(duree_moy/tintv_dmpin)` files; an incomplete last period is ignored (warning); stop if no complete period and `heterogeny = 1`. `coupes_xz` and `coupes_xy_*` instants = first file of each period. Periods are listed in `arps.txt`.

Outputs (`arps.txt`, `Profile_time.plt`, `Quadrant_time.plt`, `STAT_BRAY_ARPS_<t>.plt`, `PBL_height.dat`, `coupes_*.plt`, `Champs_y*.plt`, `Profil_moy_y.plt`, `input_musica*.dat`, ...) are written to the **current directory**; the run scripts `cd` to `OUTDIR` (default: script / submission directory). Scripts redirect stdin from `/dev/null` because some error paths do `READ(*,*)` (and `hdmpinopt=2` would read file names from stdin).

`run_irene.sh`: the code is serial, so cores (`-c`) are requested only for memory (~1.8 GB/core on rome); `/usr/bin/time -v` reports the peak memory in the `.e` file.

## Hard-coded options

Right after the env block (~lines 585–760), changing them requires recompiling: `Hcanopee`, `dtbig`, `prantl` (used by `cftmix`), `typ` (flat/topo), `dz`, `kcanopee`, `kref`, `n_veg_layer`, `n_species_max`, switches `spectre`, `wavelet`, `autocorrel`, `heterogeny`, `animation`, `rotation`, `coupe`, `musica`, `trbisotp`, wavelet parameters (`MMM`, `wavname`, `nv`), autocorrelation point (`icorrel/jcorrel/kcorrel`, `kkcorrel`), heterogeny positions (`txcorrel`, `centers`, `txtraces` — x indices that assume the BRfoc domain).

HETEROGENY time averaging (block `MOYENNES PAR PERIODE`, just before `Champs_y.plt` is written): during the file loop `*xkl(i,k,l)` hold per-file **sums over y** (raw moments); `Flux_time_y.plt` (written before) computes per-file centred covariances from these sums; the block then overwrites index `iper` in place with period means (y and files), centred variances/covariances/3rd moments around the period mean, skewness, `r*` correlations, `zsurl`, mean wind angle, and `*_per(iper)` scales (`ustar`, `wstarm`, ... averaged over the period's files). This replaced the former `tttraces`/`N5min`/`N30min` scheme (2026-12-02), which divided by `N30min = 0` with fewer than 6 files and overwrote `ustar(l)`... in place.

Fixes made after a `-check all` / `-fpe0` debug run on `data/` (2026-12-02): `nstyp = nstyps` after `get_dims_from_data` (COMMON `nstyp` was 0 → out-of-bounds on `stypfrct`); `cftmix` guarded against `prantl = 0` / `dtbig = 0` (COMMON values, now set in the main program: `dtbig = 0.3`, `prantl = 1.`, ~line 698; output `rprntl` does not depend on them); `SQRT(tmp_vent2) - ventmoy` parenthesis in the `*_vent_moytp` covariances (8 places, same fix as in vortex); `Quadrant` fractions set to 0 when `uw_tot = 0` (as in vortex); `z/zi` in `Quadrant_time.plt` uses the time-mean zi (index `l` was `nb_fil+1`); stray trailing comma in the `CALL SORTIDYNTEC`; JtAir/JqAir (not written) computed only if `tend_dmpin > tbgn_dmpin` (division by zero with a single file). The same fixes (where applicable) were applied to `../traitement_musica_vortex`. In debug mode, `lib/` is compiled with `-warn nointerfaces` (`raPsd2d_SD2_uw` passes `intent(in)` arrays to `FourierTransform2D`, which overwrites them — harmless, local copies). NaN in the computations come mostly from the first file (t = 0, no turbulence: normalisations by zero variances/fluxes) and from `wstar = (negative buoyancy flux)**(1/3)`.

**Undefined values are written as `-999.`** (convention of `../traitement_musica_vortex`), but only at output time: computations keep NaN, so anything normalised by an undefined quantity (e.g. `wstar`) stays undefined instead of becoming a wrong finite value (vortex sets `wstar = -999` inside the computation). Binary Tecplot files: every `TECDAT112(III,...)` call goes through `TECDAT_M999` (module `tecio_m999`, `lib/tecio_m999.f90`: copy, NaN/±Inf → -999, then `TECDAT112`; REAL(4) data only). Text files: `nan2m999.sh` replaces the words `NaN`/`Inf`/`Infinity` (± sign) by `-999.` in the `.plt/.dat/.txt` text files written by the run; `run.sh`/`run_irene.sh` call it at the end (`-newer` timestamp file in `OUTDIR`). Running the executable directly skips this step: then run `./nan2m999.sh <files>`.

Debug build without FP traps, to look for out-of-bounds only: `make DEBUG=1 BUILD=build_debug_nofpe EXE=statistic_arps_full_debug_nofpe FFLAGS="-g -O0 -traceback -check all -fpe3 -warn all,nounused -heap-arrays -mcmodel=medium -shared-intel -qopenmp -module build_debug_nofpe -Ibuild_debug_nofpe -Iinclude -I."`

## Verification

No test suite. Verification = rebuild, run `./run.sh` on the sample data in `data/` (`BRfoc`, times 0 and 300 s, ~1.2 GB) into a separate `OUTDIR`, and compare the produced files and console output with a previous run.

## Conventions

ARPS grid: Arakawa C staggering, terrain-following `zp(nx,ny,nz)`, base state (`*bar`) + perturbation (`*prt`); physical interior is typically `2..nx-1`, `2..ny-1`, `2..nz-1`. The source file is UTF-8 with mixed tabs/spaces and free-form Fortran; keep edits minimal and in the surrounding style.
