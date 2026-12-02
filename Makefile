#=======================================================================
#
#  Makefile : traitement statistique des sorties LES ARPS-MuSICA
#  Programme : Statistic_ARPS_full_SD.f90
#  Compilateur : Intel ifx (oneAPI) -- memes options que ../traitement_musica_vortex
#
#  Usage :
#    make                  -> build optimise (local ou Rome, detection auto)
#    make MACHINE=rome     -> force le profil Irene-Rome (TGCC)
#    make MACHINE=local    -> force le profil machine locale
#    make DEBUG=1          -> build debug (-g -traceback -check all)
#    make OMP=0            -> desactive OpenMP
#    make FC=ifort         -> autre compilateur Intel (si ifx indisponible)
#    make clean / make distclean
#
#  Local  : source /opt/intel/oneapi/setvars.sh   (si ifx pas dans le PATH)
#  Rome   : module load intel mkl                 (avant make ET avant execution)
#
#=======================================================================

FC      = ifx

# Programme
SRC     = Statistic_ARPS_full_SD.f90
EXE     = statistic_arps_full

# Repertoires
LIBDIR  = lib
INCDIR  = include
BUILD   = build

# Bibliotheque Tecplot (TecIO) : module d'interface + bibliotheque statique.
# Le programme utilise l'ancienne API (TECINI112, TECZNE112...) : on garde
# l'interface et la bibliotheque fournies dans lib/ (repertoire autonome,
# copiable tel quel sur Rome). ../test_tecio ne fournit que l'API 142.
TECIO_SRC ?= $(LIBDIR)/tecio.f90
LIBTECIO  ?= $(LIBDIR)/tecio_x86_64.a

#-----------------------------------------------------------------------
# Machine : 'rome' detecte automatiquement au TGCC (variable CCCHOME)
#-----------------------------------------------------------------------

ifdef CCCHOME
  MACHINE ?= rome
else
  MACHINE ?= local
endif

#-----------------------------------------------------------------------
# Options de compilation
#-----------------------------------------------------------------------

DEBUG ?= 0
OMP   ?= 1

ifeq ($(DEBUG),1)
  FFLAGS = -g -O0 -traceback -check all -fpe0 -warn all,nounused
else
  FFLAGS = -O2 -traceback
endif

# Les tableaux 3D/4D sont gros : pas de temporaires sur la pile
FFLAGS += -heap-arrays -mcmodel=medium -shared-intel

ifeq ($(MACHINE),local)
  # rpath vers les bibliotheques runtime Intel (pas besoin de setvars.sh a l'execution)
  ONEAPI   ?= /opt/intel/oneapi
  LDFLAGS  += -Wl,-rpath,$(ONEAPI)/compiler/latest/lib
endif
# Sur Rome, les bibliotheques runtime sont fournies par 'module load intel mkl'

ifeq ($(OMP),1)
  FFLAGS  += -qopenmp
  LDFLAGS += -qopenmp
endif

# .mod dans build/ (evite les .mod perimes de module/ et un i_tecio.mod d'ailleurs)
FFLAGS += -module $(BUILD) -I$(BUILD) -I$(INCDIR) -I.

# LAPACK (dgetrf/dgetri dans fitting::polyfit) via Intel MKL sequentielle.
# Si MKLROOT est defini (module load mkl, setvars.sh) : edition de liens
# explicite, valable pour tout compilateur (les anciens ifort ignorent
# -qmkl). Sinon : option du compilateur (-mkl pour ifort, -qmkl pour ifx).
ifneq ($(strip $(MKLROOT)),)
  MKLLIBDIR := $(firstword $(wildcard $(MKLROOT)/lib/intel64) $(MKLROOT)/lib)
  LIBLAPACK  = -L$(MKLLIBDIR) -Wl,--start-group -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -Wl,--end-group -lm -ldl
  ifeq ($(MACHINE),local)
    LDFLAGS += -Wl,-rpath,$(MKLLIBDIR)
  endif
else ifeq ($(notdir $(FC)),ifort)
  LIBLAPACK = -mkl=sequential
else
  LIBLAPACK = -qmkl=sequential
endif
ifeq ($(MACHINE),local)
  LDFLAGS += -Wl,-rpath,$(ONEAPI)/mkl/latest/lib
endif

# Sources de lib/ : en debug, pas de controle d'interface (-warn interfaces).
# raPsd2d_SD2_uw (fourier_transform_v2.f90) passe w, t intent(in) a
# FourierTransform2D qui les ecrase : sans consequence (copies locales de
# cospectrum), mais refuse par ifx avec -warn all.
LIB_FFLAGS = $(FFLAGS)
ifeq ($(DEBUG),1)
  LIB_FFLAGS += -warn nointerfaces
endif

LIBS = $(LIBTECIO) $(LIBLAPACK) -lpthread -lstdc++

#-----------------------------------------------------------------------
# Objets
#-----------------------------------------------------------------------

# Ordre impose par les modules :
#   repertoire_sortie (fsortie : chemin des sorties) ; tecio_m999 (TECDAT_M999, NaN -> -999) ; fourier_transform_v2 (precision) -> Wavelet_analysis (fitting)
#   -> Wavelet_subroutine (precision_wavelet) -> programme principal
MOD_SRC = repertoire_sortie.f90 \
          tecio_m999.f90 \
          fourier_transform_v2.f90 \
          Wavelet_analysis_function4_sonic_short7.f90 \
          Wavelet_subroutine_v1.f90

# Routines sans module (FFTPACK, ondelettes)
F77_SRC = cfftpack.f chisqr.f wavelet.f
CPP_SRC = rfftb.F rfftf.F rffti.F
F90_SRC = rfft2f.f90 mradf2.f90 mradf3.f90 mradf4.f90 mradf5.f90 mradfg.f90 \
          cmf2kf.f90 cmf3kf.f90 cmf4kf.f90 cmf5kf.f90 cmfgkf.f90 r4_factor.f90

MOD_OBJ = $(patsubst %.f90,$(BUILD)/%.o,$(MOD_SRC))
LIB_OBJ = $(patsubst %.f,$(BUILD)/%.o,$(F77_SRC)) \
          $(patsubst %.F,$(BUILD)/%.o,$(CPP_SRC)) \
          $(patsubst %.f90,$(BUILD)/%.o,$(F90_SRC))

OBJS = $(BUILD)/tecio.o $(MOD_OBJ) $(LIB_OBJ) $(BUILD)/main.o

INCS = $(wildcard $(INCDIR)/*.inc)

#-----------------------------------------------------------------------
# Regles
#-----------------------------------------------------------------------

.PHONY: all clean distclean info

all: info $(EXE)

info:
	@echo "=== MACHINE=$(MACHINE)  FC=$(FC)  DEBUG=$(DEBUG)  OMP=$(OMP)"
	@echo "=== MKL : $(LIBLAPACK)"

$(EXE): $(OBJS) $(LIBTECIO)
	$(FC) $(FFLAGS) $(LDFLAGS) -o $@ $(OBJS) $(LIBS)

$(BUILD):
	mkdir -p $(BUILD)

# Module d'interface I_TECIO -> build/i_tecio.mod
$(BUILD)/tecio.o: $(TECIO_SRC) | $(BUILD)
	$(FC) $(FFLAGS) -c $< -o $@

# Sources de lib/
$(BUILD)/%.o: $(LIBDIR)/%.f90 | $(BUILD)
	$(FC) $(LIB_FFLAGS) -c $< -o $@
$(BUILD)/%.o: $(LIBDIR)/%.f | $(BUILD)
	$(FC) $(LIB_FFLAGS) -c $< -o $@
$(BUILD)/%.o: $(LIBDIR)/%.F | $(BUILD)
	$(FC) $(LIB_FFLAGS) -c $< -o $@

# Dependances entre modules
$(BUILD)/tecio_m999.o: $(BUILD)/tecio.o
$(BUILD)/Wavelet_analysis_function4_sonic_short7.o: $(BUILD)/fourier_transform_v2.o
$(BUILD)/Wavelet_subroutine_v1.o: $(BUILD)/Wavelet_analysis_function4_sonic_short7.o

$(BUILD)/main.o: $(SRC) $(BUILD)/tecio.o $(MOD_OBJ) $(INCS) | $(BUILD)
	$(FC) $(FFLAGS) -c $(SRC) -o $@

clean:
	rm -rf $(BUILD)

distclean: clean
	rm -f $(EXE)
