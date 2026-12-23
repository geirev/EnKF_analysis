# Test/example executable. Sampling and analysis libraries share BUILD.
.DEFAULT_GOAL := all
BUILD ?= ../build
builddir := $(abspath $(BUILD))
BINDIR ?= $(HOME)/bin
SAMPLING_DIR ?= ../../EnKF_sampling
samplinglib := $(abspath $(SAMPLING_DIR))/lib
FC = gfortran
CF90 ?= $(FC)
LD = $(CF90)
CPP = /usr/bin/cpp
DEBUG ?= 0
ifeq ($(DEBUG),1)
  FFLAGS ?= -O0 -g -fdefault-real-8 -fcheck=all -ffpe-trap=invalid,zero,overflow
else
  FFLAGS ?= -O2 -g -fdefault-real-8
endif
LIBS ?= -llapack -lblas -lfftw3

include source.files
include target.mk
# m_ensmean and m_ensvar are already included in libenkfanalysis.a.
SOURCES := $(filter-out m_ensmean.F90 m_ensvar.F90,$(F90SOURCE))
OBJECTS = $(addprefix $(builddir)/,$(SOURCES:.F90=.o))
analysislib = $(builddir)/libenkfanalysis.a
samplingarchive = $(builddir)/libsampling.a
executable = $(builddir)/$(TARGET)

.PHONY: all libs FORCE install clean check new source depend tags
all: install
libs: $(analysislib) $(samplingarchive)

$(builddir):
	mkdir -p "$@"

# Re-enter each library build to notice changed sources. The sampling
# makefile expects BUILD relative to its own directory, and its explicit
# archive target avoids regenerating its committed dependency files.
$(analysislib): FORCE | $(builddir)
	$(MAKE) -C ../lib BUILD="$(builddir)" CF90="$(CF90)" FFLAGS="$(FFLAGS)" DEBUG=$(DEBUG)
$(samplingarchive): FORCE | $(builddir)
	$(MAKE) -C "$(samplinglib)" libsampling.a BUILD="$$(realpath --relative-to="$(samplinglib)" "$(builddir)")" CF90="$(CF90)" FFLAGS="-c $(FFLAGS)"

$(builddir)/%.o: %.F90 MODEL.CPP makefile $(analysislib) $(samplingarchive) | $(builddir)
	cat MODEL.CPP "$<" | $(CPP) -traditional -P $(CPPARCH) $(CPPMODEL) $(CPPFLAGS) > "$(builddir)/$*.f90"
	cd "$(builddir)" && $(CF90) $(FFLAGS) $(F90FLG) -c "$*.f90" -o "$*.o"

# m_analysis.mod is supplied before any test compilation by $(analysislib).
$(builddir)/m_enkf.o: $(addprefix $(builddir)/,m_preexact.o m_wtime.o)
$(builddir)/m_obspert.o: $(builddir)/mod_dimensions.o
$(builddir)/main.o: $(addprefix $(builddir)/,m_dumpensemble.o m_enkf.o m_measurements.o m_obspert.o mod_dimensions.o m_residuals.o m_tecsol.o)

$(executable): $(OBJECTS) $(analysislib) $(samplingarchive)
	$(LD) $(LINKFLAGS) -o "$@" $(OBJECTS) "$(analysislib)" "$(samplingarchive)" $(LIBDIR) $(LIBS)

.PHONY: $(TARGET)
$(TARGET): $(executable)

install: $(executable)
	mkdir -p "$(BINDIR)"
	install -m 755 "$(executable)" "$(BINDIR)/$(TARGET)"

check:
	FC="$(CF90)" bash regression/run.sh

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.f90) $(addprefix $(builddir)/,m_dumpensemble.mod m_enkf.mod m_getd.mod m_measurements.mod m_obspert.mod mod_dimensions.mod m_preexact.mod m_residuals.mod m_tecsol.mod m_wtime.mod) "$(executable)"

new: source depend
source:
	bash ../bin/mksource.sh > source.files
depend:
	../bin/mkdepend_linux.pl | sort -u > depends.file
tags:
	ctags *.F90
