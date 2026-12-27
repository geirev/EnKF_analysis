# Test/example executable. Both libraries retain the shared BUILD layout.
BUILD_KIND := test
include ../config.mk
BINDIR ?= $(HOME)/bin
SAMPLING_DIR ?= ../../EnKF_sampling
samplinglib := $(abspath $(SAMPLING_DIR))/lib
LD = $(CF90)
LIBS ?= -llapack -lblas -lfftw3

include source.files
include target.mk
# Use the mean/variance routines supplied by the analysis library.
SOURCES := $(filter-out m_ensmean.F90 m_ensvar.F90,$(F90SOURCE))
OBJECTS := $(addprefix $(builddir)/,$(SOURCES:.F90=.o))
analysislib := $(builddir)/libenkfanalysis.a
samplingarchive := $(builddir)/libsampling.a
executable := $(builddir)/$(TARGET)
stamp := $(builddir)/.enkf_test.flags

.PHONY: all libs install clean check new source depend tags $(TARGET)
all: options install
libs: $(analysislib) $(samplingarchive)
$(TARGET): $(executable)

$(stamp): FORCE | $(builddir)
	@printf '%s\n' '$(COMPILER)' '$(CF90)' '$(FFLAGS)' '$(DEFINES)' '$(F90FLG)' \
	    '$(samplinglib)' '$(LD)' '$(LINKFLAGS)' '$(LIBDIR)' '$(LIBS)' > "$@.tmp"
	@if ! cmp -s "$@.tmp" "$@"; then mv -f "$@.tmp" "$@"; else rm -f "$@.tmp"; fi

# Re-enter each library build to detect changed library sources. Suppress
# the repeated analysis help menu. Pass the updated sampling interface
# (absolute BUILD, FC, COMPILER, PRECISION, flags without -c).
$(analysislib): FORCE | $(builddir) options
	$(MAKE) -C ../lib BUILD="$(builddir)" COMPILER="$(COMPILER)" CF90="$(CF90)" DEBUG=$(DEBUG) \
	    FFLAGS="$(FFLAGS)" CPPFLAGS="$(CPPFLAGS)" CPPARCH="$(CPPARCH)" CPPMODEL="$(CPPMODEL)" F90FLG="$(F90FLG)" SHOW_OPTIONS=0

$(samplingarchive): FORCE $(stamp) | $(builddir) options
	+@if [ -f "$@" ] && [ "$(stamp)" -nt "$@" ]; then \
	    $(MAKE) -C "$(samplinglib)" clean BUILD="$(builddir)" COMPILER="$(COMPILER)" PRECISION=double FC="$(CF90)"; \
	fi
	$(MAKE) -C "$(samplinglib)" BUILD="$(builddir)" COMPILER="$(COMPILER)" PRECISION=double FC="$(CF90)" \
	    FFLAGS="$(FFLAGS) $(F90FLG)" CPPFLAGS="$(DEFINES)"

# Module files from both libraries are available before any test objects.
$(builddir)/%.o: %.F90 makefile ../config.mk $(stamp) $(analysislib) $(samplingarchive) | $(builddir) options
	cd "$(builddir)" && $(CF90) $(FFLAGS) $(DEFINES) $(F90FLG) -c "$(abspath $<)" -o "$@"

include depends.file

$(executable): $(OBJECTS) $(analysislib) $(samplingarchive)
	$(LD) $(LINKFLAGS) -o "$@" $(OBJECTS) "$(analysislib)" "$(samplingarchive)" $(LIBDIR) $(LIBS)

install: $(executable)
	mkdir -p "$(BINDIR)"
	install -m 755 "$(executable)" "$(BINDIR)/$(TARGET)"

check:
	FC="$(CF90)" FFLAGS="$(CHECK_FFLAGS) $(DEFINES) $(F90FLG)" LIBS="$(CHECK_LIBS)" bash regression/run.sh

clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.f90) $(OBJECTS:.o=.mod) \
	      "$(builddir)/m_getd.mod" "$(executable)" "$(stamp)"

new: source
	$(MAKE) depend
source:
	bash ../bin/mksource.sh > source.files.tmp
	@if ! cmp -s source.files.tmp source.files; then mv -f source.files.tmp source.files; else rm -f source.files.tmp; fi
depend:
	perl ../bin/mkdepend_linux.pl $(SOURCES) > depends.file.tmp
	@if ! cmp -s depends.file.tmp depends.file; then mv -f depends.file.tmp depends.file; else rm -f depends.file.tmp; fi
tags:
	ctags *.F90
