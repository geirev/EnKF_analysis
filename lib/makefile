# EnKF_analysis static library.
BUILD_KIND := lib
include ../config.mk
include source.files
include target.mk

OBJECTS := $(addprefix $(builddir)/,$(F90SOURCE:.F90=.o))
archive := $(builddir)/$(TARGET)
stamp := $(builddir)/.enkf_analysis.flags

.PHONY: all clean check new source depend tags $(TARGET)
all: options $(archive)
$(TARGET): $(archive)

# Record effective flags so switching DEBUG or compiler triggers recompilation.
# Do not touch the stamp if nothing changed.
$(stamp): FORCE | $(builddir)
	@printf '%s\n' '$(COMPILER)' '$(CF90)' '$(FFLAGS)' '$(DEFINES)' '$(F90FLG)' > "$@.tmp"
	@if ! cmp -s "$@.tmp" "$@"; then mv -f "$@.tmp" "$@"; else rm -f "$@.tmp"; fi

# Compile the original uppercase source directly (no MODEL.CPP/intermediate .f90).
$(builddir)/%.o: %.F90 makefile ../config.mk $(stamp) | $(builddir) options
	cd "$(builddir)" && $(CF90) $(FFLAGS) $(DEFINES) $(F90FLG) -c "$(abspath $<)" -o "$@"

include depends.file

# Recreate archive to avoid retaining removed or renamed members.
$(archive): $(OBJECTS) source.files makefile ../config.mk | options
	rm -f "$@.tmp"
	$(AR) rcs "$@.tmp" $(OBJECTS)
	mv -f "$@.tmp" "$@"

check:
	FC="$(CF90)" FFLAGS="$(CHECK_FFLAGS) $(DEFINES) $(F90FLG)" LIBS="$(CHECK_LIBS)" bash ../test/regression/run.sh

# Remove only files produced by this library (BUILD may be shared).
clean:
	rm -f $(OBJECTS) $(OBJECTS:.o=.f90) $(OBJECTS:.o=.mod) \
	      "$(archive)" "$(stamp)"

# Regenerate files explicitly. new finishes source before re-reading it for depend.
new: source
	$(MAKE) depend
source:
	bash ../bin/mksource.sh > source.files.tmp
	@if ! cmp -s source.files.tmp source.files; then mv -f source.files.tmp source.files; else rm -f source.files.tmp; fi
depend:
	perl ../bin/mkdepend_linux.pl $(F90SOURCE) > depends.file.tmp
	@if ! cmp -s depends.file.tmp depends.file; then mv -f depends.file.tmp depends.file; else rm -f depends.file.tmp; fi
tags:
	ctags *.F90
