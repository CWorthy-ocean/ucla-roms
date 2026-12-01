# Just type: make
# (In an example directory or work directory)

# This makefile does:
# 1) Makes a sync of the distribution code to a Compile
#    directory here (will create directory if not here yet)
# 2) Copies local files in this directory into that Compile directory
# 3) Compiles code into executable for the example.
# 4) Copies 'roms' from Compile dir into this dir.

# This line de-activates all implicit rules
.SUFFIXES:

.PHONY: all clean depend

all:
	@# Stop on a leftover cppdefs.opt, or a former cpp key in the case's own files
	@$(ROMS_ROOT)/Tools-Roms/convert_cppdefs.py --check-case .
	rsync -a --ignore-missing-args $(ROMS_ROOT)/src/*.F $(ROMS_ROOT)/src/*.F90 $(ROMS_ROOT)/src/*.h Compile
	make show_tag
	@rsync -a $(ROMS_ROOT)/src/Makedefs.inc Compile
	@rsync -a $(ROMS_ROOT)/src/Make.depend Compile
	@rsync -a $(ROMS_ROOT)/src/Makefile Compile
	@rm Compile/*.f	2>/dev/null || :
	@# Files of the cpp-key era that a Compile/ from an older build may still hold
	@cd Compile && rm -f cppdefs.opt retired_cpp_keys.h strings.F90 cpp_keys_mod.F90 \
	  srcscheck.F check_switches1.F check_srcs.F track_advec_switches.h \
	  bec2_driver.F90 bec2_params.F90 bec2_vars.F90 transp_nodes.F 2>/dev/null || :
	cp -p *.h *.F *.F90 Makedefs.inc Compile 2>/dev/null || :
	cd Compile; make depend 2>/dev/null || :
	cd Compile; make -j6; mv roms ..


# note: "2>/dev/null || :" above is needed to suppress error
#       stop if no .h or .F files in current directory.
#       Also, makedepf90 in make depend can throw out strange
#       errors for .h files.

# for adding git hash:
tag := $(shell git rev-parse HEAD)
show_tag:
	@perl -i -pe 's/git_hash=.*/git_hash="$(tag)"/' Compile/add_git_hash_mod.*

compile_clean:
	rm -r Compile/ roms 2>/dev/null || :

work_clean:
	rm -r Compile/ *.F *.h *.in *.sh *.nc roms 2>/dev/null || :

copy_to_Work_dir:
	cp -p *.F *.h *.in *.sh ../../Work 2>/dev/null || :

nhmg:
	@echo "Nothing to do: every ROMS build compiles the NHMG library (in Compile/nhmg) and links it"

tools-roms:
	cd $(ROMS_ROOT)/Tools-Roms/; make ;


# The no-print suppress makes messages of entering/leaving directories
MAKEFLAGS += --no-print-directory

