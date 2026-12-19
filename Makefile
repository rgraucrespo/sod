## This makefile must be executed with gmake (gnu make).

f90comp = gfortran
PREFIX   = /usr/local
# The interpreter the bin/sod_*.sh wrappers use, and the only one
# install-python may touch. Never a bare `pip`: installing into a different
# interpreter from the wrappers' is the likeliest way to get this wrong.
SOD_PYTHON ?= python3
UNAME := $(shell uname)
ifeq ($(UNAME), Darwin)
  LDFLAGS = -isysroot $(shell xcrun --show-sdk-path)
else
  LDFLAGS =
endif
ifeq ($(DEBUG),1)
  OPTFLAGS = -O0 -g -fcheck=all
else
  OPTFLAGS = -O2
endif
FFLAGS = $(OPTFLAGS) -Jbin -ffree-line-length-none

.PHONY: all clean test testbin install install-python docs

all:
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/cefeatures src/insod_reader.f90 src/config_sampling.f90 src/cell.f90 src/spin_observables.f90 src/cemod.f90 src/ce_orbits.f90 src/ce_correlations.f90 src/model_identity.f90 src/ce_model_io.f90 src/cefeatures.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/symsod src/insod_reader.f90 src/ccf.f90 src/burnside.f90 src/symsod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/combsod src/insod_reader.f90 src/ensemble_io.f90 src/factorials.f90 src/bubble.f90  src/ksubset.f90  src/member.f90  src/cell.f90 src/ccf.f90 src/combsod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/genersod src/insod_reader.f90 src/ensemble_io.f90 src/member.f90 src/cell.f90 src/genersod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/randomsod src/insod_reader.f90 src/config_sampling.f90 src/ensemble_io.f90 src/randomsod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/cpmesod src/insod_reader.f90 src/config_sampling.f90 src/ensemble_io.f90 src/structwriters.f90 src/cpmemod.f90 src/cpmesod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/mcsod src/insod_reader.f90 src/config_sampling.f90 src/ensemble_io.f90 src/structwriters.f90 src/cpmemod.f90 src/cell.f90 src/spin_observables.f90 src/cemod.f90 src/ce_orbits.f90 src/ce_correlations.f90 src/model_identity.f90 src/ce_model_io.f90 src/mc_engine.f90 src/mc_environments.f90 src/ce_snapshots.f90 src/mc_temperatures.f90 src/ce_coupling_io.f90 src/ce_critical.f90 src/ce_mc.f90 src/periodic_geometry.f90 src/clusters.f90 src/cpme_observables.f90 src/mcsod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/mcobssod src/insod_reader.f90 src/config_sampling.f90 src/ensemble_io.f90 src/cell.f90 src/periodic_geometry.f90 src/clusters.f90 src/spin_observables.f90 src/cpme_observables.f90 src/mcobssod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/mcstatsod src/insod_reader.f90 src/config_sampling.f90 src/ensemble_io.f90 src/structwriters.f90 src/cpmemod.f90 src/mc_integration.f90 src/mc_temperatures.f90 src/ce_coupling_io.f90 src/ce_critical.f90 src/ce_mcstat.f90 src/model_identity.f90 src/mcstatsod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/invertENSEMBLE src/invertENSEMBLE.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/statsod  src/ensemble_io.f90 src/statsod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/gcstatsod  src/ensemble_io.f90 src/factorials.f90 src/gcstatsod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/peaks2spec  src/peaks2spec.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/sqssod  src/insod_reader.f90 src/config_sampling.f90 src/ensemble_io.f90 src/cell.f90 src/periodic_geometry.f90 src/clusters.f90 src/sqssod.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/gqssod src/insod_reader.f90 src/config_sampling.f90 src/ensemble_io.f90 src/ksubset.f90 src/cell.f90 src/periodic_geometry.f90 src/clusters.f90 src/spin_observables.f90 src/gqssod.f90
	rm -f *.o

clean:
	rm -f bin/mcobssod bin/cefeatures bin/test_ce_orbits bin/symsod bin/combsod bin/invertENSEMBLE bin/statsod bin/gcstatsod bin/genersod bin/randomsod bin/cpmesod bin/mcsod bin/mcstatsod bin/peaks2spec bin/sqssod bin/gqssod bin/test_cpme_delta bin/test_ce_delta bin/test_periodic_geometry
	rm -f *.o bin/*.mod

# Test drivers and production programs write shared module files in bin/.
testbin: all
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/test_ce_orbits src/insod_reader.f90 src/config_sampling.f90 src/cell.f90 src/spin_observables.f90 src/cemod.f90 src/ce_orbits.f90 src/ce_correlations.f90 tests/test_ce_orbits.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/test_ce_delta src/spin_observables.f90 src/cemod.f90 src/insod_reader.f90 src/config_sampling.f90 src/cell.f90 src/ce_orbits.f90 src/ce_correlations.f90 src/mc_engine.f90 src/mc_integration.f90 tests/test_ce_delta.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/test_cpme_delta src/insod_reader.f90 src/config_sampling.f90 src/ensemble_io.f90 src/structwriters.f90 src/cpmemod.f90 tests/test_cpme_delta.f90
	$(f90comp) $(FFLAGS) $(LDFLAGS) -o bin/test_periodic_geometry src/cell.f90 src/periodic_geometry.f90 tests/test_periodic_geometry.f90
	rm -f *.o

test: testbin
	bin/sod_run_tests.sh

install:
	install -d $(PREFIX)/bin
	install -m 755 bin/mcobssod bin/cefeatures bin/symsod bin/combsod bin/genersod bin/randomsod bin/statsod bin/gcstatsod \
	    bin/invertENSEMBLE bin/cpmesod bin/mcsod bin/mcstatsod bin/sqssod bin/gqssod \
	    bin/peaks2spec $(PREFIX)/bin
	install -m 755 bin/*.sh $(PREFIX)/bin
	# pysod is deliberately NOT copied here. It is pip-installable (pyproject.toml),
	# and a tree that both copies it and pip-installs it ends up with two copies:
	# the wrappers using one and a notebook importing the other, drifting apart
	# silently. One source of truth. `make install-python` is the optional second
	# step, and the wrappers still find a source tree beside themselves, so
	# `git clone && make && bin/sod_mace_run.sh` needs no pip at all.
	# The space-group operator library. Users copy from it by hand (README.md,
	# "The SGO file"), and sod_cif2sod.sh falls back to it for a CIF that gives a
	# space group number but no operator list. It lands beside the binaries
	# rather than inside the package, which is why pysod.symmetry.library_dir
	# asks pysod.run where the binaries are when it cannot find sgo/ next to
	# itself -- the pip-installed case, where it never will.
	install -d $(PREFIX)/lib/sod/sgo
	install -m 644 sgo/*.sgo $(PREFIX)/lib/sod/sgo

# Optional, and never part of `make install`: the Python layer is optional, and
# a plain install must not reach into somebody's interpreter uninvited.
install-python:
	$(SOD_PYTHON) -m pip install ".[mace]"

docs:
	$(MAKE) -C docs html
