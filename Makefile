CXX ?= c++
PYTHON ?= python3
PREFIX ?= /usr/local
FLINT_PREFIX ?= $(PREFIX)
PARI_PREFIX ?= $(PREFIX)
GSL_PREFIX ?= $(PREFIX)
CPPFLAGS += -I$(FLINT_PREFIX)/include -I$(PARI_PREFIX)/include -I$(GSL_PREFIX)/include
LDFLAGS += -L$(FLINT_PREFIX)/lib -L$(PARI_PREFIX)/lib -L$(GSL_PREFIX)/lib
LDFLAGS += -Wl,-rpath,$(FLINT_PREFIX)/lib -Wl,-rpath,$(PARI_PREFIX)/lib -Wl,-rpath,$(GSL_PREFIX)/lib
CXXFLAGS ?= -O2

.PHONY: all native analytic verify verify-primes manifest check smoke clean
all: native analytic
native: bin/prime-search bin/prime-replay bin/fk-generate bin/fk-census
analytic: bin/residue bin/friedman
bin:
	mkdir -p bin
bin/prime-search: principality/search.cpp | bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< -o $@ $(LDFLAGS) -lflint -lpari -lgmp -lmpfr
bin/prime-replay: principality/replay.cpp | bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< -o $@ $(LDFLAGS) -lpari -lgmp
bin/fk-generate: fk/generate.cpp | bin
	$(CXX) $(CXXFLAGS) -std=c++17 $< -o $@
bin/fk-census: fk/census.cpp | bin
	$(CXX) $(CXXFLAGS) -std=c++17 $< -o $@
bin/residue: analytic/proofs/cyclotomic_regulator_bound.cc analytic/bounded.h | bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++20 $< -o $@ $(LDFLAGS) -lflint -lmpfr -lgmp
bin/friedman: analytic/proofs/friedman_regulator_bound.cc analytic/bounded.h | bin
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++20 $< -o $@ $(LDFLAGS) -lflint -lmpfr -lgmp -lgsl
check:
	$(PYTHON) -B scripts/check_bounds.py
verify-primes: bin/prime-replay
	$(PYTHON) -B scripts/check_principality.py
manifest:
	$(PYTHON) -B scripts/check_manifest.py
verify: manifest check verify-primes
smoke: native
	$(PYTHON) -B scripts/smoke.py
clean:
	rm -f bin/prime-search bin/prime-replay bin/fk-generate bin/fk-census bin/residue bin/friedman
