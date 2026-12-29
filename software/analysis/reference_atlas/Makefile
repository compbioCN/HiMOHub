# Build only native routines. No atlas input is read by this target.
CXX ?= g++
CXXFLAGS ?= -O3
HNSW_INCLUDE ?= $(shell Rscript --vanilla -e 'cat(system.file("include", package="RcppHNSW"))')

.PHONY: all
all: scripts/measure.so scripts/stable.so scripts/nn.so technical/stream.so \
     rescue/.cache/sparser rescue/.cache/mtx technical_extra/.tmp/dense

scripts/measure.so scripts/stable.so: %.so: %.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -fPIC -shared $< -o $@

scripts/nn.so: scripts/nn.cpp
	test -f "$(HNSW_INCLUDE)/hnswlib.h"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -I"$(HNSW_INCLUDE)" -fPIC -shared $< -o $@ -pthread

technical/stream.so: technical/stream.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -fPIC -shared $< -o $@ -ldeflate

rescue/.cache/sparser: rescue/sparse.cpp
	mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< -o $@

rescue/.cache/mtx: rescue/mtx.cpp
	mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< -o $@ -lz

technical_extra/.tmp/dense: technical_extra/dense.cpp
	mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $< -o $@
