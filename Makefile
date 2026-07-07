CXX = g++
CXXFLAGS = -O2 -std=c++17 -Wall

all: build/bwtzip build/huffonly

build/bwtzip: src/bwtzip.cpp src/bwt_core.hpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -o $@ src/bwtzip.cpp

build/huffonly: src/huffonly.cpp src/bwt_core.hpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -o $@ src/huffonly.cpp

clean:
	rm -rf build

.PHONY: all clean
