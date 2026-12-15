CXX ?= g++
CXXFLAGS ?= -O3 -march=native -flto
CPPFLAGS ?=
WARNINGS := -Wall -Wextra -Wpedantic -Wconversion -Wshadow
LDLIBS := -lz -pthread
TARGETS := v4mer v4mer-jf

.PHONY: all clean

all: $(TARGETS)

v4mer: v4mer.cpp v4mer_core.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(WARNINGS) $< -o $@ $(LDLIBS)

v4mer-jf: v4mer_jf.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(WARNINGS) $< -o $@

clean:
	rm -f $(TARGETS) test-core v4mer-sanitize test-core-sanitize check-tsv

SANFLAGS := -std=c++17 -O1 -g1 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -no-pie

.PHONY: test test-sanitize

test-core: tests/test_core.cpp v4mer_core.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(WARNINGS) -I. $< -o $@ $(LDLIBS)

test: all test-core
	./test-core
	python3 tests/test_v4mer.py -v

v4mer-sanitize: v4mer.cpp v4mer_core.hpp
	$(CXX) $(CPPFLAGS) $(SANFLAGS) $(WARNINGS) $< -o $@ $(LDLIBS)

test-core-sanitize: tests/test_core.cpp v4mer_core.hpp
	$(CXX) $(CPPFLAGS) $(SANFLAGS) $(WARNINGS) -I. $< -o $@ $(LDLIBS)

test-sanitize: v4mer-sanitize test-core-sanitize
	./test-core-sanitize
	V4MER=./v4mer-sanitize python3 tests/test_v4mer.py -v

.PHONY: test-jellyfish test-benchmarks

test-jellyfish: all
	python3 tests/check_jellyfish.py

test-benchmarks: check-tsv
	python3 -B tests/test_benchmarks.py -v

check-tsv: tests/check_tsv.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 $(WARNINGS) $< -o $@
