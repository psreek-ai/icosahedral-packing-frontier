CXX ?= g++
CXXFLAGS ?= -O3 -march=native -fopenmp -funroll-loops -std=c++17 -Wall -Wextra

.PHONY: all run verify clean

all: ipack_solver

ipack_solver: ipack_solver.cpp
	$(CXX) $(CXXFLAGS) ipack_solver.cpp -o ipack_solver

run: ipack_solver
	./ipack_solver
	python3 verify_ipack.py ipack_records.json

verify:
	python3 verify_ipack.py certified_ipack_records.json

clean:
	rm -f ipack_solver ipack_records.json
