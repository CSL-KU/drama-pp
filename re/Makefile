CXX ?= g++
CXXFLAGS ?= -g -std=c++11 -O3

all: measure bank_id

measure: measure.cpp measure.h bank_mapping.h mapping_solver.h
	$(CXX) $(CXXFLAGS) measure.cpp -o measure

bank_id: bank_id.cpp bank_mapping.h
	$(CXX) $(CXXFLAGS) bank_id.cpp -o bank_id

test_mapping: tests/test_mapping.cpp bank_mapping.h mapping_solver.h measure.h
	$(CXX) $(CXXFLAGS) tests/test_mapping.cpp -o test_mapping

test: all test_mapping
	./test_mapping
	python3 tests/test_cli.py

clean:
	rm -f measure bank_id test_mapping

.PHONY: all test clean
