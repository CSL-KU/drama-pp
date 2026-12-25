CXX ?= g++
CXXFLAGS ?= -g -std=c++11 -O3

all: measure bank_id row_size

measure: measure.cpp measure.h bank_mapping.h mapping_solver.h memory_info.h
	$(CXX) $(CXXFLAGS) -pthread measure.cpp -o measure

bank_id: bank_id.cpp bank_mapping.h
	$(CXX) $(CXXFLAGS) bank_id.cpp -o bank_id

row_size: row_size.cpp bank_mapping.h row_col_masks.h
	$(CXX) $(CXXFLAGS) row_size.cpp -o row_size

test_mapping: tests/test_mapping.cpp bank_mapping.h mapping_solver.h measure.h memory_info.h row_col_masks.h
	$(CXX) $(CXXFLAGS) tests/test_mapping.cpp -o test_mapping

test: all test_mapping
	./test_mapping
	python3 tests/test_cli.py

clean:
	rm -f measure bank_id row_size test_mapping

.PHONY: all test clean
