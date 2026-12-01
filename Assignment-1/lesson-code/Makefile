CXX      := g++
CXXFLAGS := -std=c++17 -O2 -Wall -Wextra -Wpedantic -I.

ifeq ($(OS),Windows_NT)
  EXE       := .exe
  LDFLAGS   := -static
  PYTHON    := $(if $(wildcard ../../.venv/Scripts/python.exe),$(subst /,\,$(abspath ../../.venv/Scripts/python.exe)),python)
  PLOT_CMD  := "$(PYTHON)" task7-8/task8_9_plot.py
  CLEAN_CMD := cmd /c "del /f /q *.o task2-3\*.o task4-6\*.o task7-8\*.o task2-3\task2_sort.exe task2-3\task3_sort_compare.exe task4-6\task4_strassen.exe task4-6\task5_6_matmul_compare.exe task7-8\task7_benchmark.exe 2>nul & exit /b 0"
else
  EXE       :=
  LDFLAGS   :=
  PYTHON    := $(if $(wildcard ../../.venv/bin/python3),$(abspath ../../.venv/bin/python3),python3)
  PLOT_CMD  := MPLCONFIGDIR=/tmp/mpl "$(PYTHON)" task7-8/task8_9_plot.py
  CLEAN_CMD := rm -f *.o task2-3/*.o task4-6/*.o task7-8/*.o $(TARGETS)
endif

TARGETS := task2-3/task2_sort$(EXE) \
           task2-3/task3_sort_compare$(EXE) \
           task4-6/task4_strassen$(EXE) \
           task4-6/task5_6_matmul_compare$(EXE) \
           task7-8/task7_benchmark$(EXE)

.PHONY: all clean run-task2 run-task3 run-task4 run-task5-6 run-task7 run-task8-9

all: $(TARGETS)

# Shared matrix I/O
matrix_io.o: matrix_io.cpp matrix_io.h
	$(CXX) $(CXXFLAGS) -c matrix_io.cpp -o matrix_io.o

# Tasks 2-3: Sorting
task2-3/sorting.o: task2-3/sorting.cpp task2-3/sorting.h
	$(CXX) $(CXXFLAGS) -c task2-3/sorting.cpp -o task2-3/sorting.o

task2-3/task2_sort.o: task2-3/task2_sort.cpp matrix_io.h task2-3/sorting.h
	$(CXX) $(CXXFLAGS) -c task2-3/task2_sort.cpp -o task2-3/task2_sort.o

task2-3/task3_sort_compare.o: task2-3/task3_sort_compare.cpp matrix_io.h task2-3/sorting.h
	$(CXX) $(CXXFLAGS) -c task2-3/task3_sort_compare.cpp -o task2-3/task3_sort_compare.o

task2-3/task2_sort$(EXE): matrix_io.o task2-3/sorting.o task2-3/task2_sort.o
	$(CXX) $(CXXFLAGS) $(LDFLAGS) matrix_io.o task2-3/sorting.o task2-3/task2_sort.o -o task2-3/task2_sort$(EXE)

task2-3/task3_sort_compare$(EXE): matrix_io.o task2-3/sorting.o task2-3/task3_sort_compare.o
	$(CXX) $(CXXFLAGS) $(LDFLAGS) matrix_io.o task2-3/sorting.o task2-3/task3_sort_compare.o -o task2-3/task3_sort_compare$(EXE)

# Tasks 4-6: Matrix Multiplication
task4-6/matmul.o: task4-6/matmul.cpp task4-6/matmul.h matrix_io.h
	$(CXX) $(CXXFLAGS) -c task4-6/matmul.cpp -o task4-6/matmul.o

task4-6/task4_strassen.o: task4-6/task4_strassen.cpp matrix_io.h task4-6/matmul.h
	$(CXX) $(CXXFLAGS) -c task4-6/task4_strassen.cpp -o task4-6/task4_strassen.o

task4-6/task5_6_matmul_compare.o: task4-6/task5_6_matmul_compare.cpp matrix_io.h task4-6/matmul.h
	$(CXX) $(CXXFLAGS) -c task4-6/task5_6_matmul_compare.cpp -o task4-6/task5_6_matmul_compare.o

task4-6/task4_strassen$(EXE): matrix_io.o task4-6/matmul.o task4-6/task4_strassen.o
	$(CXX) $(CXXFLAGS) $(LDFLAGS) matrix_io.o task4-6/matmul.o task4-6/task4_strassen.o -o task4-6/task4_strassen$(EXE)

task4-6/task5_6_matmul_compare$(EXE): matrix_io.o task4-6/matmul.o task4-6/task5_6_matmul_compare.o
	$(CXX) $(CXXFLAGS) $(LDFLAGS) matrix_io.o task4-6/matmul.o task4-6/task5_6_matmul_compare.o -o task4-6/task5_6_matmul_compare$(EXE)

# Tasks 7-8: Multi-Size Benchmark
task7-8/task7_benchmark.o: task7-8/task7_benchmark.cpp matrix_io.h task2-3/sorting.h task4-6/matmul.h
	$(CXX) $(CXXFLAGS) -c task7-8/task7_benchmark.cpp -o task7-8/task7_benchmark.o

task7-8/task7_benchmark$(EXE): matrix_io.o task2-3/sorting.o task4-6/matmul.o task7-8/task7_benchmark.o
	$(CXX) $(CXXFLAGS) $(LDFLAGS) matrix_io.o task2-3/sorting.o task4-6/matmul.o task7-8/task7_benchmark.o -o task7-8/task7_benchmark$(EXE)

run-task2: task2-3/task2_sort$(EXE)
	./task2-3/task2_sort$(EXE)

run-task3: task2-3/task3_sort_compare$(EXE)
	./task2-3/task3_sort_compare$(EXE)

run-task4: task4-6/task4_strassen$(EXE)
	./task4-6/task4_strassen$(EXE)

run-task5-6: task4-6/task5_6_matmul_compare$(EXE)
	./task4-6/task5_6_matmul_compare$(EXE)

run-task7: task7-8/task7_benchmark$(EXE)
	./task7-8/task7_benchmark$(EXE)

run-task8-9:
	$(PLOT_CMD)

clean:
	$(CLEAN_CMD)
