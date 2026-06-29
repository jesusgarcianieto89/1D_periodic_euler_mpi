CXX = mpic++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -pedantic
INCLUDES = -Iincludes
TARGET = wave_mpi
SRC = src/main.cpp src/DataStructs.cpp src/FluxFunctions.cpp src/RHSoperator.cpp src/rk4.cpp

.PHONY: all clean validate strong weak plots report benchmark sysinfo

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(SRC) -o $(TARGET)

validate: $(TARGET)
	mpirun -np 1 ./$(TARGET) --points 10001 --tf 1.0 --cfl 2.4 --write-output 0
	mpirun -np 4 ./$(TARGET) --points 10001 --tf 1.0 --cfl 2.4 --write-output 0

sysinfo:
	bash scripts/system_info.sh

strong: $(TARGET)
	bash scripts/run_strong_scaling.sh

weak: $(TARGET)
	bash scripts/run_weak_scaling.sh

plots:
	python3 scripts/plot_scaling.py --strong results/strong_scaling.csv --weak results/weak_scaling.csv --out figures

report: plots
	bash scripts/build_report.sh

benchmark: sysinfo validate strong weak plots report

clean:
	rm -f $(TARGET)
	rm -f report/*.aux report/*.log report/*.out report/*.toc report/*.lof report/*.lot report/*.fls report/*.fdb_latexmk report/*.pdf
