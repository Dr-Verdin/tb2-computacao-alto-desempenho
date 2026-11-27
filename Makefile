
FLAGS = -Wall -Wextra -Wpedantic -Iinclude
OMP_FLAGS = -fopenmp

OBJECTS = input.o output.o

all: fire_seq fire_mpi_omp 

fire_seq: $(OBJECTS) src/fire_seq.c
	gcc src/fire_seq.c $(OBJECTS) $(FLAGS) $(OMP_FLAGS) -o $@

fire_mpi_omp: $(OBJECTS) simulation_mpi_omp.o mpi_utils.o src/fire_mpi_omp.c
	mpicc src/fire_mpi_omp.c $(OBJECTS) simulation_mpi_omp.o mpi_utils.o $(FLAGS) $(OMP_FLAGS) -o $@

mpi_utils.o: src/mpi_utils.c
	mpicc $(FLAGS) $(OMP_FLAGS) -c src/mpi_utils.c -o $@

input.o: src/input.c
	gcc $(FLAGS) -c src/input.c -o $@

output.o: src/output.c
	gcc $(FLAGS) -c src/output.c -o $@

simulation_mpi_omp.o: src/simulation_mpi_omp.c
	mpicc $(FLAGS) $(OMP_FLAGS) -c src/simulation_mpi_omp.c -o $@

clean:
	rm -f fire_seq fire_mpi_omp *.o
