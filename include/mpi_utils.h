#ifndef MPI_UTILS_H
#define MPI_UTILS_H

#include <mpi.h>

#include "input.h"
#include "simulation_mpi_omp.h"

// Informações sobre a distribuição das linhas entre os processos.
typedef struct {
    int start_row;
    int local_rows;

    int anterior_proc;
    int proximo_proc;

    int *send_counts;
    int *displs;
    int *send_counts_bytes;
    int *displs_bytes;
} MpiDecomposition;

// Lê a entrada no processo 0 e compartilha a configuração.
void read_and_broadcast_input(int rank, char *filename, Simulation *simulation,
                              Config *config);

// Calcula a distribuição das linhas e os vizinhos de cada processo.
int calculate_decomposition(const Config *config, int rank, int size,
                            MpiDecomposition *decomp);

// Distribui os dados iniciais para os processos.
int distribute_local_data(Simulation *simulation, const Config *config,
                          int rank, const MpiDecomposition *decomp,
                          LocalSimulation *local);

// Realiza a troca das linhas de halo.
void exchange_halos(LocalSimulation *local, const Config *config,
                    const MpiDecomposition *decomp);

// Reúne os estados e tempos finais de todos os processos no processo 0.
int gather_final_data(Simulation *simulation, const Config *config, int rank,
                      const MpiDecomposition *decomp,
                      const LocalSimulation *local);

// Executa a simulação paralela utilizando MPI e OpenMP e reúne os resultados
// finais.
int run_simulation(LocalSimulation *local, const Config *config,
                   const MpiDecomposition *decomp,
                   GlobalSimulationResult *global_result);

// Soma as estatísticas finais calculadas por todos os processos.
int reduce_final_statistics(const LocalResult *local_result,
                            LocalResult *global_result);

// Libera os vetores da decomposição.
void free_decomposition(MpiDecomposition *decomp);

#endif