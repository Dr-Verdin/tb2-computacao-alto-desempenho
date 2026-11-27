#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>

#include "input.h"
#include "mpi_utils.h"
#include "output.h"
#include "simulation_mpi_omp.h"

int main(int argc, char **argv) {
    // Inicializa MPI com suporte a threads.
    int provided;
    int mpi_error =
        MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

    if (mpi_error != MPI_SUCCESS)
        return 1;

    int rank, size;

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Verifica o suporte a threads.
    if (provided < MPI_THREAD_FUNNELED) {
        if (rank == 0)
            fprintf(stderr, "MPI nao oferece suporte a MPI_THREAD_FUNNELED.\n");

        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Verifica os argumentos.
    if (argc != 2) {
        if (rank == 0)
            fprintf(stderr, "Uso: %s <arquivo_entrada>\n", argv[0]);

        MPI_Finalize();
        return 1;
    }

    Simulation simulation = {0};
    Config config = {0};

    // Lê a entrada e compartilha a configuração.
    read_and_broadcast_input(rank, argv[1], &simulation, &config);

    // Calcula a decomposição entre os processos.
    MpiDecomposition decomp = {0};

    if (calculate_decomposition(&config, rank, size, &decomp) != 0) {
        if (rank == 0) {
            fprintf(stderr, "Erro ao calcular a decomposicao.\n");
            free_simulation(&simulation);
        }

        MPI_Finalize();
        return 1;
    }

    // Aloca e distribui os dados locais.
    LocalSimulation local = {0};

    if (distribute_local_data(&simulation, &config, rank, &decomp, &local) !=
        0) {

        if (rank == 0) {
            fprintf(stderr, "Erro ao alocar memoria local.\n");
            free_simulation(&simulation);
        }

        free_decomposition(&decomp);
        MPI_Finalize();
        return 1;
    }

    // TEMPORARIO: mostra a distribuicao das linhas.
    printf("Processo %d: linhas %d ate %d (%d linhas)\n", rank,
           decomp.start_row, decomp.start_row + decomp.local_rows - 1,
           decomp.local_rows);

    // TODO: distribuir os estados e tempos iniciais.
    // Depois disso, realizar a troca dos halos e executar a simulacao.

    // Libera a memória.
    free_local_simulation(&local);
    free_decomposition(&decomp);

    if (rank == 0)
        free_simulation(&simulation);

    MPI_Finalize();
    return 0;
}