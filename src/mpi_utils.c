#include "mpi_utils.h"

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void read_and_broadcast_input(int rank, char *filename, Simulation *simulation,
                              Config *config) {
    if (rank == 0) {
        int input_error = read_input(filename, simulation);

        if (input_error != 0) {
            fprintf(stderr, "Erro ao ler o arquivo de entrada\n");
            free_simulation(simulation);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        *config = simulation->config;
    }

    MPI_Bcast(config, sizeof(*config), MPI_BYTE, 0, MPI_COMM_WORLD);
}

int calculate_decomposition(const Config *config, int rank, int size,
                            MpiDecomposition *decomp) {
    memset(decomp, 0, sizeof(*decomp));

    int base_rows = config->L / size;
    int remainder_rows = config->L % size;

    decomp->local_rows = base_rows + (rank < remainder_rows ? 1 : 0);

    decomp->start_row =
        rank * base_rows + (rank < remainder_rows ? rank : remainder_rows);

    decomp->anterior_proc = MPI_PROC_NULL;
    decomp->proximo_proc = MPI_PROC_NULL;

    if (decomp->local_rows > 0) {
        if (rank > 0)
            decomp->anterior_proc = rank - 1;

        if (decomp->start_row + decomp->local_rows < config->L)
            decomp->proximo_proc = rank + 1;
    }

    decomp->send_counts = malloc(size * sizeof(int));
    decomp->displs = malloc(size * sizeof(int));
    decomp->send_counts_bytes = malloc(size * sizeof(int));
    decomp->displs_bytes = malloc(size * sizeof(int));

    int allocation_error =
        (decomp->send_counts == NULL || decomp->displs == NULL ||
         decomp->send_counts_bytes == NULL || decomp->displs_bytes == NULL);

    int global_error;

    MPI_Allreduce(&allocation_error, &global_error, 1, MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);

    if (global_error) {
        free_decomposition(decomp);
        return 1;
    }

    int offset = 0;
    int invalid_size = 0;

    for (int p = 0; p < size; p++) {
        int rows = base_rows + (p < remainder_rows ? 1 : 0);

        long long count = (long long)rows * config->C;
        long long count_bytes = count * sizeof(Cell);
        long long displacement_bytes = (long long)offset * sizeof(Cell);

        if (count > INT_MAX || (long long)offset + count > INT_MAX ||
            count_bytes > INT_MAX ||
            displacement_bytes + count_bytes > INT_MAX) {
            invalid_size = 1;
            break;
        }

        decomp->send_counts[p] = (int)count;
        decomp->displs[p] = offset;

        decomp->send_counts_bytes[p] = (int)count_bytes;
        decomp->displs_bytes[p] = (int)displacement_bytes;

        offset += (int)count;
    }

    MPI_Allreduce(&invalid_size, &global_error, 1, MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);

    if (global_error) {
        free_decomposition(decomp);
        return 1;
    }

    return 0;
}

int distribute_local_data(Simulation *simulation, const Config *config,
                          int rank, const MpiDecomposition *decomp,
                          LocalSimulation *local) {
    int allocation_error = allocate_local_simulation(
        local, decomp->start_row, decomp->local_rows, config->C);

    int global_error;

    MPI_Allreduce(&allocation_error, &global_error, 1, MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);

    if (global_error) {
        free_local_simulation(local);
        return 1;
    }

    int error = MPI_Scatterv(
        rank == 0 ? simulation->cells : NULL, decomp->send_counts_bytes,
        decomp->displs_bytes, MPI_BYTE, local->cells,
        decomp->send_counts_bytes[rank], MPI_BYTE, 0, MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro no MPI_Scatterv de celulas\n", rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    error = MPI_Scatterv(rank == 0 ? simulation->ativacao : NULL,
                         decomp->send_counts, decomp->displs, MPI_INT,
                         local->ativacao, decomp->send_counts[rank], MPI_INT, 0,
                         MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro no MPI_Scatterv de ativacao\n",
                rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    return 0;
}

void exchange_halos(LocalSimulation *local, const Config *config,
                    const MpiDecomposition *decomp) {
    if (local->local_rows == 0)
        return;

    int C = config->C;
    int rows = local->local_rows;

    // Inicializa o halo superior na borda global.
    if (decomp->start_row == 0) {
        for (int j = 0; j < C; j++)
            local->estado_atual[j] = ESTADO_NAO_COMBUSTIVEL;
    }

    // Inicializa o halo inferior na borda global.
    if (decomp->start_row + rows == config->L) {
        int halo_inferior = (rows + 1) * C;

        for (int j = 0; j < C; j++)
            local->estado_atual[halo_inferior + j] = ESTADO_NAO_COMBUSTIVEL;
    }

    // Envia a primeira linha para o processo anterior
    // e recebe a primeira linha do seguinte no halo inferior.
    MPI_Sendrecv(local->estado_atual + C, C, MPI_INT, decomp->anterior_proc, 0,
                 local->estado_atual + (rows + 1) * C, C, MPI_INT,
                 decomp->proximo_proc, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    // Envia a última linha para o processo seguinte
    // e recebe a última linha do anterior no halo superior.
    MPI_Sendrecv(local->estado_atual + rows * C, C, MPI_INT,
                 decomp->proximo_proc, 1, local->estado_atual, C, MPI_INT,
                 decomp->anterior_proc, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
}

void free_decomposition(MpiDecomposition *decomp) {
    free(decomp->send_counts);
    free(decomp->displs);
    free(decomp->send_counts_bytes);
    free(decomp->displs_bytes);

    memset(decomp, 0, sizeof(MpiDecomposition));
}