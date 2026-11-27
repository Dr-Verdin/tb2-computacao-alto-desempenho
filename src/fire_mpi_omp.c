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

    // Troca os halos antes da primeira iteração.
    exchange_halos(&local, &config, &decomp);

    // Armazena os resultados calculados por este processo.
    LocalResult result = {0};

    // Armazena os resultados consolidados de todos os processos.
    long long novas_ignicoes_globais = 0;
    long long total_novas_ignicoes = 0;
    long long chamas_globais = 0;

    for (int passo = 0; passo < config.P; passo++) {
        // Executa uma iteração local.
        simulate_local_step(&local, &config, passo, &result);

        // Soma as novas ignições de todos os processos.
        MPI_Allreduce(&result.novas_ignicoes, &novas_ignicoes_globais, 1,
                      MPI_LONG_LONG_INT, MPI_SUM, MPI_COMM_WORLD);

        total_novas_ignicoes += novas_ignicoes_globais;

        // Soma a quantidade de células em chamas de todos os processos.
        MPI_Allreduce(&result.em_chamas, &chamas_globais, 1, MPI_LONG_LONG_INT,
                      MPI_SUM, MPI_COMM_WORLD);

        // Encerra a simulação se não houver mais células em chamas.
        if (chamas_globais == 0)
            break;

        // Troca os halos para a próxima iteração.
        exchange_halos(&local, &config, &decomp);
    }

    gather_final_data(&simulation, &config, rank, &decomp, &local);

    // TEMPORARIO: mostra a distribuicao das linhas.
    printf("Processo %d: linhas %d ate %d (%d linhas)\n", rank,
           decomp.start_row, decomp.start_row + decomp.local_rows - 1,
           decomp.local_rows);

    // Libera a memória.
    free_local_simulation(&local);
    free_decomposition(&decomp);

    if (rank == 0)
        free_simulation(&simulation);

    MPI_Finalize();
    return 0;
}