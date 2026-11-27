#include <mpi.h>
#include <omp.h>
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

    // Obtém o identificador do processo e a quantidade total de processos.
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Verifica se o suporte a threads solicitado foi disponibilizado.
    if (provided < MPI_THREAD_FUNNELED) {
        if (rank == 0)
            fprintf(stderr, "MPI nao oferece suporte a MPI_THREAD_FUNNELED.\n");

        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Verifica se o arquivo de entrada foi informado corretamente.
    if (argc != 2) {
        if (rank == 0)
            fprintf(stderr, "Uso: %s <arquivo_entrada>\n", argv[0]);

        MPI_Finalize();
        return 1;
    }

    Simulation simulation = {0};
    Config config = {0};

    // Lê os dados de entrada e compartilha a configuração entre os processos.
    read_and_broadcast_input(rank, argv[1], &simulation, &config);

    // Calcula a distribuição das linhas da matriz entre os processos.
    MpiDecomposition decomp = {0};

    if (calculate_decomposition(&config, rank, size, &decomp) != 0) {
        if (rank == 0) {
            fprintf(stderr, "Erro ao calcular a decomposicao.\n");
            free_simulation(&simulation);
        }

        MPI_Finalize();
        return 1;
    }

    // Aloca a memória local e distribui os dados da simulação.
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

    GlobalSimulationResult global_result = {0};
    double inicio, fim;

    // Sincroniza os processos antes de iniciar a medição do tempo.
    MPI_Barrier(MPI_COMM_WORLD);
    inicio = omp_get_wtime();

    // Executa a simulação paralela utilizando MPI e OpenMP.
    run_simulation(&local, &config, &decomp, &global_result);

    // Sincroniza os processos e registra o tempo total da simulação.
    MPI_Barrier(MPI_COMM_WORLD);
    fim = omp_get_wtime();

    LocalResult global_statistics = {0};

    // Reúne as estatísticas finais calculadas por todos os processos.
    reduce_final_statistics(&global_result.resultado_final, &global_statistics);

    // Reúne os dados locais para reconstruir a matriz completa no processo 0.
    gather_final_data(&simulation, &config, rank, &decomp, &local);

    // Monta e imprime o resultado final da simulação no processo 0.
    if (rank == 0) {
        Result final_result = {0};

        build_final_result(&simulation, &global_result, &global_statistics,
                           fim - inicio, &final_result);

        print_results(&final_result);
    }

    // Libera a memória utilizada pelas estruturas locais e de decomposição.
    free_local_simulation(&local);
    free_decomposition(&decomp);

    // Libera os dados globais no processo responsável pela entrada.
    if (rank == 0)
        free_simulation(&simulation);

    // Finaliza o ambiente MPI.
    MPI_Finalize();
    return 0;
}