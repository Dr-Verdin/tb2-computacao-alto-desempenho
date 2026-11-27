#include "mpi_utils.h"

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Lê os dados no processo 0 e distribui a configuração para todos os processos.
void read_and_broadcast_input(int rank, char *filename, Simulation *simulation,
                              Config *config) {
    if (rank == 0) {
        int input_error = read_input(filename, simulation);

        // Encerra a execução caso ocorra um erro na leitura.
        if (input_error != 0) {
            fprintf(stderr, "Erro ao ler o arquivo de entrada\n");
            free_simulation(simulation);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        *config = simulation->config;
    }

    // Compartilha a configuração com todos os processos.
    int error = MPI_Bcast(config, sizeof(*config), MPI_BYTE, 0, MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro ao compartilhar configuracao\n",
                rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

// Divide as linhas da matriz entre os processos e calcula os dados necessários
// para a comunicação.
int calculate_decomposition(const Config *config, int rank, int size,
                            MpiDecomposition *decomp) {
    memset(decomp, 0, sizeof(*decomp));

    int base_rows = config->L / size;
    int remainder_rows = config->L % size;

    // Distribui as linhas restantes entre os primeiros processos.
    decomp->local_rows = base_rows + (rank < remainder_rows ? 1 : 0);

    // Calcula a primeira linha global pertencente ao processo.
    decomp->start_row =
        rank * base_rows + (rank < remainder_rows ? rank : remainder_rows);

    // Inicialmente, considera que não existem processos vizinhos.
    decomp->anterior_proc = MPI_PROC_NULL;
    decomp->proximo_proc = MPI_PROC_NULL;

    // Identifica os processos vizinhos, quando existem.
    if (decomp->local_rows > 0) {
        if (rank > 0)
            decomp->anterior_proc = rank - 1;

        if (decomp->start_row + decomp->local_rows < config->L)
            decomp->proximo_proc = rank + 1;
    }

    // Aloca os vetores utilizados na distribuição dos dados.
    size_t vector_size = (size_t)size * sizeof(int);

    decomp->send_counts = malloc(vector_size);
    decomp->displs = malloc(vector_size);
    decomp->send_counts_bytes = malloc(vector_size);
    decomp->displs_bytes = malloc(vector_size);

    int allocation_error =
        (decomp->send_counts == NULL || decomp->displs == NULL ||
         decomp->send_counts_bytes == NULL || decomp->displs_bytes == NULL);

    int global_error;

    // Verifica se algum processo apresentou erro de alocação.
    MPI_Allreduce(&allocation_error, &global_error, 1, MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);

    if (global_error) {
        free_decomposition(decomp);
        return 1;
    }

    int offset = 0;
    int invalid_size = 0;

    // Calcula as quantidades e deslocamentos dos dados de cada processo.
    for (int p = 0; p < size; p++) {
        int rows = base_rows + (p < remainder_rows ? 1 : 0);

        long long count = (long long)rows * config->C;
        long long count_bytes = count * sizeof(Cell);
        long long displacement_bytes = (long long)offset * sizeof(Cell);

        // Verifica se os valores cabem no limite de um inteiro.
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

    // Verifica se algum processo identificou tamanhos inválidos.
    MPI_Allreduce(&invalid_size, &global_error, 1, MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);

    if (global_error) {
        free_decomposition(decomp);
        return 1;
    }

    return 0;
}

// Aloca a estrutura local de cada processo e distribui os dados da simulação.
int distribute_local_data(Simulation *simulation, const Config *config,
                          int rank, const MpiDecomposition *decomp,
                          LocalSimulation *local) {
    int allocation_error = allocate_local_simulation(
        local, decomp->start_row, decomp->local_rows, config->C);

    int global_error;

    // Verifica se todos os processos conseguiram alocar a memória.
    MPI_Allreduce(&allocation_error, &global_error, 1, MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);

    if (global_error) {
        free_local_simulation(local);
        return 1;
    }

    // Distribui as células entre os processos.
    int error = MPI_Scatterv(
        rank == 0 ? simulation->cells : NULL, decomp->send_counts_bytes,
        decomp->displs_bytes, MPI_BYTE, local->cells,
        decomp->send_counts_bytes[rank], MPI_BYTE, 0, MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro no MPI_Scatterv de celulas\n", rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Distribui os valores de ativação.
    error = MPI_Scatterv(rank == 0 ? simulation->ativacao : NULL,
                         decomp->send_counts, decomp->displs, MPI_INT,
                         local->ativacao, decomp->send_counts[rank], MPI_INT, 0,
                         MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro no MPI_Scatterv de ativacao\n",
                rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Inicializa os estados locais com os valores recebidos.
    error = MPI_Scatterv(rank == 0 ? simulation->estado_atual : NULL,
                         decomp->send_counts, decomp->displs, MPI_INT,
                         local->estado_atual + config->C,
                         decomp->send_counts[rank], MPI_INT, 0, MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro no MPI_Scatterv de estados\n", rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Inicializa os tempos locais com os valores recebidos.
    error = MPI_Scatterv(rank == 0 ? simulation->tempo_atual : NULL,
                         decomp->send_counts, decomp->displs, MPI_INT,
                         local->tempo_atual + config->C,
                         decomp->send_counts[rank], MPI_INT, 0, MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro no MPI_Scatterv de tempos\n", rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    return 0;
}

// Realiza a troca das linhas de halo entre processos vizinhos.
void exchange_halos(LocalSimulation *local, const Config *config,
                    const MpiDecomposition *decomp) {
    // Processos sem linhas não precisam participar da troca.
    if (local->local_rows == 0)
        return;

    int C = config->C;
    int rows = local->local_rows;

    // Inicializa o halo superior na borda global.
    if (decomp->start_row == 0) {
        for (int j = 0; j < C; j++) {
            local->estado_atual[j] = ESTADO_NAO_COMBUSTIVEL;
            local->tempo_atual[j] = 0;
        }
    }

    // Inicializa o halo inferior na borda global.
    if (decomp->start_row + rows == config->L) {
        int halo_inferior = (rows + 1) * C;

        for (int j = 0; j < C; j++) {
            local->estado_atual[halo_inferior + j] = ESTADO_NAO_COMBUSTIVEL;
            local->tempo_atual[halo_inferior + j] = 0;
        }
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

// Executa a simulação paralela utilizando MPI e OpenMP e reúne os resultados
// finais.
int run_simulation(LocalSimulation *local, const Config *config,
                   const MpiDecomposition *decomp,
                   GlobalSimulationResult *global_result) {
    // Inicializa os resultados globais.
    memset(global_result, 0, sizeof(GlobalSimulationResult));
    global_result->pico_passo = -1;

    // Resultados calculados localmente por cada processo.
    LocalResult local_result = {0};

    // Variáveis para os resultados consolidados.
    long long novas_ignicoes_globais = 0;
    long long chamas_globais = 0;

    // Troca os halos antes da primeira iteração.
    exchange_halos(local, config, decomp);

    for (int passo = 0; passo < config->P; passo++) {
        // Executa uma iteração local.
        simulate_local_step(local, config, passo, &local_result);

        global_result->passos_executados++;

        // Soma as novas ignições de todos os processos.
        MPI_Allreduce(&local_result.novas_ignicoes, &novas_ignicoes_globais, 1,
                      MPI_LONG_LONG_INT, MPI_SUM, MPI_COMM_WORLD);

        global_result->total_novas_ignicoes += novas_ignicoes_globais;

        // Atualiza o pico de ignições, mantendo o primeiro passo em caso de
        // empate.
        if (novas_ignicoes_globais > global_result->pico_quantidade) {
            global_result->pico_quantidade = novas_ignicoes_globais;
            global_result->pico_passo = passo;
        }

        // Soma a quantidade de células em chamas de todos os processos.
        MPI_Allreduce(&local_result.em_chamas, &chamas_globais, 1,
                      MPI_LONG_LONG_INT, MPI_SUM, MPI_COMM_WORLD);

        // Encerra a simulação se não houver mais células em chamas.
        if (chamas_globais == 0)
            break;

        // Troca os halos para a próxima iteração.
        exchange_halos(local, config, decomp);
    }

    // Guarda as estatísticas locais da última iteração.
    global_result->resultado_final = local_result;

    return 0;
}

// Reúne os estados e tempos finais de todos os processos no processo 0.
int gather_final_data(Simulation *simulation, const Config *config, int rank,
                      const MpiDecomposition *decomp,
                      const LocalSimulation *local) {
    // Reúne os estados finais.
    int error = MPI_Gatherv(
        local->estado_atual + config->C, decomp->send_counts[rank], MPI_INT,
        rank == 0 ? simulation->estado_atual : NULL, decomp->send_counts,
        decomp->displs, MPI_INT, 0, MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro no MPI_Gatherv de estados\n", rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Reúne os tempos finais.
    error = MPI_Gatherv(
        local->tempo_atual + config->C, decomp->send_counts[rank], MPI_INT,
        rank == 0 ? simulation->tempo_atual : NULL, decomp->send_counts,
        decomp->displs, MPI_INT, 0, MPI_COMM_WORLD);

    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Processo %d: erro no MPI_Gatherv de tempos\n", rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    return 0;
}

// Soma as estatísticas finais calculadas por todos os processos.
int reduce_final_statistics(const LocalResult *local_result,
                            LocalResult *global_result) {
    // Organiza as estatísticas locais em um vetor para a redução.
    long long local_values[5] = {
        local_result->nao_combustiveis, local_result->intactas,
        local_result->em_chamas, local_result->queimadas,
        local_result->contencao};

    long long global_values[5];

    // Soma os valores de todos os processos e disponibiliza o resultado para
    // todos.
    int error = MPI_Allreduce(local_values, global_values, 5, MPI_LONG_LONG_INT,
                              MPI_SUM, MPI_COMM_WORLD);

    // Verifica se ocorreu algum erro na operação MPI.
    if (error != MPI_SUCCESS) {
        fprintf(stderr, "Erro ao reduzir as estatísticas finais\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Armazena as estatísticas globais na estrutura de resultado.
    global_result->nao_combustiveis = global_values[0];
    global_result->intactas = global_values[1];
    global_result->em_chamas = global_values[2];
    global_result->queimadas = global_values[3];
    global_result->contencao = global_values[4];

    return 0;
}

// Libera a memória utilizada pelas estruturas de decomposição.
void free_decomposition(MpiDecomposition *decomp) {
    free(decomp->send_counts);
    free(decomp->displs);
    free(decomp->send_counts_bytes);
    free(decomp->displs_bytes);

    // Reinicializa a estrutura.
    memset(decomp, 0, sizeof(MpiDecomposition));
}