#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <mpi.h>

/* Programa principal (runner) para a versão paralela com MPI e OpenMP.
 * Fluxo resumido: ler entrada, executar simulação, calcular resultados finais
 * (checksum e percentuais) e imprimir saída.
 */
#include "input.h"
#include "output.h"
#include "simulation_mpi_omp.h"

// Responsável pela liberação de memória local de cada processo
void free_local_simulation(LocalSimulation *local){
    // Libera memória
    free(local->cells);
    free(local->activation);
    free(local->current_state);
    free(local->next_state);
    free(local->current_time);
    free(local->next_time);

    memset(local, 0, sizeof(LocalSimulation));
}

// Responsável pela alocação de memória local de cada processo
int allocate_local_simulation(LocalSimulation *local, int start_row, int local_row, int C){
    // Inicializa os ponteiros
    local->cells = NULL;
    local->activation = NULL;
    local->current_state = NULL;
    local->next_state = NULL;
    local->current_time = NULL;
    local->next_time = NULL;
    
    // Registramos as informações do processo
    local->start_row = start_row;
    local->local_rows = local_row;
    local->C = C;

    // Alocação dos vetores
    size_t local_size = (size_t)local_row * C;
    size_t allocation_size = local_size > 0 ? local_size : 1;   // Evita erro quando tem processos com 0 linhas
    size_t halo_size = (size_t)(local_row + 2) * C;

    local->cells = malloc(allocation_size * sizeof(Cell));
    local->activation = malloc(allocation_size * sizeof(int));

    local->current_state = malloc(halo_size * sizeof(int));
    local->next_state = malloc(halo_size * sizeof(int));

    local->current_time = malloc(halo_size * sizeof(int));
    local->next_time = malloc(halo_size * sizeof(int));

    if(local->cells == NULL || local->activation == NULL || local->current_state == NULL || local->next_state == NULL || local->current_time == NULL || local->next_time == NULL){
        free_local_simulation(local);

        return 1;
    }

    // Inicialização dos vetores
    memset(local->next_state, 0, halo_size * sizeof(int));
    memset(local->next_time, 0, halo_size * sizeof(int));

    return 0;
}

int main(int argc, char **argv){
    // Inicializa MPI com suporte a threads;
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Verifica se o nível de suporte a threads é suficiente e se os argumentos estão corretos
    if(provided < MPI_THREAD_FUNNELED){
        if(rank == 0)
            fprintf(stderr, "MPI nao oferece suporte a MPI_THREAD_FUNNELED.\n");
        
        MPI_Abort(MPI_COMM_WORLD, 1);   // Derruba todos os processos MPI se não houver suporte a threads
    }

    if(argc != 2){
        if(rank == 0)
            fprintf(stderr, "Uso: %s <arquivo_entrada>\n", argv[0]);

        MPI_Finalize();     // Finaliza MPI antes de sair
        return 1;
    }

    Simulation simulation = {0};    // Estrutura de simulação compartilhada entre os processos
    Config config = {0};                  // Cópia dos parâmetros da simulação que será distribuída para todos os processos
    int input_error = 0;

    // Apenas o processo 0 lê o arquivo de entrada e preenche a estrutura de simulação
    if(rank == 0){
        input_error = read_input(argv[1], &simulation);

        if(input_error != 0){
            fprintf(stderr, "Erro ao ler o arquivo de entrada\n");

            free_simulation(&simulation);
            MPI_Abort(MPI_COMM_WORLD, 1);   // Derruba todos os processos
        } else {
            config = simulation.config;   // Copia os parâmetros da simulação para a estrutura Config
        }
    }

    // Compartilha os parâmetros da simulação (Config) para todos os processos
    MPI_Bcast(&config, sizeof(config), MPI_BYTE, 0, MPI_COMM_WORLD);

    // Decomposição unidimensional: cada processo recebe um bloco de linhas da matriz global
    int base_rows = config.L / size;        // Número de linhas base para cada processo
    int remainder_rows = config.L % size;   // Linhas restantes que não podem ser divididas igualmente

    int local_rows = base_rows + (rank < remainder_rows ? 1 : 0);                       // Cada processo recebe uma linha extra se rank < remainder_rows
    int start_row = rank * base_rows + (rank < remainder_rows ? rank : remainder_rows); // Calcula a linha inicial global para cada processo

    //
    int *sendcounts = malloc(size * sizeof(int)); // Vetor para armazenar o número de células de cada processo
    int *displs = malloc(size * sizeof(int));    // Vetor para armazenar os deslocamentos para cada processo
    int allocation_error = (sendcounts == NULL || displs == NULL);
    
    int global_error;
    MPI_Allreduce(&allocation_error, &global_error, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD); // Verifica se algum processo falhou na alocação de memória
    
    if(global_error){
        if(rank == 0){
            fprintf(stderr, "Erro de alocacao de memoria\n");
            free_simulation(&simulation);
        }

        free(sendcounts);
        free(displs);
        
        MPI_Finalize();
        return 1;
    }

    int offset = 0;         // Indica a posição inicial da próxima parte da matriz global que será distribuída
    int invalid_size = 0;

    for(int p = 0; p < size; p++){
        int rows = base_rows + (p < remainder_rows ? 1 : 0);
        long long count = (long long)rows * config.C; // Número de células que cada processo receberá
        
        if(count > INT_MAX || (long long)offset + count > INT_MAX){
            invalid_size = 1;
            break;
        }

        sendcounts[p] = (int)count;
        displs[p] = offset;
        offset += (int)count;
    }

    MPI_Allreduce(&invalid_size, &global_error, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD); // Verifica se algum processo encontrou dimensões incompatíveis com os limites do MPI
    
    if(global_error){
        if(rank == 0){
            fprintf(stderr, "Dimensoes excedem os limites suportados pelo MPI.\n");
            free_simulation(&simulation);
        }

        free(sendcounts);
        free(displs);
        
        MPI_Finalize();
        return 1;
    }

    // TEMPORARIO PARA MOSTRAR A DISTRIBUIÇÃO PARA CONFERENCIA
    printf("Processo %d: linhas %d ate %d (%d linhas)\n", rank, start_row, start_row + local_rows - 1, local_rows);

    // Libera 
    free(sendcounts);
    free(displs);

    if(rank == 0)
        free_simulation(&simulation);
    
    MPI_Finalize();
    return 0;
}
