#include "../include/simulation_mpi_omp.h"
#include <omp.h>
#include <stdlib.h>
#include <string.h>

/* Implementação paralela do núcleo da simulação.
 * Contém funções para calcular ignição, atualizar uma célula,
 * ativar zonas de contenção, calcular o próximo estado global
 * e executar o laço principal sequencial.
 */

/* Calcula o potencial de ignição da célula (linha,coluna).
 * Retorna o valor inteiro do potencial conforme a especificação.
 */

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