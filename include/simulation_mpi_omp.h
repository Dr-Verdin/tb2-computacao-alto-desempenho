#ifndef SIMULATION_MPI_OMP_H
#define SIMULATION_MPI_OMP_H

#include "simulation.h"

// Contém os dados das linhas que pertencem ao processo, incluindo as duas linhas de halo
typedef struct LocalSimulation
{
    int start_row;      // Primeira linha global pertencente ao processo
    int local_rows;     // Quantidade de linhas pertencente ao processo
    int C;              // Número de colunas
    
    Cell *cells;            // Informações de cada célula das linhas locais (cobertura e umidade)
    int *current_state;     // Estados atuais das células (com halo)
    int *next_state;        // Próximos estado das células (com halo)
    int *current_time;      // Tempos de queima atuais das células (com halo)
    int *next_time;         // Próximos tempos de queima das células (com halo)
    int *activation;        // Passos de ativação das zonas
} LocalSimulation;

// Contém as estatísticas calculadas localmente em cada processo
typedef struct LocalResult
{
    long long new_ignitions;    // Número de novas ignições no passo atual
    long long non_combustible;  // Número de células não combustíveis
    long long intact;           // Número de células intactas
    long long burning;          // Número de células em chamas
    long long burned;           // Número de células queimadas
    long long containment;      // Número de células em contenção
} LocalResult;

// Renan: essa função executa um passo completo da simulação local, usaria OMP para paralelizar o trabalho entre as threads
// Essa função não faz nenhuma comunicação MPI
// atauliza somente as linhas próprias (nunca halos; halos são para consulta ao calcular a propagação do fogo)
void simulate_local_step(
    LocalSimulation *local,
    const Config *config,
    int step,
    LocalResult *result
);

// Responsável pela alocação de memória local de cada processo
int allocate_local_simulation(
    LocalSimulation *local, 
    int start_row, 
    int local_row, 
    int C
);

// Responsável pela liberação de memória local de cada processo
void free_local_simulation(
    LocalSimulation *local
);

#endif // SIMULATION_MPI_OMP_H