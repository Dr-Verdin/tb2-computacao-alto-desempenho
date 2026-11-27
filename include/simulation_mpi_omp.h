#ifndef SIMULATION_MPI_OMP_H
#define SIMULATION_MPI_OMP_H

#include "simulation.h"

// Contém os dados das linhas que pertencem ao processo, incluindo as duas
// linhas de halo
typedef struct LocalSimulation {
    int start_row;  // Primeira linha global pertencente ao processo
    int local_rows; // Quantidade de linhas pertencente ao processo
    int C;          // Número de colunas

    Cell *cells; // Informações de cada célula das linhas locais (cobertura e
                 // umidade)
    int *estado_atual;   // Estados atuais das células (com halo)
    int *proximo_estado; // Próximos estado das células (com halo)
    int *tempo_atual;    // Tempos de queima atuais das células (com halo)
    int *proximo_tempo;  // Próximos tempos de queima das células (com halo)
    int *ativacao;       // Passos de ativação das zonas
} LocalSimulation;

// Contém as estatísticas calculadas localmente em cada processo
typedef struct LocalResult {
    long long novas_ignicoes;   // Número de novas ignições no passo atual
    long long nao_combustiveis; // Número de células não combustíveis
    long long intactas;         // Número de células intactas
    long long em_chamas;        // Número de células em chamas
    long long queimadas;        // Número de células queimadas
    long long contencao;        // Número de células em contenção
} LocalResult;

// Estrutura para armazenar os resultados globais da execução
typedef struct {
    long long total_novas_ignicoes;
    long long pico_passo;
    long long pico_quantidade;
    long long passos_executados;

    LocalResult resultado_final;
} GlobalSimulationResult;

// Renan: essa função executa um passo completo da simulação local, usaria OMP
// para paralelizar o trabalho entre as threads Essa função não faz nenhuma
// comunicação MPI atauliza somente as linhas próprias (nunca halos; halos são
// para consulta ao calcular a propagação do fogo)
void simulate_local_step(LocalSimulation *local, const Config *config,
                         int passo, LocalResult *result);

// Responsável pela alocação de memória local de cada processo
int allocate_local_simulation(LocalSimulation *local, int start_row,
                              int local_row, int C);

// Responsável pela liberação de memória local de cada processo
void free_local_simulation(LocalSimulation *local);

#endif // SIMULATION_MPI_OMP_H