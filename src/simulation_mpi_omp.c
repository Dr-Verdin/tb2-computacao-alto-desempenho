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

// Renan: Verficar se precisa de ajuste
// Calcula o potencial de ignição da célula (linha,coluna). Retorna o valor
// inteiro do potencial conforme a especificação.
static int calculate_ignition(LocalSimulation *local, const Config *config,
                              int linha_local, int coluna) {
    int C = local->C;
    int S = 0;

    // Percorre os 8 vizinhos de Moore.
    for (int dl = -1; dl < 2; dl++) {
        for (int dc = -1; dc < 2; dc++) {
            // Ignora a própria célula.
            if (dl == 0 && dc == 0)
                continue;

            int viz_linha = linha_local + dl;
            int viz_coluna = coluna + dc;

            // Ignora vizinhos fora dos limites das colunas.
            if (viz_linha < 0 || viz_linha > local->local_rows + 1 ||
                viz_coluna < 0 || viz_coluna >= C)
                continue;

            // Os halos permitem acessar a linha anterior e posterior.
            int idx_viz = viz_linha * C + viz_coluna;

            // Somente vizinhos em chamas contribuem.
            if (local->estado_atual[idx_viz] != ESTADO_CHAMAS)
                continue;

            // Direção da propagação.
            int prop_linha = -dl;
            int prop_coluna = -dc;

            // Peso básico: 10 ortogonal, 7 diagonal.
            int peso_basico;
            if (abs(prop_linha) + abs(prop_coluna) == 1)
                peso_basico = 10;
            else
                peso_basico = 7;

            // Alinhamento com o vento.
            int A = prop_linha * config->vento_linha +
                    prop_coluna * config->vento_coluna;

            // Peso final influenciado pelo vento.
            int peso = peso_basico + config->intensidade * A;

            if (peso < 1)
                peso = 1;

            S += peso;
        }
    }

    // Índice da célula nos vetores sem halo.
    int idx_local = (linha_local - 1) * C + coluna;

    // Características da célula que pode pegar fogo.
    int cobertura = local->cells[idx_local].cobertura;
    int umidade = local->cells[idx_local].umidade;

    // Fator de combustível.
    int fator;
    if (cobertura == COBERTURA_VEGETACAO)
        fator = 8;
    else if (cobertura == COBERTURA_FLORESTA)
        fator = 12;
    else
        fator = 0;

    // Potencial de ignição.
    int potencial = (S * fator * (100 - umidade)) / 100;

    return potencial;
}

// Renan: verificar se precisa de ajuste
// Atualiza `proximo_estado` e `proximo_tempo` para a célula. Não altera os
// arrays atuais; escreve apenas nos arrays de próximo
static void update_cell(LocalSimulation *local, const Config *config,
                        int linha_local, int coluna) {
    int C = local->C;

    // Índice nos vetores com halo.
    int idx = linha_local * C + coluna;

    // Índice nos vetores sem halo.
    int idx_cell = (linha_local - 1) * C + coluna;

    // Não combustível.
    if (local->estado_atual[idx] == ESTADO_NAO_COMBUSTIVEL) {
        local->proximo_estado[idx] = ESTADO_NAO_COMBUSTIVEL;
        local->proximo_tempo[idx] = 0;

        return;
    }

    // Intacta.
    if (local->estado_atual[idx] == ESTADO_INTACTA) {
        int potencial = calculate_ignition(local, config, linha_local, coluna);

        if (potencial >= config->limiar) {
            local->proximo_estado[idx] = ESTADO_CHAMAS;

            if (local->cells[idx_cell].cobertura == COBERTURA_VEGETACAO)
                local->proximo_tempo[idx] = 2;
            else
                local->proximo_tempo[idx] = 4;
        } else {
            local->proximo_estado[idx] = ESTADO_INTACTA;
            local->proximo_tempo[idx] = 0;
        }

        return;
    }

    // Em chamas.
    if (local->estado_atual[idx] == ESTADO_CHAMAS) {
        local->proximo_tempo[idx] = local->tempo_atual[idx] - 1;

        if (local->proximo_tempo[idx] == 0)
            local->proximo_estado[idx] = ESTADO_QUEIMADA;
        else
            local->proximo_estado[idx] = ESTADO_CHAMAS;

        return;
    }

    // Queimada.
    if (local->estado_atual[idx] == ESTADO_QUEIMADA) {
        local->proximo_estado[idx] = ESTADO_QUEIMADA;
        local->proximo_tempo[idx] = 0;

        return;
    }

    // Contenção.
    if (local->estado_atual[idx] == ESTADO_CONTENCAO) {
        local->proximo_estado[idx] = ESTADO_CONTENCAO;
        local->proximo_tempo[idx] = 0;

        return;
    }
}

// Renan: paralelizar
// Ativa todas as zonas cuja ativação == passo. Células intactas tornam-se
// contenção; zonas não apagam fogo.
static void activate_zones(LocalSimulation *local, int passo) {
    int C = local->C;

    // Percorre somente as linhas pertencentes ao processo.
    #pragma omp parallel for schedule(static)
    for (int linha_local = 1; linha_local <= local->local_rows; linha_local++) {
        for (int coluna = 0; coluna < C; coluna++) {
            int idx_state = linha_local * C + coluna;
            int idx_ativacao = (linha_local - 1) * C + coluna;

            if (local->ativacao[idx_ativacao] == passo &&
                local->estado_atual[idx_state] == ESTADO_INTACTA) {
                local->estado_atual[idx_state] = ESTADO_CONTENCAO;
            }
        }
    }
}

// Renan: paralelizar
// Calcula o próximo estado para todas as células e atualiza os contadores em
// `result` relativos ao próximo passo. Retorna um long long com o número de
// novas ignições (intacta -> chamas).
static long long calculate_next_state(LocalSimulation *local,
                                      const Config *config,
                                      LocalResult *result) {
    int C = local->C;

    // Var. pra usar no reduction
    long long nv_ig = 0;
    long long n_com = 0;
    long long intac = 0;
    long long em_ch = 0;
    long long queim = 0;
    long long contn = 0;

    // Percorre somente as linhas pertencentes ao processo.
    #pragma omp parallel for schedule(static) \
    	reduction(+:nv_ig,n_com,intac,em_ch,queim,contn)
    for (int linha_local = 1; linha_local <= local->local_rows; linha_local++) {
        for (int coluna = 0; coluna < C; coluna++) {
            // Calcula o próximo estado
            update_cell(local, config, linha_local, coluna);

            int idx = linha_local * C + coluna;

            // Nova ignição: intacta -> chamas.
            if (local->estado_atual[idx] == ESTADO_INTACTA &&
                local->proximo_estado[idx] == ESTADO_CHAMAS) {
                nv_ig++;
            }

            // Conta o estado no próximo passo.
            switch (local->proximo_estado[idx]) {
            case ESTADO_NAO_COMBUSTIVEL:
                n_com++;
                break;

            case ESTADO_INTACTA:
                intac++;
                break;

            case ESTADO_CHAMAS:
                em_ch++;
                break;

            case ESTADO_QUEIMADA:
                queim++;
                break;

            case ESTADO_CONTENCAO:
                contn++;
                break;
            }
        }
    }

    result->novas_ignicoes = nv_ig;
    result->nao_combustiveis = n_com;
    result->intactas = intac;
    result->em_chamas = em_ch;
    result->queimadas = queim;
    result->contencao = contn;
    
    return nv_ig;
}

// Troca os ponteiros dos arrays atual <-> próximo (estado e tempo). Operação em
// tempo constante.
static void swap_arrays(LocalSimulation *local) {
    int *aux;

    aux = local->estado_atual;
    local->estado_atual = local->proximo_estado;
    local->proximo_estado = aux;

    aux = local->tempo_atual;
    local->tempo_atual = local->proximo_tempo;
    local->proximo_tempo = aux;
}

// Renan: paralelizar
// Laço principal paralelo. Ordem por passo: ativar zonas, calcular próximo
// estado, atualizar estatísticas, trocar buffers e verificar condição de
// parada.
void simulate_local_step(LocalSimulation *local, const Config *config,
                         int passo, LocalResult *result) {
    activate_zones(local, passo);
    calculate_next_state(local, config, result);
    swap_arrays(local);
}

// Responsável pela liberação de memória local de cada processo
void free_local_simulation(LocalSimulation *local) {
    // Libera memória
    free(local->cells);
    free(local->ativacao);
    free(local->estado_atual);
    free(local->proximo_estado);
    free(local->tempo_atual);
    free(local->proximo_tempo);

    memset(local, 0, sizeof(LocalSimulation));
}

// Responsável pela alocação de memória local de cada processo
int allocate_local_simulation(LocalSimulation *local, int start_row,
                              int local_row, int C) {
    // Inicializa os ponteiros
    local->cells = NULL;
    local->ativacao = NULL;
    local->estado_atual = NULL;
    local->proximo_estado = NULL;
    local->tempo_atual = NULL;
    local->proximo_tempo = NULL;

    // Registramos as informações do processo
    local->start_row = start_row;
    local->local_rows = local_row;
    local->C = C;

    // Alocação dos vetores
    size_t local_size = (size_t)local_row * C;
    size_t allocation_size =
        local_size > 0 ? local_size
                       : 1; // Evita erro quando tem processos com 0 linhas
    size_t halo_size = (size_t)(local_row + 2) * C;

    local->cells = malloc(allocation_size * sizeof(Cell));
    local->ativacao = malloc(allocation_size * sizeof(int));

    local->estado_atual = malloc(halo_size * sizeof(int));
    local->proximo_estado = malloc(halo_size * sizeof(int));

    local->tempo_atual = malloc(halo_size * sizeof(int));
    local->proximo_tempo = malloc(halo_size * sizeof(int));

    if (local->cells == NULL || local->ativacao == NULL ||
        local->estado_atual == NULL || local->proximo_estado == NULL ||
        local->tempo_atual == NULL || local->proximo_tempo == NULL) {
        free_local_simulation(local);

        return 1;
    }

    // Inicialização dos vetores
    memset(local->proximo_estado, 0, halo_size * sizeof(int));
    memset(local->proximo_tempo, 0, halo_size * sizeof(int));

    return 0;
}