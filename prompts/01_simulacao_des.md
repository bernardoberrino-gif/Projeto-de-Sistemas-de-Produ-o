# Prompt 01: simulação DES da linha EOX

Anexar: nada.

```text
Escreva um script Python único, eox_simulacao.py, com uma simulação de eventos discretos (simpy + numpy) da linha de montagem de elevadores EOX. Rode o script, confira as verificações de V&V e me entregue o script e o HTML gerado. Textos, rótulos e números no formato brasileiro (vírgula decimal).

SISTEMA
- Três linhas produzem os kits de cada obra (elevador): 6N (kit poço), 7C (kit painéis/SFM) e 7D (kit teto/plataforma). A obra chega e dispara os três kits ao mesmo tempo; o elevador só fica pronto quando os três terminam.
- Linha 6N: postos manuais BEOX-01, BEOX-02, BEOX-03 e BEOX-04. Os operadores da 6N formam um pool compartilhado: o kit ocupa o posto e precisa de um operador livre para começar.
- Linha 7C: máquina automática MAQ-7C (células SG1530 + EBe + LVD), depois o posto manual BEOX-05.
- Linha 7D: máquina automática MAQ-7D (Salvagnini + TOX); depois o kit se divide entre BEOX-07 e BEOX-08, em paralelo, e fica pronto quando os dois terminam.
- Cada posto e cada máquina atende um kit por vez, FIFO, fila ilimitada. Máquinas não usam operador do pool.

TEMPOS DE PROCESSO (min). "Ocorrência" = Bernoulli(p) × Exponencial(média), somada à parcela base.
- BEOX-01: Lognormal(média 40,5; DP 12,0) + 24%·Exp(5,0)
- BEOX-02: Lognormal(19,9; 8,2) + 11%·Exp(1,9)
- BEOX-03: Lognormal(18,0; 4,5) + 17%·Exp(5,2)
- BEOX-04: Lognormal(33,7; 23,8) + 36%·Exp(8,0). A duração de 8 min da parada adicional é premissa (o dado original só dá a probabilidade); deixe como constante editável.
- MAQ-7C: Lognormal(8,0; 2,0)
- BEOX-05: Gamma(média 40,7; DP 9,0) + Exp(3,9) em toda operação + setup fixo de 0,2
- MAQ-7D: Lognormal(17,0; 3,5)
- BEOX-07: Normal(40,2; 5,5) truncada em zero + 24%·Exp(3,8)
- BEOX-08: Lognormal(26,6; 5,0) + 1%·Exp(0,5)
Parametrize a Lognormal pela média e DP (mu, sigma derivados). Escreva no código a justificativa de cada distribuição pelo coeficiente de variação (Lognormal para tarefas manuais assimétricas, Normal para CV baixo e simétrico, Gamma para posto com muitas subetapas em série).
- Quebras do BEOX-05 (só no AS-IS): durante a operação, sorteia o tempo até a falha ~ Exp(MTBF = 387 min); se a falha vem antes do fim, soma um reparo ~ Exp(MTTR = 44,35 min) e repete para o tempo restante. A utilização do BEOX-05 inclui o reparo.

PARÂMETROS
- Jornada de 480 min/dia em tempo contínuo de trabalho. Takt base 48 min (meta 10 elevadores/dia).
- Chegadas: uma obra a cada takt × U(0,95; 1,05).
- 3 dias de aquecimento (descartados) + 18 dias de medição.
- Modo saturado para medir capacidade: chegadas a cada 0,75 × takt.
- Seed principal 42; réplicas 42 a 46 para o IC de 5 réplicas; seeds 42 a 81 para o estudo de convergência.

CENÁRIOS
- C1 AS-IS: 3 operadores na 6N; BEOX-04 no fim da sequência (01→02→03→04); BEOX-05 com quebras.
- C2 TO-BE: 4 operadores na 6N; BEOX-04 sai do takt e começa junto com o BEOX-01 (ramo paralelo; o kit 6N fica pronto quando os dois ramos terminam); manutenção preventiva elimina as quebras.
- C3 Demanda +20%: layout TO-BE com 12 elevadores/dia (takt 40 min).
- C4 TO-BE −1 operador: TO-BE com 3 operadores na 6N.

KPIs (na janela de medição)
Throughput médio (elevadores completos/dia), produção diária, capacidade (modo saturado, média das 5 seeds), nível de serviço (% de dias com ≥ 10 e com ≥ demanda do cenário), lead time médio dos kits 6N/7C/7D e do elevador, WIP médio e máximo, utilização de cada estação e do pool de operadores, fila média e máxima por estação, gargalo por utilização e por fila, nº de quebras do BEOX-05.

VERIFICAÇÃO E VALIDAÇÃO (tudo calculado e mostrado no HTML com OK/Falha)
1. Estrutural: convergência do throughput do AS-IS em 40 réplicas (média ≈ 9,6, |erro| ≤ 0,15); seed 42 dentro da faixa de 95% das réplicas; capacidade do TO-BE ≈ 10,6 ± 0,3; conservação de fluxo (chegadas = concluídos + WIP final) por cenário; consistência temporal do log (fila ≤ início ≤ fim e precedência); nenhum posto com duas operações simultâneas; pool 6N nunca acima do número de operadores; zero quebras em C2, C3 e C4; reprodutibilidade (mesma seed rodada 2 vezes dá a mesma produção diária).
2. Analítica: para o BEOX-05, U teórica = tempo de ciclo / (takt × disponibilidade), com A = MTBF/(MTBF+MTTR); comparar com a simulada (tolerância 3 p.p.) e a capacidade teórica 480·A/tempo de ciclo com a simulada (tolerância 3%). Lei de Little (WIP médio vs. λ·W), indicando os cenários não estacionários.
3. Distribuições: 20.000 amostras de cada gerador comparadas com a distribuição paramétrica (média, DP, teste KS α = 5%, histograma vs. densidade teórica obtida por convolução numérica da parcela base com a ocorrência).
4. IC 95% do throughput por cenário com as 5 seeds (t de Student).

SAÍDA
Um HTML autocontido (eox_simulacao.html), com os dados embutidos em JSON e gráficos Plotly via CDN, contendo:
- layout fabril animado em Canvas 2D que reproduz o log de eventos da seed 42 (kits como caixinhas coloridas por linha, operadores, barra de progresso no posto, aviso de reparo no BEOX-05; play, reset, pular aquecimento, seletor de cenário, velocidade e barra de tempo);
- tabela comparativa de KPIs com o melhor valor destacado e um parágrafo de leitura gerado a partir dos números;
- gráficos: throughput acumulado com a meta, produção diária, WIP no tempo, fila do BEOX-05 no tempo, utilização por estação, fila média por estação;
- seções de V&V e de premissas.
Sem caminhos absolutos no código.

CRITÉRIOS DE ACEITE
Rode o script e mostre: KPIs principais de cada cenário no console, 17/17 verificações estruturais OK, KS aprovado nas 9 distribuições, e o tamanho do HTML gerado.
```
