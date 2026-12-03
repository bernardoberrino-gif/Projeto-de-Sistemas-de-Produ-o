# Prompt 02: comparação dos cenários por diferenças pareadas

Anexar: `eox_simulacao.py`.

```text
No eox_simulacao.py anexo, os cenários são comparados só pelo intervalo de confiança de cada um. Quero comparar por diferenças pareadas. Altere o script, rode e me mostre os resultados.

1. Números aleatórios comuns: troque o gerador único por réplica por fluxos independentes criados a partir da seed com numpy SeedSequence(seed).spawn: um fluxo para as chegadas, um para cada estação, um para o tempo até a falha e um para o reparo do BEOX-05. Assim a k-ésima operação de um posto recebe o mesmo tempo sorteado em todos os cenários. Explique isso num comentário no código.
2. Rode os 4 cenários nas mesmas 30 réplicas (seeds 42 a 71), no modo normal e no modo saturado.
3. Comparações: C2 − C1 (TO-BE − AS-IS), C3 − C2 (demanda +20% − TO-BE), C4 − C2 (TO-BE −1 operador − TO-BE).
4. Indicadores: capacidade (modo saturado), throughput, lead time do elevador, WIP médio, % de dias com ≥ 10 elevadores, utilização do BEOX-05.
5. Para cada comparação e indicador: d_i = A_i − B_i, média, DP, IC = d̄ ± t(1 − α'/2; n−1)·s_d/√n com α' = 0,05/3 (Bonferroni, confiança conjunta ≥ 95%). Calcule também o IC de Welch tratando A e B como independentes, a correlação entre A e B, a redução de variância 1 − Var(d)/[Var(A)+Var(B)], quantas réplicas tiveram A > B e A < B, e uma conclusão textual (A maior, A menor, não significativa, idênticos).
6. Implemente o quantil da t de Student sem scipy (integração numérica da densidade e bisseção) e use a mesma função no IC de 5 réplicas que já existe.
7. No HTML, crie a seção "Comparação pareada" (com link no menu): explicação curta do método; seletor de indicador; gráfico com os pontos de cada réplica, o IC pareado e o IC independente para cada comparação, com linha vertical no zero; tabela completa; parágrafo de leitura gerado a partir dos números. Marque com um símbolo as diferenças que só o pareamento detecta.
8. Revise os textos fixos do HTML que citam valores de uma seed específica: com os novos fluxos aleatórios os números de cada seed mudam. Textos com números devem ser montados a partir dos dados.
9. Grave também eox_simulacao_resultados.json com os resultados numéricos (sem o log da animação).

CRITÉRIOS DE ACEITE
- As 17 verificações estruturais continuam OK.
- Função t conferida contra valores tabelados (t 0,975;4 = 2,776; t 0,975;29 = 2,045).
- Mostre a tabela das três comparações para capacidade e lead time, com o IC pareado e o IC independente lado a lado.
```
