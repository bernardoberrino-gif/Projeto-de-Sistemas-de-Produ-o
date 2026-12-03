# Projeto de Sistemas de Produção: linha de montagem de elevadores EOX

Simulação de eventos discretos (DES) e modelo CAD dos layouts AS-IS e TO-BE da linha de montagem de elevadores EOX, com as linhas 6N (kit poço), 7C (kit painéis/SFM) e 7D (kit teto/plataforma). Um elevador fica pronto quando os três kits estão concluídos.

## 👥 Participantes do grupo

- Bernardo Berrino
- Mariana Wandscheer
- Marina Heineck
- Gabriela Heineck

## Estrutura do repositório

| Caminho | Conteúdo |
|---|---|
| `eox_simulacao.py` | Modelo DES em simpy, 4 cenários, KPIs, comparação pareada e V&V. Gera o HTML interativo. |
| `eox_cad.py` | Modelo CAD 3D B-Rep (pythonOCC) dos layouts, dimensionado a partir da simulação. Gera STEP, imagens e relatório de V&V. |
| `eox_planta_pdf.py` | Planta baixa 2D cotada em PDF (A1, escala 1:100), projetada do mesmo modelo B-Rep. |
| `resultados/simulacao/` | `eox_simulacao.html` (abrir no navegador) e `eox_simulacao_resultados.json` |
| `resultados/cad/` | `eox_layout_asis.step`, `eox_layout_tobe.step`, vistas PNG, `eox_cad_relatorio.html`, `eox_cad_vv.json` |
| `resultados/planta_2d/` | `eox_planta_2d.pdf` (folha 1 AS-IS, folha 2 TO-BE) e prévias PNG |
| `prompts/` | Prompts padrão usados para gerar cada entrega (simulação, comparação pareada, CAD, planta 2D, repositório) |
| `entregas_anteriores/` | Entrega anterior do modelo CAD no Creo (montagem, STEP, desenhos PDF, imagens e o `Final.DWG`). Inventário em `entregas_anteriores/LEIA-ME.md`. |

Todos os arquivos em `resultados/` são gerados pelos scripts. Para atualizar, rode os scripts de novo.

## Como rodar

Só a simulação:

```bash
pip install -r requirements.txt
python eox_simulacao.py
```

Simulação, CAD e planta 2D (o CAD precisa do pythonOCC, disponível pelo conda):

```bash
conda env create -f environment.yml
conda activate eox
python eox_simulacao.py
python eox_cad.py            # em servidor sem tela: xvfb-run -a python eox_cad.py
python eox_planta_pdf.py
```

Tempo aproximado: 15 s para a simulação, 30 s para o CAD e 5 s para a planta.

## Comparação dos cenários por diferenças pareadas

A comparação entre cenários deixou de ser feita pela sobreposição dos intervalos de confiança de cada cenário. Agora cada réplica roda os quatro cenários com a mesma seed e com números aleatórios comuns: a simulação usa um fluxo de números aleatórios para as chegadas, um para cada estação e dois para falha e reparo do BEOX-05. Assim a k-ésima operação de um posto recebe o mesmo tempo sorteado em todos os cenários. Para cada uma das 30 réplicas (seeds 42 a 71) calcula-se a diferença entre os cenários, e o intervalo é feito sobre essas diferenças. Como são três comparações, cada intervalo usa 98,3% de confiança (Bonferroni), o que dá confiança conjunta de pelo menos 95%.

Resultados principais (média das diferenças e intervalo pareado):

| Comparação | Capacidade (elev./dia) | Lead time do elevador (min) |
|---|---|---|
| C2 TO-BE − C1 AS-IS | +1,03 [+0,87; +1,19] | −241 [−310; −172] |
| C3 Demanda +20% − C2 TO-BE | −0,01 [−0,01; 0,00], não significativa | +561 [+522; +600] |
| C4 TO-BE −1 operador − C2 TO-BE | +0,01 [0,00; +0,02], não significativa | +1,9 [+1,4; +2,3] |

O TO-BE teve capacidade maior que o AS-IS nas 30 réplicas. No C4, o aumento de 1,9 min no lead time só é detectado com o pareamento: tratando os cenários como amostras independentes, o intervalo seria [−3,2; +6,9] e incluiria o zero. A tabela completa, com throughput, WIP, nível de serviço e utilização do BEOX-05, está na seção "Comparação pareada" do HTML.

Com a troca para fluxos de números aleatórios separados, os valores de cada seed mudaram em relação à versão anterior. As médias continuam as mesmas dentro da variação amostral: o throughput do AS-IS em 40 réplicas ficou em 9,60 elevadores/dia, e as 17 verificações de V&V da simulação e as 44 do CAD continuam aprovadas.

## Planta 2D cotada

`resultados/planta_2d/eox_planta_2d.pdf` tem duas folhas A1 em escala 1:100, uma por cenário. As linhas dos equipamentos, paredes, colunas e posições de palete são a projeção superior do modelo B-Rep com remoção de linhas ocultas, a mesma geometria dos arquivos STEP. A folha traz cotas gerais do galpão, eixos das colunas (passo de 8000 mm), larguras das baias e corredores, cotas em cadeia da posição de cada posto ao longo da baia e da posição transversal, quadro de equipamentos com dimensões e coordenadas do centro, legenda e carimbo.

As dimensões do galpão, dos corredores, dos postos e das máquinas estão concentradas na seção 1 do `eox_cad.py` (`GALPAO_X`, `GALPAO_Y`, `BAIAS`, `CORREDORES`, `POSTO_DIM`, `CELULAS`). Mudando esses valores, o modelo 3D, os STEP e a planta PDF são regenerados com as novas medidas.

## Sobre o DWG entregue antes

O `Final.DWG` da entrega anterior não é a planta da fábrica. É o plano de corte das peças planas da dobradeira manual em uma chapa de 1000 × 381,86 mm (prévia em `entregas_anteriores/dwg/Final_DWG_previa.png`). A planta do layout da linha EOX é a `resultados/planta_2d/eox_planta_2d.pdf`.

## Pendências

- Confirmar se as dimensões usadas no CAD correspondem à planta real da fábrica.
