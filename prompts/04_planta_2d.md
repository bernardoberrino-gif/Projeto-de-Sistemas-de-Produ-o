# Prompt 04: planta 2D cotada em PDF

Anexar: `eox_simulacao.py` e `eox_cad.py`.

```text
Escreva eox_planta_pdf.py, que gera a planta baixa 2D cotada, em PDF vetorial, dos layouts AS-IS e TO-BE da linha EOX. Não redesenhe o layout à mão: use o mesmo modelo B-Rep do eox_cad.py anexo (que lê o eox_simulacao.py), para que a planta bata com os arquivos STEP. Rode e me mostre as duas folhas.

GEOMETRIA
- Para cada cenário, monte a cena com cad.montar_cena e projete a vista superior com remoção de linhas ocultas (HLRBRep_Algo do OpenCASCADE, projetor olhando de cima). Use arestas visíveis vivas, silhuetas e arestas de concordância. Discretize as curvas.
- Grupos de traço: estrutura (paredes, colunas) em traço grosso preto; bancadas, máquinas, armário e cabine em traço médio preto; posições de palete em traço fino ocre; matéria-prima em cinza. Não desenhe operadores nem kits (são estado da simulação, não layout); marque só a posição de trabalho do operador com um círculo tracejado.
- Zonas das baias em cores claras, corredores tracejados com a largura escrita, zona de consolidação, setas de fluxo de materiais na cor de cada linha, eixos das colunas em traço-ponto com círculos numerados.

FOLHA
- A1 paisagem (841 × 594 mm), escala 1:100 exata, margem esquerda de 25 mm e demais de 10 mm. Uma folha por cenário num único PDF, mais uma prévia PNG de cada.
- Espessuras de linha conforme NBR 8403 (0,5 / 0,35 / 0,18 mm) e texto de cota com 2,5 mm.

COTAS (NBR 10126: em mm, sem separador de milhar, traço oblíquo nas extremidades, texto acima da linha)
- Externas: comprimento e largura totais do galpão; cadeia dos eixos de colunas; cadeia em x com início da zona de piso, área de kits, fim do corredor e limites da zona de consolidação; cadeia em y com as faixas das baias e dos corredores; cadeia das colunas na lateral.
- Internas, por baia: cadeia em x com as bordas de cada posto, máquina e área de kits a partir da parede oeste; cadeia em y com as bordas dos equipamentos e da baia, à direita do último posto.
- Em segmentos curtos, desloque o texto para não sobrepor.

INFORMAÇÕES DA FOLHA
- Rótulo de cada posto com código e dimensões; nome de cada máquina das células com dimensões; nome das linhas, recebimentos e áreas de kits com nº de posições.
- Coluna à direita com legenda, quadro de equipamentos e áreas (código, descrição, C × L × A, coordenadas X e Y do centro em relação ao canto sudoeste), notas e carimbo (projeto, desenho, grupo, escala, unidade, data, folha).
- Notas: cotas em mm; desenho gerado do modelo B-Rep; dimensões vêm da seção 1 do eox_cad.py e devem ser conferidas com a planta real; nº de posições de buffer vem da fila máxima simulada.
- Escala gráfica e indicação de norte de projeto.
- Saída em resultados/planta_2d/eox_planta_2d.pdf.

CRITÉRIOS DE ACEITE
Converta as páginas em imagem, confira visualmente e corrija sobreposições de texto e cotas antes de entregar. Mostre as duas folhas e um recorte ampliado de uma região com cotas.
```
