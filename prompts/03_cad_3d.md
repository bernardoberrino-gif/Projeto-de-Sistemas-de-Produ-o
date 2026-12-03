# Prompt 03: modelo CAD 3D dos layouts AS-IS e TO-BE

Anexar: `eox_simulacao.py`.

```text
Escreva eox_cad.py: modelo CAD 3D em sólidos B-Rep (pythonOCC 7.8.1 / OpenCASCADE) dos layouts AS-IS (C1) e TO-BE (C2) da linha EOX, integrado à simulação do eox_simulacao.py anexo. Unidades em mm. Rode, confira a V&V e me entregue o script, os STEP, as imagens e o relatório.

INTEGRAÇÃO COM A SIMULAÇÃO (fonte única de verdade)
O CAD importa eox_simulacao e roda o modelo (seed 42) de cada cenário. Da simulação vêm: lista de estações, linha de cada uma e tempo médio (rótulos); nº de operadores da 6N, BEOX-04 em série ou paralelo e presença de quebras (que decide se há armário de manutenção preventiva); fila máxima de cada estação (nº de posições de palete no buffer, mínimo 2); máximo de kits aguardando consolidação (tamanho da área de kits, mínimo 4); utilização de cada estação (cor do andon: verde < 85%, amarelo < 95%, vermelho ≥ 95%); estado do sistema no instante de WIP máximo, lido do log de eventos (onde cada kit e cada operador aparecem no modelo). O grafo de fluxo do CAD é escrito no próprio script e depois conferido contra as precedências observadas no log.

GALPÃO E LAYOUT (parâmetros concentrados no início do script)
- Galpão 64.000 × 42.000; paredes de 5.000 (oeste, com portas de recebimento alinhadas às baias, e norte); colunas HEB 300 de 7.000 de altura, passo 8.000.
- Baias em y: 7D de 2.000 a 13.000; 7C de 16.500 a 25.500; 6N de 29.000 a 40.000. Corredores de empilhadeira de 13.000 a 16.500 e de 25.500 a 29.000 (livres, largura mínima 3.000), com faixas amarelas.
- Recebimento de cada linha centrado em x = 2.500. Áreas de kits a partir de x = 39.000; nenhuma estação passa de x = 38.500. Zona de consolidação e expedição de x = 53.000 a 62.500, com uma cabine de elevador de referência.
- Palete PBR 1.200 × 1.000 × 144 com entradas de garfo; passo das posições de palete 1.500 × 1.300; buffers com até 3 linhas; áreas de kits com 5 linhas.
- Postos manuais (comprimento × profundidade): BEOX-01 3.600 × 1.600; BEOX-02 3.000 × 1.500; BEOX-03 3.000 × 1.500; BEOX-04 3.600 × 1.800; BEOX-05 3.200 × 1.800; BEOX-07 3.400 × 1.800; BEOX-08 3.000 × 1.600. Bancada de 900 de altura com pés e travessas, painel de ferramentas, gabarito e andon de três luzes.
- Células automáticas (comprimento × profundidade × altura): MAQ-7C = puncionadeira SG1530 4.200 × 3.000 × 2.300, dobradeira de painéis EBe 3.200 × 2.600 × 2.500, prensa dobradeira LVD 3.600 × 1.900 × 2.800 (quadro em C); MAQ-7D = dobradeira Salvagnini 4.600 × 3.200 × 2.700, clinching TOX 2.200 × 2.000 × 2.900. Transportador de roletes de 900 entre máquinas; IHM em pedestal.
- Motor de layout: posição em x por nível do grafo (blocos buffer + posto, com folga de 1.000 entre blocos e 600 entre buffer e posto); ramos paralelos deslocados 2.500 em y. Rotas ortogonais entre nós, desenhadas como setas no piso na cor da linha.
- Operadores como bonecos (pernas, tronco com braços, cabeça, capacete), braços estendidos se o posto está ativo; pool da 6N com os livres num ponto de espera.
- Componentes repetidos como instâncias localizadas da mesma B-Rep (biblioteca com cache), usando booleanas (união, subtração) e fillets.

VERIFICAÇÃO E VALIDAÇÃO DO CAD (por cenário)
Geometria: BRepCheck sem erros; sólidos fechados com volume positivo; interferência entre conjuntos ≤ 1 cm³; tudo dentro do galpão; corredores livres; equipamentos de cada linha dentro da sua baia; alcance das mãos do operador ativo ao tampo entre 1 e 150 mm (BRepExtrema).
Lógica: mesmo conjunto de estações da DES; grafo do CAD = precedências do log; BEOX-04 em paralelo (TO-BE) ou em série (AS-IS); BEOX-07 ∥ BEOX-08 após a máquina 7D; operadores por linha = recursos da DES; máquinas sem operador; armário de manutenção ↔ ausência de quebras.
Fluxo: posições de buffer ≥ fila máxima; área de kits ≥ máximo de kits aguardando; no snapshot, obras no CAD = WIP da DES e paletes em fila = kits em fila; linhas terminam antes da área de kits; transporte a 1 m/s ≤ 5% do takt (hipótese da DES); cor do andon = classe de utilização.
Exportação: STEP escrito, relido e com o mesmo número de sólidos.

SAÍDAS (pasta resultados/cad/)
- eox_layout_asis.step e eox_layout_tobe.step (STEP AP214 com nome e cor de cada peça);
- PNG renderizados offscreen: isométrica, planta, linha 6N, linha 7C e detalhe do posto BEOX-05 de cada cenário; comparativos AS-IS × TO-BE; biblioteca de componentes;
- eox_cad_vv.json e eox_cad_relatorio.html com a V&V e as imagens embutidas.
Opção --sem-imagens para servidor sem OpenGL (ou rodar com xvfb-run).

CRITÉRIOS DE ACEITE
Todas as verificações OK (mostre a contagem), STEP relidos sem perda de sólidos, e mostre a imagem da planta do TO-BE.
```
