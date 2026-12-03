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
