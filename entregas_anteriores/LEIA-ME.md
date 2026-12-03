# Entregas anteriores

Arquivos da entrega anterior do modelo CAD, feita no Creo Parametric. Estão aqui como evidência, do jeito que foram entregues, separados por tipo.

| Pasta | Conteúdo |
|---|---|
| `modelo_creo/` | Montagem do Creo Parametric (665 modelos, com as versões `.1`, `.2`... que o Creo salva). A montagem principal é `maquina.asm` (versão mais recente: `maquina.asm.7`), com os componentes `piso.prt`, `bm_assembly.asm` (dobradeira manual), `may_dot_cnc_25mm.asm` (puncionadeira CNC com unidade hidráulica), `amada_100-3_bending_machine.asm` (prensa dobradeira Amada) e `manikin_0001.asm` (manequim do operador). Os demais arquivos são as peças e submontagens dessas máquinas. |
| `step/` | `BM_Assembly.STEP` (dobradeira manual) e os STEP da prensa Amada e da puncionadeira CNC, compactados em `.stp.zip` porque passam de 25 MB, o limite de envio pelo navegador no GitHub. Os arquivos `.xli`, `.xlo`, `.log` e `.xml` são os relatórios de importação/exportação gerados pelo Inventor e pelo Creo. |
| `desenhos_pdf/` | Desenhos A3 da dobradeira manual exportados do SolidWorks: montagem geral (`BM_Assembly.pdf`), peças fixas, conjunto móvel, conjunto angular móvel e a peça BM-10. |
| `imagens/` | Renderizações da dobradeira manual (`bending_machine.*.png`), da prensa Amada e da puncionadeira CNC. |
| `dwg/` | `Final.DWG` e uma prévia em PNG. |

## Sobre o Final.DWG

O `Final.DWG` foi entregue antes como a planta da fábrica, mas não é. É um plano de corte de chapa: as peças planas da dobradeira manual distribuídas em uma chapa de 1000 × 381,86 mm, com quatro cotas (1000, 381,86 e dois furos oblongos com entre-centros de 65). A prévia está em `dwg/Final_DWG_previa.png`.

A planta do layout da linha EOX, com cotas, está em `resultados/planta_2d/eox_planta_2d.pdf`.

## Como abrir

- Montagem do Creo: abrir `modelo_creo/maquina.asm` no Creo Parametric com a pasta `modelo_creo/` como diretório de trabalho (todas as peças precisam estar na mesma pasta).
- STEP: descompactar os `.stp.zip` e abrir em qualquer CAD (Creo, SolidWorks, Inventor, FreeCAD).
