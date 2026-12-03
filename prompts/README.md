# Prompts padrão das entregas

Prompts usados para gerar cada entrega do projeto com um assistente de IA (Claude ou similar). Cada arquivo tem um prompt completo, pronto para copiar e colar, e diz quais arquivos precisam ser anexados junto.

| Arquivo | Entrega gerada | Anexar |
|---|---|---|
| `01_simulacao_des.md` | `eox_simulacao.py` e o HTML da simulação (4 cenários, KPIs, V&V) | nada |
| `02_comparacao_pareada.md` | Comparação dos cenários por diferenças pareadas | `eox_simulacao.py` |
| `03_cad_3d.md` | `eox_cad.py`, STEP, imagens e relatório de V&V do CAD | `eox_simulacao.py` |
| `04_planta_2d.md` | `eox_planta_pdf.py` e a planta baixa cotada em PDF | `eox_simulacao.py` e `eox_cad.py` |
| `05_repositorio.md` | Organização do repositório, README e inventário das entregas anteriores | o repositório inteiro (zip) |

A ordem importa: o CAD lê a simulação, e a planta lê o CAD. O prompt 02 altera o script gerado pelo 01.

Os números dos prompts (tempos, distribuições, dimensões) são os usados no modelo atual. Se algum dado mudar, por exemplo as dimensões reais do galpão, altere o número no prompt antes de usar.

Depois de cada geração, confira os critérios de aceite que estão no fim de cada prompt. O assistente deve rodar o código e mostrar o resultado das verificações, não só escrever o script.
