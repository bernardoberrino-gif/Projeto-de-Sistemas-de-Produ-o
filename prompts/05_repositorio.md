# Prompt 05: organização do repositório e das entregas anteriores

Anexar: o repositório inteiro em zip (ou o acesso ao GitHub) e, se houver, o zip das entregas anteriores.

```text
Organize o repositório do projeto da linha de elevadores EOX para entrega ao professor. Ele pediu: incluir no mesmo repositório as evidências das entregas anteriores e incluir os arquivos gerados pelo CAD e pela simulação (html, step etc.).

1. Rode os três scripts na ordem (eox_simulacao.py, eox_cad.py, eox_planta_pdf.py) e grave as saídas em resultados/simulacao/, resultados/cad/ e resultados/planta_2d/. Confira as contagens de V&V no console.
2. Entregas anteriores: descompacte o zip numa pasta temporária, inspecione o conteúdo (abra PDFs, imagens e desenhos; converta o DWG para uma prévia PNG) e copie para entregas_anteriores/ separado por tipo (modelo do CAD nativo, STEP, desenhos PDF, imagens, DWG). Mantenha juntas as peças e montagens do CAD nativo, porque a montagem depende delas. Corrija a codificação dos nomes de arquivo com acentos. Arquivos acima de 25 MB: compacte em .zip (limite do envio pelo navegador no GitHub).
3. Escreva entregas_anteriores/LEIA-ME.md com o inventário: o que é cada pasta, qual é a montagem principal e seus componentes, como abrir, e o que é de fato cada desenho (descreva pelo conteúdo que você viu, não pelo nome do arquivo).
4. Reescreva o README.md: descrição do projeto, participantes, tabela da estrutura do repositório, como rodar (pip para a simulação, conda para o CAD), resumo dos resultados com os números atuais do JSON de resultados, explicação da comparação pareada e da planta 2D, e uma lista de pendências.
5. Inclua requirements.txt, environment.yml (conda-forge, pythonocc-core 7.8.1) e .gitignore.
6. Faça commit numa branch nova com uma mensagem que liste as mudanças, e me entregue o repositório em zip (ou faça push, se tiver acesso).

Escrita: português do Brasil, sem tom publicitário, frases diretas, números em vez de adjetivos.

CRITÉRIOS DE ACEITE
Nenhum arquivo acima de 25 MB; nenhum dado inventado; README sem números que não estejam nos resultados gerados; lista do que ficou pendente no fim.
```
