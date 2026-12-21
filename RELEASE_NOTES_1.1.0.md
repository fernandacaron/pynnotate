# Pynnotate 1.1.0

## Instalação

Na pasta descompactada, use um ambiente virtual com Python e Tk. A validação offline usou Python 3.12 e Biopython 1.89.

```bash
python -m pip install .
pynnotate --version
pynnotate-gui
```

Para testar o código-fonte, execute `python -m unittest discover -s tests`. Para iniciar diretamente, use `python -m pynnotate.pynnotate_graphic`. Edite o e-mail, os acessos e a pasta em `pynnotate/examples/config.yaml` antes de executar a CLI.

## Decisões e limites

- Strict seleciona um indivíduo por espécie por voucher, isolate ou accession. O FASTA completo pode conter mais de um registro desse indivíduo. Com extração, o FASTA por gene conserva o maior fragmento disponível do indivíduo. Os cabeçalhos podem incluir accessions diferentes. Consulte genes_matrix.xlsx para associá-los.
- Flexible exige extração e permite combinar indivíduos da mesma espécie. O comprimento usado para ordenar indivíduos considera o maior fragmento por alvo. A aba gene_provenance identifica as fontes. Unconstrained mantém os registros elegíveis sem escolher um representante.
- As ausências registradas em log.txt descrevem os loci exportados, por registro, indivíduo e táxon. Sem um painel informado, a referência é o dicionário selecionado. Ausência no arquivo não comprova ausência biológica.
- A extração segue a ordem das features no registro e procura nomes reconhecidos em gene, product e note. O Biopython interpreta segmentos e orientação. Revise anotações repetidas. O corte opcional de sobreposições usa coordenadas genômicas e pode ser inadequado para regiões compostas.
- Os grupos de tRNA-Leu e tRNA-Ser indicam posição relativa. A avaliação de homologia cabe ao pesquisador. H1 saiu do dicionário oficial e pode ser adicionado como sinônimo personalizado.
- A auditoria no Step 1 compara o log com a base distribuída e gera sugestões para curadoria. O manifesto local foi recalculado. O servidor remoto não foi alterado.
- Para retomar um download interrompido, repita a mesma consulta ou lista na mesma pasta de saída explícita dentro de quatro horas. Os lotes concluídos ficam em um arquivo oculto .pynnotate-*.sqlite até terminar a transferência. O histórico remoto deve continuar válido. Use outra pasta para recomeçar. Não execute duas buscas na mesma pasta ao mesmo tempo. Para novas análises use pastas vazias, pois arquivos de execuções anteriores podem persistir.
- A seleção final ainda mantém registros em memória. Não foi realizado benchmark de grande escala. A suíte offline simula a rede e não substitui a validação da GUI e de consultas reais. Os arquivos .spec servem para builds nativos separados.
