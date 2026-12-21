<div align="center">

<img src="pynnotate/data/pynnotate.png" alt="Logo do Pynnotate" width="120">

# Pynnotate

**Busque, baixe e anote sequências do GenBank sem precisar programar.**

[![Python](https://img.shields.io/badge/Python-3.8+-blue?logo=python&logoColor=white)](https://www.python.org/)
[![Licença: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Testes](https://github.com/fernandacaron/pynnotate/actions/workflows/tests.yml/badge.svg)](https://github.com/fernandacaron/pynnotate/actions/workflows/tests.yml)
[![Release](https://img.shields.io/github/v/release/fernandacaron/pynnotate)](https://github.com/fernandacaron/pynnotate/releases/latest)
<!-- Selo do DOI: troque XXXXXXX depois da release no Zenodo
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
-->

**Versão 1.1.0** · [Novidades](CHANGELOG.md) · [Critérios e limitações](RELEASE_NOTES_1.1.0.md)

[🇬🇧 English version](README.md)

</div>

---

O Pynnotate é um aplicativo de computador que monta buscas no GenBank, baixa os registros encontrados e extrai cada gene anotado em arquivos FASTA e planilhas prontos para análise. Foi pensado para pesquisadores que montam conjuntos de dados moleculares para filogenia e evolução molecular, e para professores e estudantes que estão dando os primeiros passos em bioinformática. Tudo funciona por uma interface gráfica guiada; há também uma versão de linha de comando para pipelines.

<p align="center">
  <img src="docs/images/page1.png" alt="Tela inicial do Pynnotate" width="560">
</p>

## Autores e citação

**Fernanda S. Caron**¹\*, **Felipe de M. Magalhães**²\*, **Matheus M. A. Salles**³, **Bernardo Nunes**³ e **Fabricius M. C. B. Domingos**³

<sub>¹ Programa de Pós-Graduação em Ecologia e Conservação, Universidade Federal do Paraná (UFPR), Curitiba · ² Programa de Pós-Graduação em Ciências Biológicas, Universidade Federal da Paraíba (UFPB), João Pessoa · ³ Departamento de Zoologia, Universidade Federal do Paraná (UFPR), Curitiba · \* Estes autores contribuíram igualmente.</sub>

Se você usar o Pynnotate, por favor cite:

> Caron, F. S.\*, Magalhães, F. M.\*, Salles, M. M. A., Nunes, B., & Domingos, F. M. C. B. (2027). pynnotate: a flexible tool for retrieving and processing GenBank data in molecular evolution research and education. *Manuscript in review.*

e a versão do programa que você usou (veja o [`CITATION.cff`](CITATION.cff) ou clique em **Cite this repository** no GitHub). O Pynnotate é distribuído sob a [Licença MIT](LICENSE).

## Sumário

1. [Funcionalidades](#funcionalidades)
2. [Instalação](#instalação)
3. [Usando a interface gráfica](#usando-a-interface-gráfica)
4. [Arquivos gerados](#arquivos-gerados)
5. [Sinônimos de genes](#sinônimos-de-genes)
6. [Uso pela linha de comando](#uso-pela-linha-de-comando)
7. [Reprodutibilidade](#reprodutibilidade)
8. [Perguntas frequentes](#perguntas-frequentes)
9. [Como contribuir](#como-contribuir)

---

## Funcionalidades

- 🔍 **Buscas flexíveis** por gene, organismo, publicação, termos livres do Entrez ou uma lista de números de acesso do GenBank, com uma janela de revisão que mostra a busca exata antes de qualquer download.
- 🧬 **Cinco tipos de genoma**: mitocôndria animal, nuclear animal, mitocôndria vegetal, cloroplasto e outros (sua própria lista de genes).
- 🧠 **Extração automática de genes** guiada por dicionários de sinônimos curados, incluindo features divididas (join), fitas reversas e agrupamento por posição das cópias repetidas de tRNA-Leu e tRNA-Ser.
- 🌐🔒🌱 **Três modos de filtragem** para controlar a redundância: manter tudo, manter um indivíduo representativo por espécie ou combinar genes complementares em supermatrizes por espécie.
- 📂 **Resultados prontos para análise**: arquivos FASTA completos e por gene, metadados do GenBank, uma matriz de genes com a procedência de cada sequência e um log detalhado que explica cada decisão.
- 🔄 **Banco de sinônimos atualizável**, com ferramentas para auditar nomes de genes não reconhecidos e sugerir novos sinônimos.
- ⏯️ **Downloads retomáveis**: uma busca interrompida pode continuar de onde parou.
- 🧾 **Reprodutível por princípio**: cada execução registra a busca, as configurações, a versão do banco de sinônimos e o dicionário exato usado.

---

## Instalação

### Aplicativo (recomendado)

1. Abra a [release mais recente](https://github.com/fernandacaron/pynnotate/releases/latest).
2. Em **Assets**, baixe o arquivo do seu sistema operacional (Windows, macOS ou Linux).
3. Descompacte e abra o **Pynnotate**.

> [!NOTE]
> O aplicativo não é assinado pela Apple nem pela Microsoft, então o sistema pode bloqueá-lo na primeira vez.
> - **macOS**: clique com o botão direito em `Pynnotate.app` → **Abrir** → **Abrir**. Se o macOS ainda recusar, vá em **Ajustes do Sistema → Privacidade e Segurança** e clique em **Abrir Mesmo Assim**.
> - **Windows**: se aparecer o aviso do SmartScreen, clique em **Mais informações** → **Executar assim mesmo**.
> - **Linux**: mantenha a pasta `Pynnotate` inteira e execute `./Pynnotate` de dentro dela.

### Pacote Python

Use esta opção para rodar o código-fonte mais recente ou para usar a versão de linha de comando. É preciso ter Python 3.8 ou mais recente com Tk (incluído nos instaladores do [python.org](https://www.python.org/downloads/); no Debian/Ubuntu, instale o `python3-tk`).

```bash
git clone https://github.com/fernandacaron/pynnotate.git
cd pynnotate
python -m pip install .
```

Depois, abra a interface gráfica com `pynnotate-gui` ou a versão de linha de comando com `pynnotate --help`.

Para gerar o aplicativo você mesmo, veja o [guia de build](BUILD.pt-BR.md).

---

## Usando a interface gráfica

O Pynnotate guia você por cinco etapas. Use **Next** e **Previous** para avançar e voltar; suas escolhas são mantidas quando você volta. Nada é baixado até você confirmar no final. Os botões **Help / About**, na tela inicial, e **Help** e **Read this before continuing**, no Step 1, mostram lembretes rápidos dentro do aplicativo.

> [!NOTE]
> A interface do Pynnotate está em inglês. Nesta documentação, os nomes de botões e campos aparecem em **negrito**, exatamente como estão na tela.

### Step 1 · Tipo de genoma

<img src="docs/images/page2.png" alt="Step 1: tipo de genoma e sinônimos" width="560">

O tipo de genoma define qual dicionário de sinônimos é usado para reconhecer os nomes dos genes nas anotações do GenBank.

| Opção | Use para |
|---|---|
| **Animal mitochondria** | Marcadores de DNA mitocondrial e mitogenomas (COI, CYTB, 16S, genes ND, tRNAs…) |
| **Animal nuclear** | Marcadores nucleares comuns em filogenia animal |
| **Plant mitochondria** | Genes mitocondriais de plantas |
| **Chloroplast** | Genes de plastídio e plastomas |
| **Other** | Qualquer outro grupo: só os sinônimos fornecidos por você são usados |

**Add gene synonyms [optional].** Se o GenBank usar um nome que o Pynnotate não reconhece, adicione-o aqui. Clique em **Add or edit synonyms** para usar um formulário, ou cole um dicionário direto na caixa, por exemplo `{"CYTB": ["CYTOCHROME B", "CYT B"]}`. Seus sinônimos são somados ao dicionário selecionado; com **Other**, eles o substituem. → *Todos os detalhes em [Adicionando seus próprios sinônimos](#adicionando-seus-próprios-sinônimos).*

**Official synonym database.** Mostra a versão do banco de sinônimos em uso e permite atualizá-lo, auditar nomes não reconhecidos e sugerir novos sinônimos. → *Todos os detalhes em [O banco oficial de sinônimos](#o-banco-oficial-de-sinônimos) e [Encontrando e corrigindo nomes não reconhecidos](#encontrando-e-corrigindo-nomes-não-reconhecidos).*

> [!TIP]
> Os nomes de genes no GenBank estão longe de ser padronizados. Leia a seção **[Sinônimos de genes](#sinônimos-de-genes)** para entender como o Pynnotate reconhece os genes e como garantir que nenhum dos seus fique de fora.

### Step 2 · Montando a busca

<img src="docs/images/page3.png" alt="Step 2: busca" width="560">

Há duas formas de dizer ao Pynnotate o que baixar.

**A. Uma lista de números de acesso.** Cole os números em **GenBank IDs**, um por linha ou separados por vírgulas ou espaços (ex.: `MN123456, MN123457`). Quando esta caixa está preenchida, o Pynnotate baixa exatamente esses registros e **ignora os outros campos de busca** desta etapa. O campo **Gene(s)** continua valendo: se preenchido, só esses genes são extraídos dos registros.

**B. Uma busca.** Deixe **GenBank IDs** vazio e preencha um ou mais dos campos abaixo. O Pynnotate junta tudo numa única busca do Entrez:

| Campo | O que faz | Exemplo |
|---|---|---|
| **Gene(s)** | Busca cada gene *e todos os seus sinônimos*. Separe vários genes com vírgulas: registros com **qualquer um** deles são retornados. Clique em **Select genes** para escolher no dicionário definido no Step 1. | `COI, CYTB` |
| **Organism(s)** | Busca na taxonomia do GenBank, então um táxon superior inclui tudo o que está abaixo dele. Separe vários táxons com vírgulas: registros de **qualquer um** deles são retornados. | `Anura` ou `Hylidae, Leptodactylidae` |
| **Publication term** | Texto livre buscado no registro, normalmente palavras do título, um autor ou um ano. | `Caron 2024` |
| **Additional query** | Qualquer sintaxe do Entrez, adicionada como está no fim da busca. Útil para excluir termos. | `NOT sp.` |

Campos diferentes são combinados com **E** (AND): `COI` + `Anura` retorna registros de COI de anuros. Dois tipos de registro são sempre excluídos porque não servem para extração de genes: montagens de genoma completo por shotgun (`wgs`) e de transcriptoma (`tsa`).

**Refine GenBank search [optional]**

- **Mitochondrial gene**: adiciona a palavra *mitochondrial* à busca, favorecendo registros mitocondriais.
- **Mitogenome**: restringe os resultados a sequências do genoma mitocondrial (filtro `mitochondrion` do GenBank). Se você extrair genes sem listar nenhum, os marcadores nucleares são ignorados.
- **Chloroplast**: restringe os resultados a sequências do genoma do cloroplasto.
- **Exclude UNVERIFIED**: remove registros marcados pelo GenBank como *UNVERIFIED*, cuja sequência ou anotação não foi confirmada. Isso não verifica se o registro tem genes anotados.

> [!TIP]
> Na dúvida se a busca está certa? Execute, copie a busca na janela de revisão (Step 5) e cole no [site do GenBank](https://www.ncbi.nlm.nih.gov/nuccore) para ver os resultados antes de baixar.

### Step 3 · Filtragem e formatação

<img src="docs/images/page4.png" alt="Step 3: modos de filtragem" width="560">

**Choose the filtering mode.** O GenBank muitas vezes tem vários registros da mesma espécie. O modo define o que o Pynnotate faz com eles:

| Modo | O que mantém | Ideal para |
|---|---|---|
| 🌐 **Unconstrained** | Todos os registros encontrados | Explorar ou curar você mesmo todos os dados disponíveis |
| 🔒 **Strict** | Um indivíduo por espécie | Conjuntos com exatamente um terminal por espécie, com todos os genes do mesmo espécime |
| 🌱 **Flexible** | Para cada espécie, o melhor indivíduo e outros só quando trazem um gene que falta | Supermatrizes por espécie com o mínimo de lacunas |

<details>
<summary><b>Como o modo Strict escolhe o indivíduo</b></summary>

1. Os registros são agrupados em **indivíduos** pelo `specimen_voucher`; se não houver, pelo `isolate`; se não houver nenhum dos dois, cada número de acesso é um indivíduo. Assim, vários registros do mesmo voucher (ex.: COI e CYTB depositados separadamente) contam como um só indivíduo e são mantidos juntos.
2. Dentro de cada espécie, os indivíduos são ordenados por:
   1. número de genes-alvo reconhecidos;
   2. em caso de empate, soma do maior fragmento de cada gene;
   3. se ainda houver empate, os números de acesso, para que a escolha seja sempre a mesma.
3. O melhor indivíduo é mantido e os outros são removidos. Cada remoção é explicada no `log.txt`.

As espécies são definidas pelo nome do organismo no registro do GenBank, então nomes provisórios como *Boana sp. 1* e *Boana sp. 2* continuam separados.
</details>

<details>
<summary><b>Como o modo Flexible monta supermatrizes</b></summary>

1. Os indivíduos são identificados como no modo Strict e ordenados pelo número de genes-alvo que têm e, depois, pelo tamanho dos fragmentos.
2. Para cada espécie, os genes vêm primeiro do melhor indivíduo. Outros indivíduos só são usados para preencher genes que ainda faltam.
3. Como uma espécie pode reunir vários espécimes, os cabeçalhos dos FASTA por gene trazem só o nome padronizado da espécie (sem voucher nem número de acesso), para que os arquivos possam ser concatenados diretamente. Os campos de cabeçalho escolhidos continuam valendo para o `sequences.fasta`.
4. O `genes_matrix.xlsx` tem uma linha por espécie, e a aba `gene_provenance` registra o número de acesso, o isolate e o voucher que forneceram cada gene.

O modo Flexible exige a **Separate gene extraction** (Step 4).
</details>

**Complete sequences.fasta header fields.** Clique em **Select** para escolher quais campos `/source` do GenBank formam os cabeçalhos FASTA, na ordem escolhida: `organism`, `isolate`, `specimen_voucher`, `geo_loc_name`, `country`, `collection_date`, `host`, `strain`, `isolation_source`, `lat_lon`. Os valores são unidos por sublinhados e os espaços viram sublinhados, ex.: `Boana_faber_MNRJ1234`. Campos vazios são pulados; se todos estiverem vazios, usa-se o nome do organismo. Cabeçalhos idênticos recebem um sufixo numérico (`_1`, `_2`) para que todos continuem únicos.

**Include GenBank ID in fasta header.** Acrescenta o número de acesso, ex.: `Boana_faber_MNRJ1234_MN123456`. Recomendado, pois torna cada sequência rastreável.

**Minimum / maximum sequence size (bp).** Filtra pelo tamanho do **registro inteiro do GenBank**, não de cada gene extraído. Use, por exemplo, para manter só mitogenomas completos (`mínimo = 14000`) ou para evitar registros genômicos longos quando você quer sequências de um gene só (`máximo = 3000`). Deixe vazio para não limitar.

### Step 4 · Opções adicionais

<img src="docs/images/page5.png" alt="Step 4: opções adicionais" width="560">

**Separate gene extraction.** Grava um arquivo FASTA por gene numa pasta `genes/`, usando o dicionário de sinônimos para identificar cada gene em cada registro (veja [Sinônimos de genes](#sinônimos-de-genes)).

- Se você listou genes no Step 2, só eles são extraídos; senão, todos os genes do dicionário.
- Com a extração ativada, registros em que nenhum gene-alvo é reconhecido ficam fora de todos os arquivos, e o motivo aparece no `log.txt`.
- Features divididas (ex.: `join(1..300,450..900)`) são montadas como anotadas, e genes na fita reversa recebem o complemento reverso, então toda sequência fica na orientação do próprio gene.
- Obrigatória no modo Flexible; opcional nos outros. Sem ela, o Pynnotate salva só o `sequences.fasta` com os registros completos.

**Fix overlap between extracted genes** *(só para mitocôndria animal)*. Genes mitocondriais vizinhos muitas vezes se sobrepõem em algumas bases (por exemplo ATP8/ATP6 ou ND4L/ND4). Com esta opção, as bases sobrepostas são removidas do gene que vem primeiro no genoma, para que nenhuma base apareça em dois arquivos de genes; cada sobreposição cortada é registrada no `log.txt`. Deixe desativada se você precisa dos genes completos, por exemplo para preservar a fase de leitura.

**Log missing genes per record, individual and taxon.** Acrescenta ao `log.txt` a lista dos genes-alvo ausentes em cada registro, indivíduo e espécie. Útil para planejar novos sequenciamentos ou encontrar mitogenomas mal anotados. Lembre que um gene ausente num registro do GenBank não está necessariamente ausente no organismo: ele pode não ter sido anotado ou ter sido anotado com um nome não reconhecido.

**NCBI API key.** Sem chave, o NCBI aceita até 3 requisições por segundo; com chave, até 10, o que deixa downloads grandes mais rápidos e menos sujeitos a interrupções. Você pode criar uma chave gratuita nas [configurações da sua conta do NCBI](https://www.ncbi.nlm.nih.gov/account/settings/). A chave é usada só nas requisições e nunca é gravada nos arquivos de saída.

### Step 5 · Executar

<img src="docs/images/page6.png" alt="Step 5: opções finais" width="560">

1. **User e-mail.** O NCBI exige um e-mail de todos que usam o sistema Entrez, para poder entrar em contato em caso de problemas. Ele é enviado só ao NCBI e fica registrado no `log.txt`.
2. **Output folder.** Onde os resultados são salvos. Clique em **Select folder** para escolher.
3. **Subfolder name [optional].** O Pynnotate cria esta pasta dentro da pasta de saída. Se você deixar vazio, é criada uma pasta nova com a data e a hora, como `pynnotate_21dec26_14h05m12s`, para que uma execução nunca sobrescreva outra.
4. Clique em **Search and download sequences**.
5. **Revise a busca.** Nas buscas, uma janela mostra o número de registros encontrados e a busca completa do Entrez, com todos os sinônimos. Você pode copiá-la para conferir no [site do GenBank](https://www.ncbi.nlm.nih.gov/nuccore) e depois confirmar para começar. Para listas de números de acesso, o Pynnotate pede que você confirme a quantidade de IDs.
6. **Aguarde o download.** Uma janela mostra uma barra de progresso e o tempo decorrido. Buscas grandes podem demorar, porque o NCBI limita a velocidade de download.
7. Ao terminar, uma mensagem mostra o tempo total, e os resultados estão na subpasta.

> [!TIP]
> **Downloads interrompidos.** Se a conexão cair ou o aplicativo for fechado, repita a mesma busca **com a mesma pasta de saída e o mesmo nome de subpasta** em até quatro horas: o Pynnotate reaproveita os lotes já baixados (guardados num arquivo oculto temporário `.pynnotate-*.sqlite`, apagado quando o download termina). Isso só funciona se você deu um nome à subpasta, porque um nome vazio cria uma pasta nova, com data e hora, a cada vez. Para recomeçar do zero, use outra pasta. Não rode duas buscas na mesma pasta ao mesmo tempo.

---

## Arquivos gerados

| Arquivo | Conteúdo |
|---|---|
| `sequences.fasta` | A sequência completa de cada registro mantido, com os campos de cabeçalho escolhidos |
| `genes/` | Um arquivo FASTA por gene extraído, com o nome canônico do gene (ex.: `genes/COI.fasta`). Só com a extração separada |
| `metadata.xlsx` | Uma linha por registro, com o número de acesso e os campos de origem do GenBank (organismo, isolate, voucher, localidade, país, data de coleta, hospedeiro, linhagem, fonte de isolamento, coordenadas). Quando vários genes são extraídos, há também uma aba por gene listando os registros que o forneceram |
| `genes_matrix.xlsx` | Uma matriz com uma linha por indivíduo (uma por espécie no modo Flexible) e uma coluna por gene. Cada célula traz o número de acesso que forneceu aquele gene; células vazias indicam que o gene está ausente. No modo Flexible, a aba `gene_provenance` lista o número de acesso, o isolate e o voucher por trás de cada combinação espécie/gene. Só com a extração separada |
| `log.txt` | O registro completo da execução: versão do Pynnotate, busca, configurações, número de registros, motivo de cada remoção, genes extraídos, nomes de genes não reconhecidos e repetidos, sobreposições cortadas, genes ausentes, versão do banco de sinônimos e tempo decorrido |
| `synonyms_used.json` | O dicionário de sinônimos exato aplicado, incluindo os seus sinônimos personalizados, com a versão do banco e os checksums |
| `unrecognized_gene_synonyms.txt` | Nomes de genes encontrados nos registros mas não reconhecidos, num modelo pronto para editar e colar no Step 1. Só é criado quando existem esses nomes |

<details>
<summary><b>Como ler o <code>log.txt</code></b></summary>

O log é organizado em seções com rótulos. As que você mais vai usar:

- **`[🔎 SEQUENCES REMOVED BY APPLIED FILTERS]`**: cada registro que não chegou aos arquivos finais, com o motivo (fora do limite de tamanho, nenhum gene-alvo reconhecido, outro indivíduo preferido pelo modo Strict, gene já fornecido para a espécie no modo Flexible…).
- **`[UNKNOWN ALIASES]`**: nomes de genes que não foram reconhecidos e, por isso, não foram extraídos. Veja [Encontrando e corrigindo nomes não reconhecidos](#encontrando-e-corrigindo-nomes-não-reconhecidos).
- **`[REPEATED GENE ANNOTATIONS]`**: genes anotados mais de uma vez no mesmo registro; só o primeiro foi mantido.
- **`[MATRIX CONFLICTS]`**: casos em que vários números de acesso forneceram o mesmo gene para a mesma linha da matriz; todos aparecem na célula, separados por `;`.
- **`[MISSING GENES]`**: quando ativado no Step 4, os genes-alvo ausentes por registro, indivíduo e táxon.
- **`[IGNORED RECORDS]`**: registros baixados sem conteúdo de sequência.
- **`[HEADER FALLBACKS]`**: no modo Flexible, registros sem nome de organismo, para os quais o número de acesso foi usado como rótulo da espécie.
</details>

---

## Sinônimos de genes

O GenBank não tem um padrão único de nomes: o mesmo gene pode estar anotado como `COI`, `COX1`, `CO1`, `MT-CO1` ou `cytochrome c oxidase subunit I`, dependendo dos autores. O Pynnotate resolve isso com **dicionários de sinônimos**: cada gene tem um nome padrão (o **nome canônico**) e uma lista de nomes alternativos (os **sinônimos**). Todos os nomes da lista são tratados como o mesmo gene.

Esta seção explica exatamente como os sinônimos são usados, como adicionar os seus e o que fazer quando um gene não é reconhecido.

### Onde os sinônimos atuam

Os sinônimos são usados em dois momentos:

1. **Na busca.** Quando você digita um gene no Step 2, o Pynnotate busca no GenBank o gene *e todos os seus sinônimos*. Por exemplo, `CYTB` vira `(CYTB OR "CYTOCHROME B" OR COB OR MT-CYB …)`. Você vê a busca completa na janela de revisão antes de baixar. Um gene que não está no dicionário é buscado exatamente como você digitou.
2. **Na extração.** Ao ler cada registro, o Pynnotate usa o dicionário para decidir a qual gene corresponde cada feature anotada, e salva com o nome canônico: todas as sequências de `COX1`, `CO1` e `COI` vão juntas para `genes/COI.fasta` e para a coluna `COI` do `genes_matrix.xlsx`.

Os modos **Strict** e **Flexible** também contam os genes pelo dicionário, então um gene não reconhecido não conta na escolha do melhor indivíduo.

### Como um gene é reconhecido

Em cada registro, o Pynnotate lê as features dos tipos `gene`, `CDS`, `rRNA` e `tRNA` e confere os nomes nesta ordem:

1. o qualificador `/gene`;
2. depois `/product`;
3. depois `/note`.

O primeiro nome encontrado no dicionário identifica a feature. A comparação:

- **ignora maiúsculas e minúsculas** (`cytb`, `CytB` e `CYTB` são iguais) e espaços no começo ou no fim;
- fora isso, exige que **o nome inteiro seja idêntico**: `cytochrome b` não corresponde a `cytochrome b gene`, e `ND4-L` não corresponde a `ND4L`. Hífens, sublinhados e espaços internos contam.

O próprio nome canônico sempre vale como sinônimo, então não é preciso listá-lo duas vezes.

Algumas situações que vale conhecer:

- **Nomes não reconhecidos.** Uma feature com nome fora do dicionário não é extraída. O nome aparece no `log.txt`, na seção `[UNKNOWN ALIASES]`, e no `unrecognized_gene_synonyms.txt`, para que você possa adicioná-lo (veja abaixo).
- **O mesmo gene duas vezes num registro.** Só a primeira ocorrência é mantida; as outras aparecem no `log.txt`, em `[REPEATED GENE ANNOTATIONS]`. Pode ser uma anotação duplicada como `gene` e `CDS` ou uma cópia biológica real; o Pynnotate não decide qual, então revise esses casos se forem importantes para o seu estudo.
- **tRNA-Leu e tRNA-Ser.** Os mitogenomas animais têm duas cópias de cada. O Pynnotate as nomeia pela posição em relação ao próximo gene que não é tRNA, por exemplo `tRNA-Leu_before_start_ND1`, gerando um arquivo para cada cópia. Esses grupos indicam só a posição relativa; a avaliação de homologia cabe ao pesquisador.

### Qual dicionário é usado

O tipo de genoma escolhido no Step 1 define o dicionário:

| Tipo de genoma | Dicionário |
|---|---|
| **Animal mitochondria** | Dicionário oficial mitocondrial animal + seus sinônimos |
| **Animal nuclear** | Dicionário oficial nuclear animal + seus sinônimos |
| **Plant mitochondria** | Dicionário oficial mitocondrial vegetal + seus sinônimos |
| **Chloroplast** | Dicionário oficial de cloroplasto + seus sinônimos |
| **Other** | **Só os seus sinônimos.** Nada é reconhecido a menos que você adicione |

Para ver quais genes um dicionário contém, clique em **Select genes** no Step 2. Os nomes listados ali são os nomes canônicos.

### Adicionando seus próprios sinônimos

Você pode adicionar sinônimos no Step 1 de duas formas, e usar as duas ao mesmo tempo:

- **Add or edit synonyms** abre um formulário: digite o nome canônico em *Gene name (key)*, coloque um sinônimo por linha e clique em **Add new gene**. Selecione uma linha para alterá-la ou removê-la e depois clique em **Save and close**. Uma prévia mostra o dicionário resultante.
- **Cole um dicionário** na caixa abaixo do botão. São aceitos JSON e YAML:

```json
{
  "CYTB": ["cytochrome b gene", "cytochrome-b"],
  "ND4L": ["ND4-L", "NADH dehydrogenase 4L"]
}
```

```yaml
CYTB:
  - cytochrome b gene
  - cytochrome-b
ND4L:
  - ND4-L
```

Regras:

- **Para adicionar sinônimos a um gene que já existe**, use o nome canônico dele como chave, escrito como aparece em **Select genes**. Seus sinônimos são somados aos oficiais; nada é removido.
- **Para criar um gene novo**, use qualquer chave nova. Ela vira o nome do arquivo FASTA e da coluna na matriz.
- **Um sinônimo só pode pertencer a um gene.** Se você atribuir um nome que o dicionário oficial já dá a outro gene, o Pynnotate para com a mensagem *Conflicting custom synonym*, indicando os dois genes. Remova ou corrija esse sinônimo e rode de novo.
- **Não é preciso listar variações de maiúsculas e minúsculas**: `cytochrome-b` já cobre `Cytochrome-B` e `CYTOCHROME-B`.
- **Os sinônimos personalizados valem só durante a sessão atual.** Guarde-os num arquivo de texto para colar da próxima vez. Na versão de linha de comando, coloque-os em `add_synonyms` no arquivo YAML.
- Cada execução salva o dicionário exato usado, incluindo os seus sinônimos, no `synonyms_used.json`.

### Encontrando e corrigindo nomes não reconhecidos

Recomendamos uma busca curta de teste antes de uma grande:

1. **Faça uma busca de teste** com alguns dos seus táxons ou números de acesso.
2. **Abra o `unrecognized_gene_synonyms.txt`** na pasta de saída. Ele só aparece quando há nomes não reconhecidos e lista cada um com uma chave provisória:

   ```json
   {
       "CYTOCHROME_B_GENE": ["CYTOCHROME B GENE"],
       "CYTOCHROME_B": ["CYTOCHROME-B"]
   }
   ```

3. **Agrupe e renomeie.** Troque cada chave provisória pelo nome canônico do gene a que ela pertence e agrupe os nomes do mesmo gene numa única chave. Apague o que você não quiser (por exemplo, features que não são genes):

   ```json
   {
       "CYTB": ["CYTOCHROME B GENE", "CYTOCHROME-B"]
   }
   ```

4. **Cole** o dicionário editado na caixa de sinônimos do Step 1 e rode a busca de novo.

**Sugestões automáticas.** No lugar dos passos 2 e 3, clique em **Audit unknown aliases from log** no Step 1 e selecione o `log.txt` de uma execução. O Pynnotate compara os nomes desconhecidos com todos os dicionários oficiais e cria, ao lado do log, uma pasta `synonym_audit/` com:

| Arquivo | Conteúdo |
|---|---|
| `synonyms_ready_to_paste.txt` | Sinônimos sugeridos, agrupados por gene, prontos para revisar e colar no Step 1 |
| `unknown_aliases_audit.csv` | Cada nome desconhecido com seu status, o gene sugerido e registros de exemplo |
| `audit_report.md` | Um resumo da auditoria fácil de ler |
| `synonym_proposals.json` | A auditoria completa em formato legível por máquina |

Revise sempre as sugestões antes de colar: são propostas, não certezas.

### O banco oficial de sinônimos

Os dicionários oficiais são mantidos pela equipe do Pynnotate e distribuídos junto com o aplicativo. O Step 1 mostra a versão em uso (por exemplo, *Current base: 2026.12.17 (revision 2, included with app)*).

- **Check for updates** baixa o banco oficial mais recente, que cobre os quatro dicionários de uma vez. O Pynnotate só se conecta à internet quando você clica neste botão, e confere a integridade do arquivo antes de instalá-lo. A atualização fica guardada na sua pasta de usuário (`~/Library/Application Support/Pynnotate` no macOS, `%APPDATA%\Pynnotate` no Windows, `~/.local/share/Pynnotate` no Linux) e só é usada se for mais nova que a incluída no aplicativo.
- **Restore included** descarta a atualização baixada e volta ao banco que veio com o aplicativo.
- **Suggest a synonym** abre uma issue pré-preenchida no GitHub. Use para propor um nome, para que ele seja reconhecido para todos os usuários numa próxima atualização.

Atualizar o banco nunca altera resultados já gerados, e a versão usada em cada execução fica registrada no `log.txt` e no `synonyms_used.json`.

### Solução de problemas

<details>
<summary><b>Um gene que eu esperava não foi extraído</b></summary>

Confira, nesta ordem:
1. A **Separate gene extraction** estava ativada no Step 4?
2. O **tipo de genoma** está certo? Um gene de cloroplasto não é reconhecido com *Animal mitochondria*.
3. O gene aparece em **Select genes**? Se não, adicione-o como uma chave nova.
4. O nome dele está em `[UNKNOWN ALIASES]` no `log.txt`? Adicione-o como sinônimo.
5. O registro aparece entre os removidos no `log.txt`? Ele pode ter sido filtrado pelo tamanho ou pela seleção dos modos Strict/Flexible.
</details>

<details>
<summary><b>O mesmo gene aparece em dois arquivos FASTA diferentes</b></summary>

Os dois nomes provavelmente estão registrados como chaves separadas (por exemplo, uma chave personalizada `COX1` ao lado da oficial `COI`). Use o nome canônico oficial como chave e liste o outro nome como sinônimo dele.
</details>

<details>
<summary><b>A busca retorna muitos registros sem relação</b></summary>

Alguns sinônimos curtos (como `COB` ou `RNS`) também aparecem em registros do GenBank sem relação com o gene. Combine o gene com um organismo, use as opções de *Refine GenBank search* ou acrescente um termo em *Additional query*. A extração só mantém features que correspondem ao dicionário, então registros sem relação não contaminam os arquivos de genes.
</details>

<details>
<summary><b>Escolhi "Other" e nada foi extraído</b></summary>

Com *Other*, só os seus sinônimos são usados. Adicione no Step 1 um dicionário com todos os genes que você quer extrair.
</details>

As instruções de manutenção do banco oficial estão em [`SYNONYM_DATABASE.md`](SYNONYM_DATABASE.md) (em inglês) e no [tutorial de atualização de sinônimos](TUTORIAL_ATUALIZAR_SINONIMOS.md).

---

## Uso pela linha de comando

A versão de linha de comando lê as configurações de um arquivo YAML. Copie e edite o exemplo [`pynnotate/examples/config.yaml`](pynnotate/examples/config.yaml) e execute:

```bash
pynnotate --config config.yaml
```

Qualquer opção também pode ser passada na linha de comando, e nesse caso substitui o valor do YAML. Rode `pynnotate --help` para ver a lista completa.

| Chave no YAML | Opção na linha de comando | Descrição |
|---|---|---|
| `type` | `-t`, `--type` | Tipo de genoma: `animal_mito`, `animal_nuclear`, `plant_mito`, `plant_chloro` ou `other` |
| `filter_mode` | `-f`, `--filter-mode` | `unconstrained`, `strict` ou `flexible` |
| `email` | `-e`, `--email` | **Obrigatório.** E-mail para identificação junto ao NCBI |
| `api_key` | `--api-key` | Chave de API do NCBI (opcional) |
| `output` | `-o`, `--output` | Pasta de saída |
| `folder` | `--folder` | Subpasta criada dentro da pasta de saída |
| `accession` | `--accession` | Números de acesso do GenBank (separados por vírgula na linha de comando) |
| `genes` | `--genes` | Genes a buscar e extrair (ex.: `COI,CYTB`) |
| `organism` | `--organism` | Táxon a buscar |
| `publication` | `--publication` | Termo de publicação (título, autores, ano) |
| `additional` | `--additional` | Termos extras do Entrez (ex.: `NOT sp.`) |
| `mitochondrialgene` | `--mitochondrialgene` | Restringe a genes mitocondriais |
| `mitogenome` | `--mitogenome` | Restringe a mitogenomas |
| `chloroplast` | `--chloroplast` | Restringe a registros de cloroplasto |
| `annotated` | `--annotated` | Exclui registros UNVERIFIED |
| `header` | `--header` | Campos do GenBank usados nos cabeçalhos do `sequences.fasta` |
| `genbankid` | `--genbankid` | Inclui o número de acesso nos cabeçalhos |
| `add_synonyms` | `--add_synonyms` | Sinônimos extras, em JSON |
| `minbp` / `maxbp` | `--minbp` / `--maxbp` | Tamanho mínimo / máximo da sequência (pb) |
| `extraction` | `--extraction` | Extrai cada gene para um arquivo FASTA próprio |
| `overlap` | `--overlap` | Corrige a sobreposição entre genes extraídos |
| `logmissing` | `--logmissing` | Registra genes ausentes por registro, indivíduo e táxon |

Todas as opções funcionam exatamente como descrito para a interface gráfica. Em especial:

- é preciso informar pelo menos um campo de busca (`accession`, `genes`, `organism`, `publication` ou `additional`), e, quando `accession` é informado, os outros campos de busca são ignorados;
- `minbp` e `maxbp` valem para o tamanho do registro inteiro do GenBank;
- antes de baixar, o Pynnotate mostra o número de registros e pede confirmação (`y/n`) no terminal;
- `--prioritize` existe só como atalho antigo para `--filter-mode strict`.

---

## Reprodutibilidade

Cada pasta de resultados documenta como foi gerada: o `log.txt` registra a busca completa do Entrez, todas as configurações, cada decisão de filtragem e a versão e os checksums do banco de sinônimos, enquanto o `synonyms_used.json` guarda o dicionário exato aplicado. Junto com a versão do Pynnotate, esses arquivos permitem regenerar ou auditar qualquer conjunto de dados. Lembre que o próprio GenBank muda com o tempo, então repetir uma busca mais tarde pode trazer registros novos.

---

## Perguntas frequentes

<details>
<summary><b>Preciso saber programar?</b></summary>

Não. O aplicativo faz tudo pelas cinco etapas descritas acima. Programação só é necessária se você quiser usar a versão de linha de comando em pipelines automatizados.
</details>

<details>
<summary><b>O Pynnotate precisa de internet?</b></summary>

Sim, para buscar e baixar do GenBank. O banco de sinônimos vem com o aplicativo e funciona offline; o Pynnotate só acessa o GitHub quando você clica em **Check for updates** ou **Suggest a synonym**.
</details>

<details>
<summary><b>Por que o Pynnotate pede meu e-mail?</b></summary>

O NCBI exige que todos que usam o sistema Entrez informem um e-mail, para poder entrar em contato se as requisições causarem algum problema. O Pynnotate envia o e-mail só ao NCBI. Ele também fica registrado no `log.txt`, junto com as configurações da execução; se preferir, apague essa linha antes de compartilhar um log publicamente.
</details>

<details>
<summary><b>Quantos registros posso baixar?</b></summary>

Não há um limite fixo, mas buscas muito grandes (dezenas de milhares de registros) levam tempo, porque o NCBI limita a velocidade de download, e usam mais memória, porque a seleção final é feita com todos os registros carregados. Use uma chave de API do NCBI, restrinja a busca quando possível (por táxon, genes ou tamanho) e prefira várias buscas médias a uma única enorme.
</details>

<details>
<summary><b>A busca não encontrou nada, ou encontrou bem menos do que eu esperava</b></summary>

- Confira a busca na janela de revisão: todos os campos são combinados com **E**, então cada campo a mais estreita a busca.
- Confira a grafia do organismo: ela precisa corresponder a um nome da NCBI Taxonomy.
- *Mitogenome* e *Chloroplast* restringem a busca a esses genomas; *Exclude UNVERIFIED* remove registros não verificados.
- Os limites de tamanho valem para o registro inteiro e podem excluir registros genômicos longos ou fragmentos curtos.
- Cole a busca no [site do GenBank](https://www.ncbi.nlm.nih.gov/nuccore) para comparar.
</details>

<details>
<summary><b>A busca encontrou muitos registros, mas poucas sequências foram salvas</b></summary>

Abra o `log.txt`: a seção `[🔎 SEQUENCES REMOVED BY APPLIED FILTERS]` explica por que cada registro foi removido. As causas mais comuns são a seleção dos modos Strict ou Flexible, os limites de tamanho ou genes anotados com nomes que o Pynnotate não reconheceu (veja [Sinônimos de genes](#sinônimos-de-genes)).
</details>

<details>
<summary><b>Posso usar minhas próprias sequências ou arquivos do GenBank locais?</b></summary>

Por enquanto, não. O Pynnotate trabalha com registros baixados do GenBank, o que garante que cada sequência dos resultados possa ser rastreada até um número de acesso público.
</details>

<details>
<summary><b>As sequências saem alinhadas?</b></summary>

Não. O Pynnotate busca e organiza as sequências; o alinhamento, a edição e a inferência filogenética são feitos depois, com programas próprios para isso. Os arquivos FASTA por gene estão prontos para entrar nos alinhadores.
</details>

<details>
<summary><b>Qual modo de filtragem devo escolher?</b></summary>

- Para ver tudo o que existe e fazer a curadoria você mesmo: **Unconstrained**.
- Para um terminal por espécie, com todos os genes do mesmo espécime: **Strict**.
- Para uma supermatriz por espécie com o mínimo de genes faltando, aceitando que os genes venham de espécimes diferentes da mesma espécie: **Flexible**.
</details>

<details>
<summary><b>Vou obter os mesmos resultados se repetir a busca depois?</b></summary>

Não necessariamente: o GenBank cresce todos os dias, então uma busca posterior pode trazer registros novos. Guarde a pasta de resultados de cada análise. O `log.txt` e o `synonyms_used.json` registram a busca, as configurações e o dicionário de sinônimos usados, e os números de acesso aparecem nos cabeçalhos FASTA (se ativado) e no `metadata.xlsx`. Para reproduzir um conjunto de dados exatamente, baixe os mesmos números de acesso pelo campo **GenBank IDs**.
</details>

<details>
<summary><b>O macOS ou o Windows diz que o aplicativo não pode ser aberto</b></summary>

O aplicativo não é assinado pela Apple nem pela Microsoft. Veja a nota em [Instalação](#instalação) para saber como abri-lo na primeira vez.
</details>

<details>
<summary><b>O aplicativo fechou de repente ou mostrou um erro</b></summary>

Abra uma [issue](https://github.com/fernandacaron/pynnotate/issues) com a versão do Pynnotate, o sistema operacional, o que você estava fazendo e, se uma execução tinha começado, o `log.txt` dela. Se o aplicativo não chegou a abrir, ele grava um log de inicialização em `~/.pynnotate/logs/app_startup.log` (na sua pasta de usuário), que também ajuda.
</details>

---

## Como contribuir

### Dúvidas, ideias e relatos de problemas

O Pynnotate usa dois espaços do GitHub para o contato com a comunidade. Escolha o que combina com a sua mensagem:

| | 💬 [Discussions](https://github.com/fernandacaron/pynnotate/discussions) | 🐞 [Issues](https://github.com/fernandacaron/pynnotate/issues) |
|---|---|---|
| **O que é** | Um fórum aberto para conversar com os desenvolvedores e outros usuários | Uma lista de tarefas com problemas concretos ou mudanças a fazer no código |
| **Use para** | Dúvidas sobre como usar o Pynnotate, ajuda com uma busca ou um conjunto de dados, ideias de novas funcionalidades, contar como você usa o programa em pesquisa ou ensino | Algo que não funciona como documentado (erros, travamentos, resultados errados), um pedido de funcionalidade bem definido ou um novo sinônimo de gene |
| **Exemplos** | *"Como monto uma supermatriz para uma família?"* · *"Qual modo de filtragem serve para o meu estudo?"* | *"O app fecha quando seleciono Chloroplast"* · *"O nome 'XYZ' deveria ser reconhecido como ND4L"* |

Na dúvida, abra uma discussão: ela pode virar uma issue depois, se revelar um problema. Ao abrir uma issue sobre um erro, inclua a versão do Pynnotate, o sistema operacional e, se possível, o `log.txt` da execução. Escrever em português ou em inglês, tanto faz.

### Contribuições de código

Pull requests são bem-vindos.

O código separa as interfaces da lógica do domínio:

```text
pynnotate/
├── pynnotate_graphic.py    # Interface gráfica
├── pynnotate.py            # Interface de linha de comando
├── graphic/                # Funções auxiliares da interface
├── main/
│   ├── services/           # Serviços de busca, download, genes, metadados e checkpoint
│   ├── audit.py            # Auditoria de nomes desconhecidos
│   └── synonym_updates.py  # Atualização e validação do banco de sinônimos
├── data/                   # Banco de sinônimos incluído e ícones
└── examples/               # Exemplo de configuração em YAML
tests/                      # Testes offline
```

Funcionalidades novas devem ficar no serviço responsável por elas, e as interfaces devem apenas coletar as entradas e apresentar os resultados. Inclua testes em `tests/` para qualquer mudança; os testes rodam offline com `python -m pytest` e automaticamente no Windows, macOS e Linux a cada pull request.
