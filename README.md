# tb_seqtools — ferramentas de sequenciamento/bioinformática para micobactérias

Script em Python (somente biblioteca padrão; `matplotlib` é opcional, para os gráficos) pensado para um laboratório que trabalha com *Mycobacterium tuberculosis* e micobactérias não tuberculosas (MNT).

## Problema real que resolve

No projeto de mestrado, cepas de micobactérias são submetidas a **pressão seletiva** com compostos e sequenciadas **antes e depois**, para identificar as mutações associadas à resistência. Esse fluxo exige conferir várias coisas à mão. O script reúne quatro etapas:

| Subcomando | O que faz |
|---|---|
| `qc` | Controle de qualidade de leituras FASTQ (nº de leituras, N50, Q médio, % Q20/Q30, %GC, qualidade por posição), alertas automáticos e **trimming** opcional da extremidade 3'. |
| `assembly` | Métricas da montagem (nº de contigs, tamanho, N50/L50, %GC) e checagem de sanidade: tamanho e %GC são compatíveis com qual espécie? (ajuda a perceber contaminação ou espécie trocada, ex.: Mtb x MNT). |
| `variants` | Compara o VCF da cepa selvagem com o da mutante, mantém as variantes **exclusivas da mutante**, anota o efeito em cada gene (sinônima, missense, stop ganho, frameshift, intergênica…) e destaca **genes de interesse** para resistência (*rpoB*, *katG*, *inhA*, *embB*, *pncA*, *gyrA*, *atpE*, *Rv0678*…). Também calcula o **impacto nas proteínas** (massa, pI e hidrofobicidade GRAVY, selvagem x mutante, com aviso de faixa típica do MALDI-TOF) e, com `--ortologos`, compara o sítio mutado com proteínas de outras espécies (MNT). |
| `relatorio` | Junta tudo que foi gerado na pasta de resultados em **uma única página `relatorio.html`** (indicadores no topo, gráficos, alertas e tabela de variantes com cores por efeito), que abre em qualquer navegador. |

## Requisitos

- Python 3.8 ou superior (testado com 3.14)
- Opcional, para gráficos: `pip install matplotlib`

## Teste rápido (dados sintéticos)

```
python gerar_dados_teste.py
python tb_seqtools.py qc --fastq dados_teste/leituras.fastq --out resultados --trim-q 20
python tb_seqtools.py assembly --fasta dados_teste/montagem.fasta --out resultados
python tb_seqtools.py variants --ref dados_teste/ref.fasta --gff dados_teste/ref.gff3 \
       --wt dados_teste/selvagem.vcf --mut dados_teste/mutante.vcf \
       --ortologos dados_teste/ortologos.fasta --out resultados
python tb_seqtools.py relatorio --out resultados
```

Depois abra `resultados/relatorio.html` no navegador.

Os dados de teste são sintéticos (genoma de ~3 kb, nomes de genes apenas como rótulos). Por isso o `qc` e o `assembly` emitem alertas de %GC/tamanho: é o comportamento esperado para demonstrar os alertas.

## Uso com dados reais

Entradas necessárias:

- (Opcional) **ortólogos**: FASTA de proteínas de outras espécies (ex.: *M. avium*, *M. fortuitum*, *M. abscessus*) com cabeçalho `>gene|espécie`, por exemplo `>rpoB|M. avium`. O nome do gene deve ser o mesmo do GFF3.
- **FASTQ** das leituras (`.gz` aceito) e **FASTA** da montagem.
- **FASTA + GFF3** do genoma de referência (por exemplo, H37Rv ou H37Ra no NCBI; o GFF3 precisa ter linhas `CDS` com `gene=` ou `locus_tag=`).
- **VCFs** das cepas selvagem e mutante, gerados com o mesmo genoma de referência, por exemplo:

```
bwa mem ref.fasta R1.fastq.gz R2.fastq.gz | samtools sort -o aln.bam
samtools index aln.bam
bcftools mpileup -f ref.fasta aln.bam | bcftools call -mv --ploidy 1 -Ov -o amostra.vcf
```

Comandos:

```
python tb_seqtools.py qc --fastq amostra.fastq.gz --out resultados --trim-q 20 --min-len 50
python tb_seqtools.py assembly --fasta contigs.fasta --out resultados
python tb_seqtools.py variants --ref H37Rv.fasta --gff H37Rv.gff3 --wt selvagem.vcf --mut mutante.vcf --out resultados \
       --min-qual 30 --min-dp 10 --genes-interesse gidB,Rv1234
python tb_seqtools.py relatorio --out resultados
```

## Saídas (pasta `--out`)

- `qc_resumo.tsv`, `qc_alertas.txt`, `qc_graficos.png`, `<arquivo>_trimmed.fastq`
- `montagem_resumo.tsv`, `montagem_sanidade.txt`, `montagem_contigs.png`
- `variantes_exclusivas_mutante.tsv`, `variantes_resumo.txt`, `variantes_efeitos.png`
- `impacto_proteico.tsv`, `impacto_proteico.png`, `conservacao_mnt.tsv` (se `--ortologos` for usado)
- `relatorio.html` (gerado por `relatorio`)

## Limitações (importante)

- O script **não faz o mapeamento nem a chamada de variantes**; ele usa os VCFs gerados por BWA/BCFtools e trabalha na filtragem, comparação e anotação. É uma versão simplificada do que o SnpEff faz.
- A anotação cobre SNPs e indels em CDS contínuas; variantes MNP são marcadas para verificação manual.
- Os valores de tamanho/%GC por espécie e a lista de genes de interesse são **de apoio**, aproximados, e devem ser conferidos nas fontes (genomas de referência do NCBI; catálogo de mutações da OMS) antes de qualquer conclusão. Não é uso diagnóstico.
- A faixa de 2 a 20 kDa do MALDI-TOF é apenas indicativa. Trocas de um aminoácido mudam a massa em menos de 0,1% e dificilmente são resolvidas no espectro; truncamentos e frameshifts, sim. Proteínas grandes (como RpoB e KatG) normalmente não aparecem no MALDI-TOF.
- A comparação com ortólogos usa alinhamento global simples (pontuação acerto +2, erro -1, lacuna -2), sem matriz BLOSUM; serve para uma visão geral da conservação, não substitui um alinhamento múltiplo.
- O cálculo de massa usa massas médias dos resíduos; pI e GRAVY usam valores de pKa e escala de Kyte-Doolittle padrão. São estimativas.

## Uso de IA

Este script foi desenvolvido com apoio de IA (Claude, da Anthropic), com revisão e testes feitos pela autora.
