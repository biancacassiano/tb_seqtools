#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
tb_seqtools.py
==============
Ferramentas de bioinformática para o dia a dia de um laboratório que trabalha
com micobactérias (Mycobacterium tuberculosis e micobactérias não tuberculosas,
MNT) e sequenciamento de genoma total.

Problema que o script resolve
-----------------------------
No projeto de mestrado, cepas de micobactérias são submetidas a pressão seletiva
com compostos (pseudopeptídeos) e sequenciadas ANTES e DEPOIS, para descobrir
quais mutações explicam a resistência. Esse fluxo tem três pontos que hoje
dependem de várias ferramentas soltas e conferência manual:

  1. qc         -> a qualidade das leituras (FASTQ) é boa o bastante? (+ trimming)
  2. assembly   -> a montagem (FASTA) tem tamanho e %GC compatíveis com o
                   organismo esperado? (detecta contaminação / espécie trocada)
  3. variants   -> quais variantes aparecem SÓ na cepa mutante (após a seleção)
                   e qual o efeito delas nos genes (sinônima, missense, stop,
                   frameshift...), destacando genes de resistência conhecidos.

Usa somente a biblioteca padrão do Python (matplotlib é opcional, para gráficos).

Exemplos
--------
  python tb_seqtools.py qc --fastq leituras.fastq.gz --out resultados --trim-q 20
  python tb_seqtools.py assembly --fasta contigs.fasta --out resultados
  python tb_seqtools.py variants --ref H37Rv.fasta --gff H37Rv.gff3 \
         --wt cepa_selvagem.vcf --mut cepa_mutante.vcf --out resultados
"""

import argparse
import csv
import gzip
import html
import math
import os
import sys
from collections import Counter, defaultdict

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker
    TEM_PLOT = True
except ImportError:  # gráficos são opcionais
    TEM_PLOT = False

# Paleta e estilo visual dos gráficos (ajuste aqui para mudar a aparência de tudo)
COR_PRINCIPAL = "#2E6F95"
COR_DESTAQUE = "#C8553D"
COR_SUAVE = "#8FB8D0"
if TEM_PLOT:
    plt.rcParams.update({
        "font.size": 10, "axes.titlesize": 12, "axes.titleweight": "bold",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#555555", "axes.grid": True,
        "grid.alpha": 0.25, "figure.facecolor": "white",
    })

# --------------------------------------------------------------------------
# Constantes
# --------------------------------------------------------------------------

BASES = "TCAG"
AMINOS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = {
    a + b + c: AMINOS[i]
    for i, (a, b, c) in enumerate((x, y, z) for x in BASES for y in BASES for z in BASES)
}
AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "Ter",
}
COMPLEMENTO = str.maketrans("ACGTacgt", "TGCAtgca")

# Genes frequentemente associados à resistência em micobactérias (lista de
# apoio para DESTACAR variantes; não é um catálogo de resistência). Pode ser
# ampliada com --genes-interesse.
GENES_INTERESSE = {
    "rpob", "katg", "inha", "fabg1", "ahpc", "embb", "emba", "embc", "pnca",
    "rpsl", "rrs", "rrl", "gyra", "gyrb", "eis", "etha", "atpe", "mmpr5",
    "rv0678", "pepq", "rplc", "tlya", "whib7", "gids", "gidb",
}

# Valores APROXIMADOS (tamanho em Mb, %GC) de genomas de referência, só para uma
# checagem de sanidade da montagem. Confira nos genomas de referência do NCBI.
REFERENCIAS_ESPECIES = {
    "M. tuberculosis (H37Rv/H37Ra)": (4.41, 65.6),
    "M. avium": (5.48, 69.0),
    "M. intracellulare": (5.40, 68.1),
    "M. abscessus": (5.07, 64.1),
    "M. fortuitum": (6.40, 66.0),
    "M. kansasii": (6.40, 66.2),
    "M. smegmatis": (6.99, 67.4),
}
FAIXA_GC_MICOBACTERIAS = (62.0, 71.0)  # faixa típica, indicativa


# --------------------------------------------------------------------------
# Utilitários gerais
# --------------------------------------------------------------------------

def abrir(caminho, modo="rt"):
    """Abre arquivo de texto comum ou .gz de forma transparente."""
    if str(caminho).endswith(".gz"):
        return gzip.open(caminho, modo, encoding="utf-8")
    return open(caminho, modo, encoding="utf-8")


def revcomp(seq):
    return seq.translate(COMPLEMENTO)[::-1]


def gc_percentual(seq):
    seq = seq.upper()
    validas = sum(seq.count(b) for b in "ACGT")
    if validas == 0:
        return 0.0
    return 100.0 * (seq.count("G") + seq.count("C")) / validas


def n50_l50(comprimentos):
    """Retorna (N50, L50) de uma lista de comprimentos."""
    ordenados = sorted(comprimentos, reverse=True)
    total = sum(ordenados)
    acumulado = 0
    for i, c in enumerate(ordenados, start=1):
        acumulado += c
        if acumulado >= total / 2:
            return c, i
    return 0, 0


def preparar_saida(pasta):
    os.makedirs(pasta, exist_ok=True)


def salvar_tsv(caminho, cabecalho, linhas):
    with open(caminho, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cabecalho)
        w.writerows(linhas)


def ler_fasta(caminho):
    """Lê FASTA e devolve dict {id: sequência}. O id é a 1ª palavra do cabeçalho."""
    seqs = {}
    nome = None
    partes = []
    with abrir(caminho) as f:
        for linha in f:
            linha = linha.strip()
            if not linha:
                continue
            if linha.startswith(">"):
                if nome is not None:
                    seqs[nome] = "".join(partes)
                nome = linha[1:].split()[0]
                partes = []
            else:
                partes.append(linha)
    if nome is not None:
        seqs[nome] = "".join(partes)
    if not seqs:
        raise ValueError(f"Nenhuma sequência encontrada em {caminho}")
    return seqs


def ler_fastq(caminho):
    """Gerador de (cabeçalho, sequência, qualidade) de um FASTQ (.gz opcional)."""
    with abrir(caminho) as f:
        while True:
            cab = f.readline()
            if not cab:
                break
            if not cab.startswith("@"):
                raise ValueError(f"FASTQ inválido: cabeçalho esperado, obtido {cab[:30]!r}")
            seq = f.readline().strip()
            f.readline()  # linha '+'
            qual = f.readline().strip()
            if len(seq) != len(qual):
                raise ValueError(f"FASTQ inválido: sequência e qualidade com tamanhos diferentes em {cab.strip()}")
            yield cab.strip(), seq, qual


# --------------------------------------------------------------------------
# 1) QC de leituras
# --------------------------------------------------------------------------

def cmd_qc(args):
    preparar_saida(args.out)
    max_pos = 300  # posições usadas no gráfico de qualidade por posição
    soma_q_pos = defaultdict(float)
    cont_pos = defaultdict(int)

    n_leituras = 0
    n_bases = 0
    comprimentos = []
    q_medias = []
    gc_total = 0
    bases_validas = 0
    q20 = q30 = 0

    saida_trim = None
    n_mantidas = 0
    if args.trim_q:
        base = os.path.basename(args.fastq).replace(".gz", "")
        base = os.path.splitext(base)[0]
        saida_trim = open(os.path.join(args.out, f"{base}_trimmed.fastq"), "w", encoding="utf-8")

    for cab, seq, qual in ler_fastq(args.fastq):
        n_leituras += 1
        L = len(seq)
        n_bases += L
        comprimentos.append(L)
        if L == 0:
            continue
        phred = [ord(c) - 33 for c in qual]
        q20 += sum(1 for q in phred if q >= 20)
        q30 += sum(1 for q in phred if q >= 30)
        # Q médio correto: média das probabilidades de erro, depois volta a Phred
        p_erro = sum(10 ** (-q / 10) for q in phred) / L
        q_medias.append(-10 * math.log10(p_erro))
        s = seq.upper()
        gc_total += s.count("G") + s.count("C")
        bases_validas += sum(s.count(b) for b in "ACGT")
        for i, q in enumerate(phred[:max_pos]):
            soma_q_pos[i] += q
            cont_pos[i] += 1

        if saida_trim is not None:
            fim = L
            while fim > 0 and phred[fim - 1] < args.trim_q:  # corta extremidade 3'
                fim -= 1
            if fim >= args.min_len:
                saida_trim.write(f"{cab}\n{seq[:fim]}\n+\n{qual[:fim]}\n")
                n_mantidas += 1

    if saida_trim is not None:
        saida_trim.close()

    if n_leituras == 0:
        sys.exit("Nenhuma leitura encontrada no FASTQ.")

    n50, _ = n50_l50(comprimentos)
    gc = 100.0 * gc_total / bases_validas if bases_validas else 0.0
    q_geral = sum(q_medias) / len(q_medias) if q_medias else 0.0

    metricas = [
        ("n_leituras", n_leituras),
        ("n_bases", n_bases),
        ("comprimento_medio", round(n_bases / n_leituras, 1)),
        ("comprimento_min", min(comprimentos)),
        ("comprimento_max", max(comprimentos)),
        ("N50_leituras", n50),
        ("Q_medio_por_leitura", round(q_geral, 2)),
        ("pct_bases_Q20", round(100.0 * q20 / n_bases, 2)),
        ("pct_bases_Q30", round(100.0 * q30 / n_bases, 2)),
        ("GC_pct", round(gc, 2)),
    ]
    if args.trim_q:
        metricas.append(("leituras_apos_trimming", n_mantidas))
        metricas.append(("pct_leituras_mantidas", round(100.0 * n_mantidas / n_leituras, 2)))
    salvar_tsv(os.path.join(args.out, "qc_resumo.tsv"), ["metrica", "valor"], metricas)

    # Alertas
    alertas = []
    if q_geral < 20:
        alertas.append(f"Qualidade média baixa (Q={q_geral:.1f} < 20): considere trimming mais rigoroso ou ressequenciar.")
    if 100.0 * q30 / n_bases < 70:
        alertas.append("Menos de 70% das bases com Q>=30 (esperado para Illumina; nanopore costuma ser menor).")
    lo, hi = FAIXA_GC_MICOBACTERIAS
    if not (lo <= gc <= hi):
        alertas.append(f"%GC ({gc:.1f}) fora da faixa típica de micobactérias ({lo}-{hi}): possível contaminação ou organismo trocado.")
    if n_bases / n_leituras < 50:
        alertas.append("Leituras muito curtas (média < 50 pb).")

    print("\n=== QC das leituras ===")
    for k, v in metricas:
        print(f"{k:28s} {v}")
    print("\nAlertas:" if alertas else "\nSem alertas.")
    for a in alertas:
        print(" -", a)
    with open(os.path.join(args.out, "qc_alertas.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(alertas) if alertas else "Sem alertas.")

    if TEM_PLOT:
        fig, eixos = plt.subplots(1, 2, figsize=(11, 4.2))
        pos = sorted(cont_pos)
        ax = eixos[0]
        # faixas de qualidade, no estilo do FastQC: ruim / razoável / boa
        ax.axhspan(0, 20, color="#f4cccc", alpha=0.55, lw=0)
        ax.axhspan(20, 30, color="#fff2cc", alpha=0.65, lw=0)
        ax.axhspan(30, 42, color="#d9ead3", alpha=0.65, lw=0)
        ax.plot([p + 1 for p in pos], [soma_q_pos[p] / cont_pos[p] for p in pos],
                color=COR_PRINCIPAL, lw=2.2)
        ax.set_ylim(0, 42)
        ax.set_xlabel("Posição na leitura (pb)")
        ax.set_ylabel("Qualidade média (Phred)")
        ax.set_title("Qualidade por posição")
        ax.grid(False)
        ax = eixos[1]
        ax.hist(comprimentos, bins=30, color=COR_PRINCIPAL, edgecolor="white")
        ax.axvline(sum(comprimentos) / len(comprimentos), color=COR_DESTAQUE, ls="--", lw=1.6,
                   label=f"média = {sum(comprimentos) / len(comprimentos):.0f} pb")
        ax.set_xlabel("Comprimento da leitura (pb)")
        ax.set_ylabel("Nº de leituras")
        ax.set_title("Distribuição de comprimentos")
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(os.path.join(args.out, "qc_graficos.png"), dpi=170)
        plt.close(fig)


# --------------------------------------------------------------------------
# 2) Métricas de montagem
# --------------------------------------------------------------------------

def cmd_assembly(args):
    preparar_saida(args.out)
    seqs = ler_fasta(args.fasta)
    comprimentos = [len(s) for s in seqs.values()]
    total = sum(comprimentos)
    todas = "".join(seqs.values())
    gc = gc_percentual(todas)
    n_ns = todas.upper().count("N")
    n50, l50 = n50_l50(comprimentos)

    metricas = [
        ("n_contigs", len(seqs)),
        ("tamanho_total_pb", total),
        ("maior_contig_pb", max(comprimentos)),
        ("N50_pb", n50),
        ("L50", l50),
        ("GC_pct", round(gc, 2)),
        ("bases_N", n_ns),
    ]
    salvar_tsv(os.path.join(args.out, "montagem_resumo.tsv"), ["metrica", "valor"], metricas)

    print("\n=== Métricas da montagem ===")
    for k, v in metricas:
        print(f"{k:20s} {v}")

    # Checagem de sanidade: tamanho e %GC compatíveis com qual espécie?
    tam_mb = total / 1e6
    compativeis = []
    for esp, (mb, gc_ref) in REFERENCIAS_ESPECIES.items():
        if abs(tam_mb - mb) / mb <= 0.12 and abs(gc - gc_ref) <= 2.0:
            compativeis.append(esp)
    print("\nChecagem de sanidade (indicativa, não substitui ANI / identificação molecular):")
    if compativeis:
        print("  Tamanho e %GC compatíveis com:", "; ".join(compativeis))
    else:
        print("  Nenhuma espécie de referência da lista é compatível com este tamanho/%GC.")
        print("  Possíveis causas: montagem incompleta, contaminação, outro organismo.")
    with open(os.path.join(args.out, "montagem_sanidade.txt"), "w", encoding="utf-8") as f:
        f.write("Compatível com: " + ("; ".join(compativeis) if compativeis else "nenhuma espécie da lista"))

    if TEM_PLOT:
        top = sorted(comprimentos, reverse=True)[:50]
        fig, ax = plt.subplots(figsize=(8, 4.2))
        cores = [COR_PRINCIPAL if c >= n50 else COR_SUAVE for c in top]
        ax.bar(range(1, len(top) + 1), top, color=cores, edgecolor="white")
        ax.axhline(n50, color=COR_DESTAQUE, ls="--", lw=1.6, label=f"N50 = {n50:,} pb")
        ax.set_xlabel("Contigs (do maior para o menor)")
        ax.set_ylabel("Comprimento (pb)")
        ax.set_title("Maiores contigs da montagem")
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(os.path.join(args.out, "montagem_contigs.png"), dpi=170)
        plt.close(fig)


# --------------------------------------------------------------------------
# 3) Variantes: cepa selvagem x mutante
# --------------------------------------------------------------------------

def ler_gff(caminho):
    """Lê as CDS de um GFF3. Retorna dict {cromossomo: [features]}."""
    por_chrom = defaultdict(list)
    with abrir(caminho) as f:
        for linha in f:
            if linha.startswith("#") or not linha.strip():
                continue
            c = linha.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "CDS":
                continue
            attrs = dict(p.split("=", 1) for p in c[8].split(";") if "=" in p)
            gene = attrs.get("gene") or attrs.get("Name") or attrs.get("locus_tag") or attrs.get("ID", "?")
            locus = attrs.get("locus_tag") or attrs.get("ID") or gene
            por_chrom[c[0]].append({
                "ini": int(c[3]), "fim": int(c[4]), "fita": c[6],
                "gene": gene, "locus": locus,
            })
    if not por_chrom:
        raise ValueError("Nenhuma CDS encontrada no GFF3 (esperado: GFF3 com linhas 'CDS').")
    return por_chrom


def ler_vcf(caminho, min_qual, min_dp):
    """Lê VCF e devolve ({(chrom,pos,ref,alt): info}, total_de_registros)."""
    variantes = {}
    total = 0
    with abrir(caminho) as f:
        for linha in f:
            if linha.startswith("#") or not linha.strip():
                continue
            c = linha.rstrip("\n").split("\t")
            if len(c) < 8:
                continue
            chrom, pos, _id, ref, alt, qual, filtro, info = c[:8]
            total += 1
            if filtro not in ("PASS", "."):
                continue
            q = float(qual) if qual not in (".", "") else 0.0
            if q < min_qual:
                continue
            dp = None
            for item in info.split(";"):
                if item.startswith("DP="):
                    try:
                        dp = int(item[3:])
                    except ValueError:
                        pass
            if dp is not None and dp < min_dp:
                continue
            for a in alt.split(","):
                if a == "*" or a.startswith("<"):
                    continue
                variantes[(chrom, int(pos), ref.upper(), a.upper())] = {"qual": q, "dp": dp}
    return variantes, total


def anotar_variante(chrom, pos, ref, alt, seqs, cds_chrom):
    """Anota uma variante (efeito na proteína). Devolve dict com a anotação."""
    if len(ref) == 1 and len(alt) == 1:
        tipo = "SNP"
    elif len(ref) == len(alt):
        tipo = "MNP"
    else:
        tipo = "INDEL"

    res = {"tipo": tipo, "gene": "", "locus": "", "fita": "", "efeito": "",
           "mudanca": "", "obs": ""}
    seq = seqs.get(chrom)
    if seq is None:
        res["efeito"] = "cromossomo_ausente_na_referencia"
        return res
    if seq[pos - 1:pos - 1 + len(ref)].upper() != ref:
        res["obs"] = "ref_do_VCF_difere_da_referencia"

    for cds in cds_chrom.get(chrom, []):
        if not (cds["ini"] <= pos <= cds["fim"]):
            continue
        res.update(gene=cds["gene"], locus=cds["locus"], fita=cds["fita"])
        res["cds"] = cds
        cds_seq = seq[cds["ini"] - 1:cds["fim"]].upper()
        if cds["fita"] == "-":
            cds_seq = revcomp(cds_seq)
            i = cds["fim"] - pos
        else:
            i = pos - cds["ini"]

        if tipo == "SNP":
            ci, pc = divmod(i, 3)
            codon_ref = cds_seq[ci * 3:ci * 3 + 3]
            if len(codon_ref) < 3:
                res["efeito"] = "fora_do_codon_completo"
                return res
            a = alt if cds["fita"] == "+" else alt.translate(COMPLEMENTO)
            r = ref if cds["fita"] == "+" else ref.translate(COMPLEMENTO)
            codon_alt = codon_ref[:pc] + a + codon_ref[pc + 1:]
            aa_r, aa_a = CODONS.get(codon_ref, "?"), CODONS.get(codon_alt, "?")
            if aa_r == aa_a:
                res["efeito"] = "sinonima"
            elif aa_a == "*":
                res["efeito"] = "stop_ganho"
            elif aa_r == "*":
                res["efeito"] = "stop_perdido"
            else:
                res["efeito"] = "missense"
            res["mudanca"] = f"c.{i + 1}{r}>{a}; p.{AA3.get(aa_r, '?')}{ci + 1}{AA3.get(aa_a, '?')}"
        elif tipo == "INDEL":
            dif = abs(len(alt) - len(ref))
            res["efeito"] = "inframe_indel" if dif % 3 == 0 else "frameshift"
            res["mudanca"] = f"c.{i + 1}; {'ins' if len(alt) > len(ref) else 'del'} de {dif} pb"
        else:
            res["efeito"] = "MNP_verificar_manualmente"
        return res

    # Intergênica: gene mais próximo (útil para mutações em promotores)
    mais_prox, dist_min = None, None
    for cds in cds_chrom.get(chrom, []):
        d = 0 if cds["ini"] <= pos <= cds["fim"] else min(abs(pos - cds["ini"]), abs(pos - cds["fim"]))
        if dist_min is None or d < dist_min:
            mais_prox, dist_min = cds, d
    res["efeito"] = "intergenica"
    if mais_prox is not None:
        res["gene"], res["locus"], res["fita"] = mais_prox["gene"], mais_prox["locus"], mais_prox["fita"]
        res["obs"] = (res["obs"] + "; " if res["obs"] else "") + f"gene mais próximo a {dist_min} pb"
    return res


# --------------------------------------------------------------------------
# Propriedades físico-químicas de proteínas (puro Python)
# --------------------------------------------------------------------------

# Massas médias dos resíduos de aminoácidos (Da) e da água
MASSA_RESIDUO = {
    "G": 57.0519, "A": 71.0788, "S": 87.0782, "P": 97.1167, "V": 99.1326,
    "T": 101.1051, "C": 103.1388, "L": 113.1594, "I": 113.1594, "N": 114.1038,
    "D": 115.0886, "Q": 128.1307, "K": 128.1741, "E": 129.1155, "M": 131.1926,
    "H": 137.1411, "F": 147.1766, "R": 156.1875, "Y": 163.1760, "W": 186.2132,
}
MASSA_AGUA = 18.01524
# Escala de hidropatia de Kyte-Doolittle (GRAVY = média dos valores)
KYTE_DOOLITTLE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
# pKa usados para o ponto isoelétrico (mesmos valores padrão do Biopython)
PKA_POSITIVO = {"Nterm": 9.0, "K": 10.0, "R": 12.0, "H": 5.98}
PKA_NEGATIVO = {"Cterm": 2.0, "D": 4.05, "E": 4.45, "C": 9.0, "Y": 10.0}
FAIXA_MALDI_DA = (2000.0, 20000.0)  # faixa típica (indicativa) de proteínas vistas no MALDI-TOF


def traduzir(seq):
    """Traduz DNA em proteína, parando no primeiro stop. Devolve (proteína, achou_stop)."""
    prot = []
    seq = seq.upper()
    for i in range(0, len(seq) - 2, 3):
        aa = CODONS.get(seq[i:i + 3], "X")
        if aa == "*":
            return "".join(prot), True
        prot.append(aa)
    return "".join(prot), False


def massa_proteina(prot):
    return sum(MASSA_RESIDUO.get(a, 0.0) for a in prot) + MASSA_AGUA


def gravy(prot):
    valores = [KYTE_DOOLITTLE[a] for a in prot if a in KYTE_DOOLITTLE]
    return sum(valores) / len(valores) if valores else 0.0


def ponto_isoeletrico(prot):
    """pI por bisseção: pH em que a carga líquida da proteína é zero."""
    contagem = Counter(prot)

    def carga(ph):
        c = 1 / (1 + 10 ** (ph - PKA_POSITIVO["Nterm"]))
        c -= 1 / (1 + 10 ** (PKA_NEGATIVO["Cterm"] - ph))
        for aa in "KRH":
            c += contagem.get(aa, 0) / (1 + 10 ** (ph - PKA_POSITIVO[aa]))
        for aa in "DECY":
            c -= contagem.get(aa, 0) / (1 + 10 ** (PKA_NEGATIVO[aa] - ph))
        return c

    baixo, alto = 0.0, 14.0
    for _ in range(60):
        meio = (baixo + alto) / 2
        if carga(meio) > 0:
            baixo = meio
        else:
            alto = meio
    return (baixo + alto) / 2


def aplicar_variante_na_regiao(seq, cds, pos, ref, alt, extensao=600):
    """Aplica a variante numa região genômica em torno da CDS e devolve (proteína_selvagem,
    proteína_mutante, posição_do_primeiro_aminoácido_diferente ou None)."""
    ini0, fim0 = cds["ini"] - 1, cds["fim"]
    if cds["fita"] == "+":
        inicio, fim = ini0, min(len(seq), fim0 + extensao)
    else:
        inicio, fim = max(0, ini0 - extensao), fim0
    regiao = seq[inicio:fim].upper()
    off = pos - 1 - inicio
    if regiao[off:off + len(ref)] != ref:
        return None
    mutada = regiao[:off] + alt + regiao[off + len(ref):]
    if cds["fita"] == "-":
        regiao, mutada = revcomp(regiao), revcomp(mutada)
    p_wt, _ = traduzir(regiao)
    p_mut, _ = traduzir(mutada)
    diff = next((i for i, (a, b) in enumerate(zip(p_wt, p_mut)) if a != b), None)
    if diff is None and len(p_wt) != len(p_mut):
        diff = min(len(p_wt), len(p_mut))
    return p_wt, p_mut, diff


def faixa_maldi(m_wt, m_mut):
    lo, hi = FAIXA_MALDI_DA
    dentro_wt, dentro_mut = lo <= m_wt <= hi, lo <= m_mut <= hi
    if dentro_wt and dentro_mut:
        return "ambas na faixa 2-20 kDa"
    if dentro_mut:
        return "só a mutante na faixa 2-20 kDa"
    if dentro_wt:
        return "só a selvagem na faixa 2-20 kDa"
    return "fora da faixa 2-20 kDa"


def alinhar_global(a, b, acerto=2, erro=-1, lacuna=-2):
    """Alinhamento global (Needleman-Wunsch) de duas proteínas. Devolve as duas sequências alinhadas."""
    n, m = len(a), len(b)
    ptr = [bytearray(m + 1) for _ in range(n + 1)]  # 0 = diagonal, 1 = cima, 2 = esquerda
    for j in range(1, m + 1):
        ptr[0][j] = 2
    anterior = [j * lacuna for j in range(m + 1)]
    for i in range(1, n + 1):
        atual = [i * lacuna] + [0] * m
        ptr[i][0] = 1
        ai = a[i - 1]
        for j in range(1, m + 1):
            diag = anterior[j - 1] + (acerto if ai == b[j - 1] else erro)
            cima = anterior[j] + lacuna
            esq = atual[j - 1] + lacuna
            if diag >= cima and diag >= esq:
                atual[j], ptr[i][j] = diag, 0
            elif cima >= esq:
                atual[j], ptr[i][j] = cima, 1
            else:
                atual[j], ptr[i][j] = esq, 2
        anterior = atual
    i, j, A, B = n, m, [], []
    while i > 0 or j > 0:
        p = ptr[i][j]
        if p == 0 and i > 0 and j > 0:
            A.append(a[i - 1]); B.append(b[j - 1]); i -= 1; j -= 1
        elif p == 1 and i > 0:
            A.append(a[i - 1]); B.append("-"); i -= 1
        else:
            A.append("-"); B.append(b[j - 1]); j -= 1
    return "".join(reversed(A)), "".join(reversed(B))


def ler_ortologos(caminho):
    """FASTA de proteínas com cabeçalho '>gene|espécie'. Devolve {gene_minúsculo: [(espécie, proteína)]}."""
    itens, nome, partes = [], None, []
    with abrir(caminho) as f:
        for linha in f:
            linha = linha.strip()
            if not linha:
                continue
            if linha.startswith(">"):
                if nome is not None:
                    itens.append((nome, "".join(partes)))
                nome, partes = linha[1:], []
            else:
                partes.append(linha.upper())
    if nome is not None:
        itens.append((nome, "".join(partes)))
    orto = defaultdict(list)
    for nome, prot in itens:
        if "|" not in nome:
            raise ValueError(f"Cabeçalho de ortólogo inválido: '{nome}'. Use o formato '>gene|espécie'.")
        gene, especie = nome.split("|", 1)
        orto[gene.strip().lower()].append((especie.strip(), prot))
    return orto


def conservacao_no_sitio(p_wt, idx, p_orto, aa_mut):
    """Compara proteína selvagem e ortóloga por alinhamento e avalia o sítio mutado (índice idx)."""
    A, B = alinhar_global(p_wt, p_orto)
    ambos = [(x, y) for x, y in zip(A, B) if x != "-" and y != "-"]
    identidade = 100.0 * sum(1 for x, y in ambos if x == y) / len(ambos) if ambos else 0.0
    cobertura = 100.0 * len(ambos) / len(p_wt) if p_wt else 0.0
    cont, aa_orto = -1, "-"
    for x, y in zip(A, B):
        if x != "-":
            cont += 1
        if cont == idx:
            aa_orto = y
            break
    if aa_orto == "-":
        situacao = "sem alinhamento no sítio"
    elif aa_orto == p_wt[idx]:
        situacao = "conservado"
    else:
        situacao = "diverge"
    return identidade, cobertura, aa_orto, situacao, ("SIM" if aa_orto == aa_mut else "")



def cmd_variants(args):
    preparar_saida(args.out)
    seqs = ler_fasta(args.ref)
    cds = ler_gff(args.gff)
    interesse = set(GENES_INTERESSE)
    if args.genes_interesse:
        interesse |= {g.strip().lower() for g in args.genes_interesse.split(",") if g.strip()}

    wt, tot_wt = ler_vcf(args.wt, args.min_qual, args.min_dp)
    mut, tot_mut = ler_vcf(args.mut, args.min_qual, args.min_dp)

    novas = {k: v for k, v in mut.items() if k not in wt}      # só na mutante
    compartilhadas = [k for k in mut if k in wt]
    perdidas = [k for k in wt if k not in mut]                  # só na selvagem

    orto = ler_ortologos(args.ortologos) if args.ortologos else {}
    linhas, prot_linhas, cons_linhas = [], [], []
    for (chrom, pos, ref, alt), info in sorted(novas.items(), key=lambda x: (x[0][0], x[0][1])):
        an = anotar_variante(chrom, pos, ref, alt, seqs, cds)
        eh_interesse = an["gene"].lower() in interesse or an["locus"].lower() in interesse

        # Impacto físico-químico na proteína (ponte com o MALDI-TOF) e conservação em MNT
        if an.get("cds") and an["tipo"] in ("SNP", "INDEL") and an["efeito"] != "intergenica":
            r = aplicar_variante_na_regiao(seqs[chrom], an["cds"], pos, ref, alt)
            if r is not None:
                p_wt, p_mut, diff = r
                m_wt, m_mut = massa_proteina(p_wt), massa_proteina(p_mut)
                pi_wt, pi_mut = ponto_isoeletrico(p_wt), ponto_isoeletrico(p_mut)
                g_wt, g_mut = gravy(p_wt), gravy(p_mut)
                prot_linhas.append([
                    an["gene"], an["locus"], pos, an["efeito"], an["mudanca"], len(p_wt), len(p_mut),
                    round(m_wt, 1), round(m_mut, 1), round(m_mut - m_wt, 1),
                    round(100.0 * (m_mut - m_wt) / m_wt, 2),
                    round(pi_wt, 2), round(pi_mut, 2), round(pi_mut - pi_wt, 2),
                    round(g_wt, 3), round(g_mut, 3), faixa_maldi(m_wt, m_mut),
                    "SIM" if eh_interesse else "",
                ])
                if an["efeito"] == "missense" and diff is not None and an["gene"].lower() in orto:
                    for especie, p_orto in orto[an["gene"].lower()]:
                        ident, cob, aa_o, sit, ja_tem = conservacao_no_sitio(p_wt, diff, p_orto, p_mut[diff])
                        cons_linhas.append([an["gene"], f"{p_wt[diff]}{diff + 1}{p_mut[diff]}", especie,
                                            round(ident, 1), round(cob, 1), aa_o, sit, ja_tem])
        linhas.append([
            chrom, pos, ref, alt, an["tipo"], info["qual"], info["dp"] if info["dp"] is not None else "",
            an["locus"], an["gene"], an["fita"], an["efeito"], an["mudanca"],
            "SIM" if eh_interesse else "", an["obs"],
        ])

    ordem_efeito = {"stop_ganho": 0, "frameshift": 1, "missense": 2, "stop_perdido": 3,
                    "inframe_indel": 4, "intergenica": 5, "sinonima": 6}
    linhas.sort(key=lambda r: (r[12] != "SIM", ordem_efeito.get(r[10], 9), r[0], r[1]))

    cabecalho = ["cromossomo", "posicao", "ref", "alt", "tipo", "qual", "profundidade",
                 "locus", "gene", "fita", "efeito", "mudanca", "gene_de_interesse", "observacao"]
    salvar_tsv(os.path.join(args.out, "variantes_exclusivas_mutante.tsv"), cabecalho, linhas)

    if prot_linhas:
        salvar_tsv(os.path.join(args.out, "impacto_proteico.tsv"),
                   ["gene", "locus", "posicao", "efeito", "mudanca", "tam_prot_wt", "tam_prot_mut",
                    "massa_wt_Da", "massa_mut_Da", "delta_massa_Da", "delta_massa_pct",
                    "pI_wt", "pI_mut", "delta_pI", "GRAVY_wt", "GRAVY_mut", "faixa_MALDI", "gene_de_interesse"],
                   prot_linhas)
    if cons_linhas:
        salvar_tsv(os.path.join(args.out, "conservacao_mnt.tsv"),
                   ["gene", "mutacao", "especie_ortologo", "identidade_pct", "cobertura_pct",
                    "aa_no_ortologo", "sitio", "ortologo_ja_tem_aa_mutante"], cons_linhas)

    if TEM_PLOT and prot_linhas:
        n = len(prot_linhas)
        fig, ax = plt.subplots(figsize=(8.5, 1.2 + 0.55 * n))
        ax.axvspan(FAIXA_MALDI_DA[0] / 1000, FAIXA_MALDI_DA[1] / 1000, color="#d9ead3", alpha=0.75, lw=0)
        for k, r in enumerate(prot_linhas):
            y = n - 1 - k
            m_wt, m_mut = r[7] / 1000, r[8] / 1000
            ax.plot([m_wt, m_mut], [y, y], color="#999999", lw=1.6, zorder=1)
            ax.scatter(m_wt, y, color=COR_PRINCIPAL, s=50, zorder=2)
            ax.scatter(m_mut, y, color=COR_DESTAQUE, s=50, zorder=3)
        ax.set_yticks(range(n))
        ax.set_yticklabels([f"{r[0]} ({r[3]})" for r in prot_linhas][::-1])
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xticks([1, 2, 5, 10, 20, 50, 100, 200])
        todas = [r[7] / 1000 for r in prot_linhas] + [r[8] / 1000 for r in prot_linhas]
        ax.set_xlim(min(1, min(todas) * 0.7), max(25, max(todas) * 1.3))
        ax.set_xlabel("Massa molecular (kDa, escala log)")
        ax.set_title("Massa da proteína: selvagem x mutante")
        ax.grid(axis="y", visible=False)
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        ax.legend(handles=[Line2D([], [], marker="o", ls="", color=COR_PRINCIPAL, label="selvagem"),
                           Line2D([], [], marker="o", ls="", color=COR_DESTAQUE, label="mutante"),
                           Patch(color="#d9ead3", label="faixa típica do MALDI-TOF (2-20 kDa)")],
                  frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
        fig.tight_layout()
        fig.savefig(os.path.join(args.out, "impacto_proteico.png"), dpi=170)
        plt.close(fig)

    efeitos = Counter(r[10] for r in linhas)
    interessantes = [r for r in linhas if r[12] == "SIM"]

    resumo = [
        f"Variantes no VCF selvagem (total / após filtros): {tot_wt} / {len(wt)}",
        f"Variantes no VCF mutante  (total / após filtros): {tot_mut} / {len(mut)}",
        f"Compartilhadas (presentes nas duas cepas): {len(compartilhadas)}",
        f"Exclusivas da mutante (candidatas a causar resistência): {len(novas)}",
        f"Exclusivas da selvagem (perdidas na mutante): {len(perdidas)}",
        "Efeitos das variantes exclusivas da mutante: " + (", ".join(f"{k}={v}" for k, v in efeitos.most_common()) or "nenhuma"),
        f"Em genes de interesse: {len(interessantes)}",
        f"Variantes com impacto proteico calculado: {len(prot_linhas)}; comparações com ortólogos: {len(cons_linhas)}",
    ]
    for r in interessantes:
        resumo.append(f"   * {r[8]} ({r[7]}) pos {r[1]} {r[2]}>{r[3]}  {r[10]}  {r[11]}")

    print("\n=== Variantes: selvagem x mutante ===")
    print("\n".join(resumo))
    with open(os.path.join(args.out, "variantes_resumo.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(resumo))

    if TEM_PLOT and efeitos:
        cores_efeito = {"stop_ganho": "#8E1B10", "frameshift": "#C8553D", "missense": "#E9A23B",
                        "stop_perdido": "#B07AA1", "inframe_indel": "#7A9E9F",
                        "intergenica": COR_SUAVE, "sinonima": "#A9A9A9"}
        nomes = [k for k, _ in efeitos.most_common()][::-1]
        fig, ax = plt.subplots(figsize=(7.5, 0.8 + 0.6 * len(nomes)))
        barras = ax.barh(nomes, [efeitos[k] for k in nomes],
                         color=[cores_efeito.get(k, COR_PRINCIPAL) for k in nomes], edgecolor="white")
        for b, k in zip(barras, nomes):
            ax.text(b.get_width() + 0.05, b.get_y() + b.get_height() / 2, str(efeitos[k]),
                    va="center", fontsize=10)
        ax.set_xlabel("Nº de variantes")
        ax.set_title("Efeito das variantes exclusivas da cepa mutante")
        ax.set_xlim(0, max(efeitos.values()) + 1)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        ax.grid(axis="y", visible=False)
        fig.tight_layout()
        fig.savefig(os.path.join(args.out, "variantes_efeitos.png"), dpi=170)
        plt.close(fig)


# --------------------------------------------------------------------------
# 4) Relatório HTML (junta tudo numa página bonita e fácil de compartilhar)
# --------------------------------------------------------------------------

CSS_RELATORIO = """
:root{--azul:#2E6F95;--azul-esc:#1B4965;--laranja:#C8553D;--fundo:#F4F7FA;--texto:#22303C}
*{box-sizing:border-box}
body{margin:0;background:var(--fundo);color:var(--texto);
     font-family:"Segoe UI",Roboto,Helvetica,Arial,sans-serif;line-height:1.5}
header{background:linear-gradient(135deg,var(--azul-esc),var(--azul));color:#fff;padding:38px 20px 30px}
header .in,main{max-width:980px;margin:0 auto}
header h1{margin:0 0 6px;font-size:1.8rem}
header p{margin:0;opacity:.9}
main{padding:20px}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:14px;margin:-34px 0 22px}
.kpi{background:#fff;border-radius:12px;padding:14px 16px;box-shadow:0 2px 10px rgba(20,50,80,.12)}
.kpi b{display:block;font-size:1.6rem;color:var(--azul-esc)}
.kpi span{font-size:.82rem;color:#5b6b78}
section{background:#fff;border-radius:12px;padding:20px 22px;margin:0 0 20px;
        box-shadow:0 2px 10px rgba(20,50,80,.08)}
h2{margin:0 0 12px;color:var(--azul-esc);font-size:1.25rem;border-left:5px solid var(--azul);padding-left:10px}
img{max-width:100%;height:auto;border-radius:8px;margin:8px 0}
table{border-collapse:collapse;width:100%;font-size:.88rem;margin:8px 0}
th{background:var(--azul-esc);color:#fff;text-align:left;padding:8px 10px;position:sticky;top:0}
td{padding:7px 10px;border-bottom:1px solid #e4eaf0}
tr:nth-child(even) td{background:#f8fafc}
.scroll{overflow-x:auto}
.alerta{background:#FFF4DB;border-left:5px solid #E9A23B;padding:10px 14px;border-radius:8px;margin:8px 0}
.ok{background:#E6F4EA;border-left:5px solid #4C9F70;padding:10px 14px;border-radius:8px;margin:8px 0}
.badge{display:inline-block;padding:2px 9px;border-radius:99px;font-size:.78rem;color:#fff;background:#8a8a8a;white-space:nowrap}
.ef-stop_ganho{background:#8E1B10}.ef-frameshift{background:#C8553D}.ef-missense{background:#E9A23B}
.ef-sinonima{background:#A9A9A9}.ef-intergenica{background:#6FA3C0}.ef-inframe_indel{background:#7A9E9F}
.ef-stop_perdido{background:#B07AA1}
.estrela{color:#C8553D;font-weight:700}
footer{max-width:980px;margin:0 auto;padding:6px 20px 30px;color:#6b7a87;font-size:.82rem}
"""


def _tsv_linhas(caminho):
    with open(caminho, encoding="utf-8") as f:
        return list(csv.reader(f, delimiter="\t"))


def _img_html(caminho, alt):
    import base64
    with open(caminho, "rb") as f:
        dados = base64.b64encode(f.read()).decode("ascii")
    return f'<img alt="{html.escape(alt)}" src="data:image/png;base64,{dados}">'


def _tabela_html(linhas, destacar_efeito=False, max_linhas=300):
    cab, corpo = linhas[0], linhas[1:max_linhas + 1]
    idx_ef = cab.index("efeito") if destacar_efeito and "efeito" in cab else -1
    idx_int = cab.index("gene_de_interesse") if destacar_efeito and "gene_de_interesse" in cab else -1
    out = ['<div class="scroll"><table><tr>' + "".join(f"<th>{html.escape(c)}</th>" for c in cab) + "</tr>"]
    for lin in corpo:
        cels = []
        for i, c in enumerate(lin):
            if i == idx_ef and c:
                cels.append(f'<td><span class="badge ef-{html.escape(c)}">{html.escape(c)}</span></td>')
            elif i == idx_int and c == "SIM":
                cels.append('<td><span class="estrela">★ SIM</span></td>')
            else:
                cels.append(f"<td>{html.escape(c)}</td>")
        out.append("<tr>" + "".join(cels) + "</tr>")
    out.append("</table></div>")
    if len(linhas) - 1 > max_linhas:
        out.append(f"<p>Mostrando {max_linhas} de {len(linhas) - 1} linhas; veja o TSV completo.</p>")
    return "".join(out)


def _texto_arquivo(caminho):
    with open(caminho, encoding="utf-8") as f:
        return f.read().strip()


def cmd_relatorio(args):
    pasta = args.out
    def f(nome):
        return os.path.join(pasta, nome)

    kpis, secoes = [], []

    if os.path.exists(f("qc_resumo.tsv")):
        m = dict(_tsv_linhas(f("qc_resumo.tsv"))[1:])
        kpis += [(f"{int(m['n_leituras']):,}", "leituras"), (m["Q_medio_por_leitura"], "Q médio por leitura"),
                 (m["GC_pct"] + "%", "%GC das leituras")]
        corpo = ["<h2>1. Qualidade das leituras (FASTQ)</h2>"]
        alertas = _texto_arquivo(f("qc_alertas.txt")) if os.path.exists(f("qc_alertas.txt")) else ""
        if alertas and alertas != "Sem alertas.":
            corpo += [f'<div class="alerta">{html.escape(a)}</div>' for a in alertas.split("\n")]
        else:
            corpo.append('<div class="ok">Sem alertas de qualidade.</div>')
        if os.path.exists(f("qc_graficos.png")):
            corpo.append(_img_html(f("qc_graficos.png"), "Gráficos de qualidade das leituras"))
        corpo.append(_tabela_html(_tsv_linhas(f("qc_resumo.tsv"))))
        secoes.append("".join(corpo))

    if os.path.exists(f("montagem_resumo.tsv")):
        m = dict(_tsv_linhas(f("montagem_resumo.tsv"))[1:])
        kpis += [(f"{int(m['N50_pb']):,} pb", "N50 da montagem"), (m["n_contigs"], "contigs")]
        corpo = ["<h2>2. Montagem (FASTA)</h2>"]
        if os.path.exists(f("montagem_sanidade.txt")):
            txt = _texto_arquivo(f("montagem_sanidade.txt"))
            classe = "ok" if "nenhuma" not in txt else "alerta"
            corpo.append(f'<div class="{classe}">{html.escape(txt)} <em>(checagem indicativa)</em></div>')
        if os.path.exists(f("montagem_contigs.png")):
            corpo.append(_img_html(f("montagem_contigs.png"), "Maiores contigs da montagem"))
        corpo.append(_tabela_html(_tsv_linhas(f("montagem_resumo.tsv"))))
        secoes.append("".join(corpo))

    if os.path.exists(f("variantes_exclusivas_mutante.tsv")):
        linhas = _tsv_linhas(f("variantes_exclusivas_mutante.tsv"))
        n_int = sum(1 for r in linhas[1:] if r[12] == "SIM")
        kpis += [(str(len(linhas) - 1), "variantes exclusivas da mutante"), (str(n_int), "em genes de interesse")]
        corpo = ["<h2>3. Variantes: cepa selvagem × mutante</h2>"]
        if os.path.exists(f("variantes_resumo.txt")):
            corpo.append("<p>" + "<br>".join(html.escape(l) for l in _texto_arquivo(f("variantes_resumo.txt")).split("\n")[:6]) + "</p>")
        if os.path.exists(f("variantes_efeitos.png")):
            corpo.append(_img_html(f("variantes_efeitos.png"), "Efeito das variantes"))
        corpo.append(_tabela_html(linhas, destacar_efeito=True))
        secoes.append("".join(corpo))

    if os.path.exists(f("impacto_proteico.tsv")):
        corpo = ["<h2>4. Impacto nas proteínas (ponte com o MALDI-TOF)</h2>",
                 "<p>Massa média, ponto isoelétrico (pI) e hidrofobicidade (GRAVY) da proteína selvagem e da mutante. "
                 "A faixa de 2 a 20 kDa é só indicativa do que costuma aparecer no MALDI-TOF; trocas de um aminoácido "
                 "mudam a massa em menos de 0,1% e dificilmente são resolvidas, ao contrário de truncamentos e frameshifts.</p>"]
        if os.path.exists(f("impacto_proteico.png")):
            corpo.append(_img_html(f("impacto_proteico.png"), "Massa da proteína selvagem e mutante"))
        corpo.append(_tabela_html(_tsv_linhas(f("impacto_proteico.tsv")), destacar_efeito=True))
        secoes.append("".join(corpo))

    if os.path.exists(f("conservacao_mnt.tsv")):
        corpo = ["<h2>5. Conservação do sítio mutado em outras espécies (MNT)</h2>",
                 "<p>Alinhamento global da proteína selvagem com o ortólogo fornecido. Quando o ortólogo já tem o aminoácido "
                 "da mutação, isso é uma pista (não uma prova) de que a variação pode ser tolerada naquela espécie.</p>",
                 _tabela_html(_tsv_linhas(f("conservacao_mnt.tsv")))]
        secoes.append("".join(corpo))

    if not secoes:
        sys.exit(f"Nada para reportar em '{pasta}'. Rode antes qc, assembly e/ou variants com --out {pasta}.")

    import datetime
    kpis_html = "".join(f'<div class="kpi"><b>{html.escape(v)}</b><span>{html.escape(r)}</span></div>' for v, r in kpis)
    pagina = f"""<!DOCTYPE html>
<html lang="pt-BR"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(args.titulo)}</title><style>{CSS_RELATORIO}</style></head>
<body><header><div class="in"><h1>{html.escape(args.titulo)}</h1>
<p>Micobactérias (M. tuberculosis e MNT): qualidade, montagem e variantes após pressão seletiva</p></div></header>
<main><div class="kpis">{kpis_html}</div>
{"".join(f"<section>{s}</section>" for s in secoes)}</main>
<footer>Gerado por tb_seqtools.py em {datetime.date.today().strftime('%d/%m/%Y')}. Valores de apoio (espécies, genes de interesse) são aproximados e devem ser conferidos nas fontes.</footer>
</body></html>"""
    caminho = f("relatorio.html")
    with open(caminho, "w", encoding="utf-8") as fh:
        fh.write(pagina)
    print(f"\nRelatório criado: {caminho}")


# --------------------------------------------------------------------------
# Linha de comando
# --------------------------------------------------------------------------

def montar_parser():
    p = argparse.ArgumentParser(
        description="Ferramentas de sequenciamento/bioinformática para micobactérias (Mtb e MNT).")
    sub = p.add_subparsers(dest="comando", required=True)

    q = sub.add_parser("qc", help="Controle de qualidade de leituras FASTQ (+ trimming opcional)")
    q.add_argument("--fastq", required=True, help="arquivo FASTQ (.gz aceito)")
    q.add_argument("--out", default="resultados")
    q.add_argument("--trim-q", type=int, default=0,
                   help="se >0, corta a extremidade 3' enquanto Q < valor (ex.: 20) e grava FASTQ filtrado")
    q.add_argument("--min-len", type=int, default=50, help="comprimento mínimo após trimming")
    q.set_defaults(func=cmd_qc)

    a = sub.add_parser("assembly", help="Métricas de montagem (N50, %%GC) e checagem de espécie")
    a.add_argument("--fasta", required=True, help="montagem em FASTA (.gz aceito)")
    a.add_argument("--out", default="resultados")
    a.set_defaults(func=cmd_assembly)

    v = sub.add_parser("variants", help="Variantes exclusivas da cepa mutante, com efeito nos genes")
    v.add_argument("--ref", required=True, help="genoma de referência em FASTA")
    v.add_argument("--gff", required=True, help="anotação da referência em GFF3 (com linhas CDS)")
    v.add_argument("--wt", required=True, help="VCF da cepa selvagem (antes da seleção)")
    v.add_argument("--mut", required=True, help="VCF da cepa mutante (após a seleção)")
    v.add_argument("--out", default="resultados")
    v.add_argument("--min-qual", type=float, default=30.0, help="QUAL mínimo (padrão 30)")
    v.add_argument("--min-dp", type=int, default=10, help="profundidade mínima (padrão 10)")
    v.add_argument("--ortologos", default="",
                   help="FASTA de proteínas de outras espécies (ex.: MNT), cabeçalho '>gene|espécie'")
    v.add_argument("--genes-interesse", default="",
                   help="genes extras a destacar, separados por vírgula (ex.: Rv1234,gidB)")
    v.set_defaults(func=cmd_variants)

    r = sub.add_parser("relatorio", help="Junta os resultados da pasta --out em um relatório HTML")
    r.add_argument("--out", default="resultados", help="pasta onde estão os resultados dos outros comandos")
    r.add_argument("--titulo", default="Relatório de sequenciamento e variantes")
    r.set_defaults(func=cmd_relatorio)
    return p


def main():
    args = montar_parser().parse_args()
    try:
        args.func(args)
    except (OSError, ValueError) as erro:
        sys.exit(f"Erro: {erro}")


if __name__ == "__main__":
    main()
