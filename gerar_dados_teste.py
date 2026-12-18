#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gerar_dados_teste.py
Gera dados SINTÉTICOS (genoma pequeno, GFF3, VCFs, FASTQ e montagem) para testar
o tb_seqtools.py sem precisar de dados reais. Não representam nenhuma cepa real;
os nomes dos genes (rpoB, katG...) são apenas rótulos para demonstrar o destaque
de genes de interesse.

Uso:  python gerar_dados_teste.py        (cria a pasta dados_teste/)
"""
import os
import random

from tb_seqtools import CODONS, COMPLEMENTO, revcomp, traduzir, aplicar_variante_na_regiao

random.seed(42)
PASTA = "dados_teste"
os.makedirs(PASTA, exist_ok=True)
CROM = "SINT_001"

codons_sentido = [c for c, a in CODONS.items() if a != "*"]


def base_gc():
    return random.choices("ACGT", weights=[17, 33, 33, 17])[0]


def intergenica(n):
    return "".join(base_gc() for _ in range(n))


def gene_aleatorio(n_codons):
    return "ATG" + "".join(random.choice(codons_sentido) for _ in range(n_codons - 2)) + "TAA"


# (nome, locus, fita, nº de códons)
GENES = [("rpoB", "SINT_0001", "+", 180), ("katG", "SINT_0002", "-", 160),
         ("inhA", "SINT_0003", "+", 140), ("pncA", "SINT_0004", "-", 120),
         ("geneX", "SINT_0005", "+", 150)]

genoma = ""
feats = []
for nome, locus, fita, n in GENES:
    genoma += intergenica(150)
    seq = gene_aleatorio(n)
    ini = len(genoma) + 1
    genoma += seq if fita == "+" else revcomp(seq)
    feats.append(dict(nome=nome, locus=locus, fita=fita, ini=ini, fim=len(genoma)))
genoma += intergenica(150)


def snp_com_efeito(feat, efeito, codon_idx_min=10):
    """Procura um SNP dentro do gene com o efeito desejado."""
    seq = genoma[feat["ini"] - 1:feat["fim"]]
    cds = seq if feat["fita"] == "+" else revcomp(seq)
    for ci in range(codon_idx_min, len(cds) // 3 - 1):
        cod = cds[ci * 3:ci * 3 + 3]
        for pc in range(3):
            for novo in "ACGT":
                if novo == cod[pc]:
                    continue
                alt = cod[:pc] + novo + cod[pc + 1:]
                ar, aa = CODONS[cod], CODONS[alt]
                ok = ((efeito == "missense" and ar != aa and aa != "*" and ar != "*") or
                      (efeito == "sinonima" and ar == aa) or
                      (efeito == "stop" and aa == "*" and ar != "*"))
                if ok:
                    i = ci * 3 + pc
                    pos = feat["ini"] + i if feat["fita"] == "+" else feat["fim"] - i
                    ref = genoma[pos - 1]
                    alt_g = novo if feat["fita"] == "+" else novo.translate(COMPLEMENTO)
                    return pos, ref, alt_g
    raise RuntimeError("variante não encontrada")


F = {f["nome"]: f for f in feats}

# --- FASTA da referência
with open(f"{PASTA}/ref.fasta", "w") as f:
    f.write(f">{CROM} genoma sintetico\n")
    for i in range(0, len(genoma), 70):
        f.write(genoma[i:i + 70] + "\n")

# --- GFF3
with open(f"{PASTA}/ref.gff3", "w") as f:
    f.write("##gff-version 3\n")
    for ft in feats:
        f.write(f"{CROM}\tsint\tCDS\t{ft['ini']}\t{ft['fim']}\t.\t{ft['fita']}\t0\t"
                f"ID=cds-{ft['locus']};gene={ft['nome']};locus_tag={ft['locus']}\n")

# --- VCFs
compartilhadas = [snp_com_efeito(F["geneX"], "missense", 20), snp_com_efeito(F["pncA"], "sinonima", 30),
                  snp_com_efeito(F["inhA"], "sinonima", 40)]

del_pos = F["pncA"]["ini"] + 200
novas = [
    (*snp_com_efeito(F["rpoB"], "missense", 20), 220, 45),     # gene de interesse
    (*snp_com_efeito(F["katG"], "missense", 30), 180, 38),     # gene de interesse, fita -
    (*snp_com_efeito(F["inhA"], "stop", 50), 150, 30),         # stop ganho
    (*snp_com_efeito(F["geneX"], "sinonima", 60), 140, 28),    # sinônima
    (F["inhA"]["ini"] - 30, genoma[F["inhA"]["ini"] - 31], "A" if genoma[F["inhA"]["ini"] - 31] != "A" else "C", 160, 40),  # promotor
    (del_pos, genoma[del_pos - 1:del_pos + 1], genoma[del_pos - 1], 170, 33),  # deleção 1 pb: frameshift
    (F["rpoB"]["ini"] + 100, genoma[F["rpoB"]["ini"] + 99], "G" if genoma[F["rpoB"]["ini"] + 99] != "G" else "A", 8, 40),  # QUAL baixo -> filtrado
]


def escrever_vcf(caminho, variantes):
    with open(caminho, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for pos, ref, alt, qual, dp in sorted(variantes):
            f.write(f"{CROM}\t{pos}\t.\t{ref}\t{alt}\t{qual}\tPASS\tDP={dp}\n")


comp = [(p, r, a, 200, 40) for p, r, a in compartilhadas]
escrever_vcf(f"{PASTA}/selvagem.vcf", comp)
escrever_vcf(f"{PASTA}/mutante.vcf", comp + novas)

# --- Proteínas "ortólogas" sintéticas de duas MNT (formato >gene|espécie)
AAS = "ACDEFGHIKLMNPQRSTVWY"


def ortologo(prot, ident, sitio=None):
    """Copia a proteína trocando uma fração dos resíduos; opcionalmente fixa o aminoácido de um sítio."""
    novo = [a if random.random() < ident else random.choice(AAS) for a in prot]
    if sitio is not None:
        novo[sitio[0]] = sitio[1]
    return "".join(novo)


def cds_dict(ft):
    return {"ini": ft["ini"], "fim": ft["fim"], "fita": ft["fita"]}


with open(f"{PASTA}/ortologos.fasta", "w") as f:
    for ft in feats:
        cds_seq = genoma[ft["ini"] - 1:ft["fim"]]
        cds_seq = cds_seq if ft["fita"] == "+" else revcomp(cds_seq)
        prot, _ = traduzir(cds_seq)
        sitio_avium = None
        if ft["nome"] == "rpoB":  # M. avium "já tem" o aminoácido que aparece na mutante (demonstração)
            pos, ref, alt = novas[0][:3]
            _, p_mut, diff = aplicar_variante_na_regiao(genoma, cds_dict(ft), pos, ref, alt)
            sitio_avium = (diff, p_mut[diff])
        f.write(f">{ft['nome']}|M. avium\n{ortologo(prot, 0.88, sitio_avium)}\n")
        f.write(f">{ft['nome']}|M. fortuitum\n{ortologo(prot, 0.80)}\n")

# --- FASTQ sintético (qualidade cai no fim da leitura)
with open(f"{PASTA}/leituras.fastq", "w") as f:
    for i in range(3000):
        L = random.randint(100, 150)
        ini = random.randint(0, len(genoma) - L)
        seq = genoma[ini:ini + L]
        quals = []
        for p in range(L):
            q = int(38 - 0.18 * p + random.gauss(0, 2))
            quals.append(chr(max(2, min(40, q)) + 33))
        f.write(f"@leitura_{i}\n{seq}\n+\n{''.join(quals)}\n")

# --- Montagem sintética (3 contigs)
cortes = [0, len(genoma) // 2, int(len(genoma) * 0.8), len(genoma)]
with open(f"{PASTA}/montagem.fasta", "w") as f:
    for k in range(3):
        f.write(f">contig_{k + 1}\n{genoma[cortes[k]:cortes[k + 1]]}\n")

print(f"Dados de teste criados em {PASTA}/ (genoma sintético de {len(genoma)} pb).")
