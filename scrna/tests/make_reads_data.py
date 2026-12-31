#!/usr/bin/env python3
"""Synthetic 10x 3' single-cell reads with planted answers, for the scrna tests (standard library only).

    python3 scrna/tests/make_reads_data.py --out DIR [--cells 60] [--umis 700] [--seed 7]

Writes DIR/genome.fa, DIR/genes.gtf, DIR/fastq/<sample>_S1_L001_R1_001.fastq.gz and _R2_ (10x v3: R1 = 16 bp
barcode + 12 bp UMI; R2 = 90 bp of cDNA, sense strand), DIR/whitelist.txt, DIR/samples.csv, DIR/truth.json and
DIR/reference_profiles.csv (mean expression per planted cell type, for a SingleR reference file) and DIR/lr_pairs.csv
(ligand-receptor pairs among the synthetic genes, for SC12), DIR/bulk_counts.csv + bulk_samples.csv (8 bulk
mixtures of the cell types with known shares, SC15) and DIR/lipids.csv (an extra sample-level layer, SC15).

Design: 6 samples (donors d1-d3, ctrl and stim), 3 cell types (Alpha, Beta, Gamma) x --cells cells each, plus
empty droplets (a few ambient UMIs). Genes (chr1, and chrM for mitochondrial genes), each 3 exons:
  AMARK/BMARK/CMARK 1-40   markers of each cell type
  ISG1-20                  x4 in stim in every cell type                       (pseudobulk DE)
  SPL1-8                   cassette exon 2; SPL1-4: in Alpha stim, exon 2 skipped in 70% of molecules (20% in
                           ctrl and in the other cell types); SPL5-8: 40% everywhere  (splicing, per cell type)
  APA1-8                   two poly(A) sites in the last exon; APA1-4: in Beta stim, 70% use the proximal site
                           (20% elsewhere); APA5-8: 40% everywhere. APA1, APA2, APA5, APA6 on the minus strand  (APA)
  VEL1-10                  unspliced:spliced ratio high in Alpha (being switched on), steady in Beta, low in Gamma
                           (being switched off)                                (RNA velocity: + in Alpha, - in Gamma)
  CXCL12 (Alpha) -> CXCR4 (Beta); CXCL12 x4 in stim. CCL5 (Gamma) -> CCR5 (Alpha), unchanged  (communication)
  GENE1-520                unchanged (enough genes in all for the cell-type step's 500-gene minimum)
Reads: each molecule ends at its poly(A) site; the cDNA fragment starts 60-360 nt upstream (along the transcript)
and R2 reads its first 90 nt. Unspliced molecules (pre-mRNA) are primed inside an intron.
"""
import argparse
import gzip
import json
import os
import random

BASES = "ACGT"
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def rand_seq(rng, n):
    return "".join(rng.choice(BASES) for _ in range(n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--cells", type=int, default=60, help="cells per cell type per sample")
    ap.add_argument("--umis", type=int, default=700, help="mean UMIs per cell")
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--barcodes_from", help="draw the cell barcodes from this whitelist (e.g. 10x's 3M-february-2018.txt), "
                                            "so a run with the real whitelist finds them")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(os.path.join(a.out, "fastq"), exist_ok=True)

    # ---- genes: (name, chrom, strand, exon lengths, intron lengths, pas offsets in last exon, kind) ----
    genes = []
    def add(name, kind, strand="+", exons=(200, 120, 500), introns=(300, 300), pas=None, chrom="chr1"):
        genes.append(dict(name=name, kind=kind, strand=strand, exons=list(exons), introns=list(introns),
                          pas=pas or [exons[-1]], chrom=chrom))
    mt = ["MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-ATP8", "MT-ATP6", "MT-CO3", "MT-ND3", "MT-ND4", "MT-ND5", "MT-CYB"]
    for g in mt:
        add(g, "mito", exons=(300, 100, 300), introns=(1, 1), chrom="chrM")
    for t in "ABC":
        for i in range(1, 41):
            add(f"{t}MARK{i}", "marker_" + t, strand="+" if i % 3 else "-")
    for i in range(1, 21):
        add(f"ISG{i}", "isg")
    for i in range(1, 9):
        add(f"SPL{i}", "spl", exons=(150, 60, 150), introns=(250, 250))
    for i in range(1, 9):
        add(f"APA{i}", "apa", strand="-" if i in (1, 2, 5, 6) else "+", exons=(150, 100, 900), pas=[350, 850])
    for i in range(1, 11):
        add(f"VEL{i}", "vel", exons=(150, 100, 300), introns=(800, 800))
    for g in ("CXCL12", "CXCR4", "CCL5", "CCR5"):
        add(g, "lr")
    for i in range(1, 521):
        add(f"GENE{i}", "null", strand="+" if i % 4 else "-")

    # ---- genome: genes laid out with 400 nt spacers ----
    seqs = {"chr1": [], "chrM": []}
    pos = {"chr1": 0, "chrM": 0}
    gtf = []
    for g in genes:
        c = g["chrom"]
        spacer = rand_seq(rng, 400)
        seqs[c].append(spacer); pos[c] += 400
        parts, coords = [], []                       # transcript-orientation exons/introns
        for k, el in enumerate(g["exons"]):
            parts.append(("exon", rand_seq(rng, el)))
            if k < len(g["introns"]):
                intr = "GT" + rand_seq(rng, g["introns"][k] - 4) + "AG"
                parts.append(("intron", intr))
        tx_seq = "".join(s for _, s in parts)
        plus_seq = tx_seq if g["strand"] == "+" else rc(tx_seq)
        start = pos[c] + 1                           # 1-based genomic start of the gene
        seqs[c].append(plus_seq); pos[c] += len(plus_seq)
        end = start + len(plus_seq) - 1
        # exon genomic coordinates
        off = 0
        ex_coords = []
        for kind, s in parts:
            L = len(s)
            if kind == "exon":
                if g["strand"] == "+":
                    ex_coords.append((start + off, start + off + L - 1))
                else:
                    ex_coords.append((end - off - L + 1, end - off))
            off += L
        g.update(start=start, end=end, parts=parts, tx_seq=tx_seq, ex_coords=ex_coords)
        gid = "ENSG_" + g["name"]
        attr = f'gene_id "{gid}"; gene_name "{g["name"]}"; gene_type "protein_coding";'
        gtf.append(f"{c}\tsyn\tgene\t{start}\t{end}\t.\t{g['strand']}\t.\t{attr}")
        isoforms = [("T1", list(range(len(ex_coords))))]
        if g["kind"] == "spl":
            isoforms.append(("T2", [0, 2]))
        for tid, exs in isoforms:
            tattr = attr + f' transcript_id "{gid}_{tid}"; transcript_type "protein_coding";'
            ec = [ex_coords[k] for k in exs]
            gtf.append(f"{c}\tsyn\ttranscript\t{min(e[0] for e in ec)}\t{max(e[1] for e in ec)}\t.\t{g['strand']}\t.\t{tattr}")
            for n, (s0, e0) in enumerate(ec, 1):
                gtf.append(f"{c}\tsyn\texon\t{s0}\t{e0}\t.\t{g['strand']}\t.\t{tattr} exon_number \"{n}\";")
    for c in seqs:
        seqs[c].append(rand_seq(rng, 400))
    with open(os.path.join(a.out, "genome.fa"), "w") as f:
        for c, parts in seqs.items():
            s = "".join(parts)
            f.write(f">{c}\n")
            for i in range(0, len(s), 80):
                f.write(s[i:i + 80] + "\n")
    with open(os.path.join(a.out, "genes.gtf"), "w") as f:
        f.write("\n".join(gtf) + "\n")

    # ---- expression model ----
    def weight(g, ct, cond):
        k = g["kind"]
        w = 1.0
        if k == "mito":
            w = 2.0
        elif k.startswith("marker_"):
            w = 12.0 if k.endswith(ct) else 0.15
        elif k == "isg":
            w = 2.0 * (4 if cond == "stim" else 1)
        elif k == "lr":
            w = {"CXCL12": 6.0 if ct == "A" else 0.2, "CXCR4": 6.0 if ct == "B" else 0.2,
                 "CCL5": 6.0 if ct == "C" else 0.2, "CCR5": 6.0 if ct == "A" else 0.2}[g["name"]]
            if g["name"] == "CXCL12" and cond == "stim":
                w *= 4
        elif k in ("spl", "apa"):
            w = 4.0
        elif k == "vel":
            w = 5.0
        return w

    def unspliced_frac(g, ct):
        if g["kind"] == "vel":
            return {"A": 0.6, "B": 0.25, "C": 0.05}[ct]
        return 0.12

    def skip_frac(g, ct, cond):
        i = int(g["name"][3:])
        if i <= 4:
            return 0.7 if (ct == "A" and cond == "stim") else 0.2
        return 0.4

    def prox_frac(g, ct, cond):
        i = int(g["name"][3:])
        if i <= 4:
            return 0.7 if (ct == "B" and cond == "stim") else 0.2
        return 0.4

    def molecule_read(g, ct, cond):
        """R2 sequence (sense strand) of one molecule of gene g."""
        parts = g["parts"]
        if g["kind"] != "mito" and rng.random() < unspliced_frac(g, ct):
            # pre-mRNA primed at an A-rich stretch inside an intron: the fragment ends there
            pre = "".join(s for _, s in parts)
            introns, off = [], 0
            for kind, s in parts:
                if kind == "intron":
                    introns.append((off, off + len(s)))
                off += len(s)
            i0, i1 = rng.choice(introns)
            end = rng.randint(i0 + 100, i1) if i1 - i0 > 120 else i1
            L = rng.randint(60, 360)
            st = max(0, end - L)
            return pre[st:st + 90]
        exs = [s for kind, s in parts if kind == "exon"]
        if g["kind"] == "spl" and rng.random() < skip_frac(g, ct, cond):
            exs = [exs[0], exs[2]]
        tx = "".join(exs)
        pas_last = g["pas"]
        if g["kind"] == "apa":
            p = pas_last[0] if rng.random() < prox_frac(g, ct, cond) else pas_last[1]
        else:
            p = pas_last[-1]
        end = len(tx) - len(exs[-1]) + p
        L = rng.randint(60, 360)
        st = max(0, end - L)
        r = tx[st:st + 90]
        return r if len(r) >= 40 else tx[max(0, end - 90):end]

    samples = [(f"{d}_{c}", d, c) for d in ("d1", "d2", "d3") for c in ("ctrl", "stim")]
    used_bc = set()
    pool = None
    if a.barcodes_from:
        with open(a.barcodes_from) as f:
            pool = [l.strip() for l in f if l.strip()]
        rng.shuffle(pool)
    def new_bc():
        while True:
            b = pool.pop() if pool else rand_seq(rng, 16)
            if b not in used_bc:
                used_bc.add(b)
                return b
    whitelist = []
    truth_cells = {}
    gene_w_cache = {}
    for sid, donor, cond in samples:
        r1 = gzip.open(os.path.join(a.out, "fastq", f"{sid}_S1_L001_R1_001.fastq.gz"), "wt", compresslevel=1)
        r2 = gzip.open(os.path.join(a.out, "fastq", f"{sid}_S1_L001_R2_001.fastq.gz"), "wt", compresslevel=1)
        n = 0
        def write(bc, umi, seq):
            nonlocal n
            n += 1
            seq = seq[:90]
            r1.write(f"@r{n}\n{bc}{umi}\n+\n{'F' * 28}\n")
            r2.write(f"@r{n}\n{seq}\n+\n{'F' * len(seq)}\n")
        cells = []
        for ct in "ABC":
            key = (ct, cond)
            if key not in gene_w_cache:
                ws = [weight(g, ct, cond) for g in genes]
                tot = sum(ws)
                gene_w_cache[key] = [w / tot for w in ws]
            probs = gene_w_cache[key]
            for _ in range(a.cells):
                bc = new_bc(); whitelist.append(bc)
                cells.append((bc, ct))
                n_umi = max(200, int(rng.gauss(a.umis, a.umis * 0.2)))
                picks = rng.choices(range(len(genes)), weights=probs, k=n_umi)
                for gi in picks:
                    umi = rand_seq(rng, 12)
                    seq = molecule_read(genes[gi], ct, cond)
                    for _ in range(1 + (rng.random() < 0.3)):     # some PCR duplicates
                        write(bc, umi, seq)
        # empty droplets: ambient RNA, a few UMIs each
        amb = gene_w_cache[("A", cond)]
        for _ in range(1500):
            bc = new_bc(); whitelist.append(bc)
            for gi in rng.choices(range(len(genes)), weights=amb, k=rng.randint(1, 8)):
                write(bc, rand_seq(rng, 12), molecule_read(genes[gi], "A", cond))
        r1.close(); r2.close()
        truth_cells[sid] = {bc: {"A": "Alpha cells", "B": "Beta cells", "C": "Gamma cells"}[ct] for bc, ct in cells}
    for _ in range(5000):
        whitelist.append(new_bc())
    rng.shuffle(whitelist)
    with open(os.path.join(a.out, "whitelist.txt"), "w") as f:
        f.write("\n".join(whitelist) + "\n")
    with open(os.path.join(a.out, "samples.csv"), "w") as f:
        f.write("sample,condition,donor\n")
        for sid, d, c in samples:
            f.write(f"{sid},{c},{d}\n")
    # reference profiles (expected share of UMIs per gene and cell type, ctrl) for SingleR
    with open(os.path.join(a.out, "reference_profiles.csv"), "w") as f:
        f.write("gene,Alpha cells,Beta cells,Gamma cells\n")
        for i, g in enumerate(genes):
            f.write(g["name"] + "," + ",".join(f"{gene_w_cache[(t, 'ctrl')][i] * 1e4:.4f}" for t in "ABC") + "\n")
    # a small ligand-receptor resource for the tests (the synthetic genome has few of LIANA's real genes)
    with open(os.path.join(a.out, "lr_pairs.csv"), "w") as f:
        f.write("ligand,receptor\nCXCL12,CXCR4\nCCL5,CCR5\n")
        for i in range(1, 9):
            f.write(f"AMARK{i},BMARK{i}\nBMARK{i + 10},CMARK{i + 10}\nCMARK{i + 20},AMARK{i + 20}\n")
    # bulk RNA-seq mixtures of the three cell types with known shares (gene IDs, as the main pipeline writes them),
    # and an extra sample-level layer ("lipids") with 10 of 40 features higher in stim
    bulk_props = {}
    with open(os.path.join(a.out, "bulk_counts.csv"), "w") as f, open(os.path.join(a.out, "bulk_samples.csv"), "w") as fs:
        names = [f"bulk{i}" for i in range(1, 9)]
        fs.write("sample,condition\n")
        mixes = []
        for k, nm in enumerate(names):
            w = [rng.random() + 0.2 for _ in range(3)]
            if k >= 4:
                w[2] *= 2.5                               # more Gamma cells in the bulk "stim" samples
            t = sum(w); w = [x / t for x in w]
            bulk_props[nm] = dict(zip(["Alpha cells", "Beta cells", "Gamma cells"], w))
            mixes.append(w)
            fs.write(f"{nm},{'stim' if k >= 4 else 'ctrl'}\n")
        f.write("gene_id," + ",".join(names) + "\n")
        for i, g in enumerate(genes):
            vals = []
            for w in mixes:
                lam = sum(w[j] * gene_w_cache[(t, "ctrl")][i] for j, t in enumerate("ABC")) * 2e7
                vals.append(str(int(rng.gauss(lam, (lam + 1) ** 0.5 * 1.1)) if lam > 0 else 0))
            f.write("ENSG_" + g["name"] + "," + ",".join(v if not v.startswith("-") else "0" for v in vals) + "\n")
    with open(os.path.join(a.out, "lipids.csv"), "w") as f:
        f.write("feature," + ",".join(sid for sid, _, _ in samples) + "\n")
        for i in range(1, 41):
            row = []
            for sid, d, c in samples:
                v = rng.gauss(10, 0.3) + (1.5 if (i <= 10 and c == "stim") else 0) + {"d1": 0.0, "d2": 0.2, "d3": -0.2}[d]
                row.append(f"{v:.3f}")
            f.write(f"LIPID{i}," + ",".join(row) + "\n")
    truth = {"cells": truth_cells, "bulk_cell_shares": bulk_props, "lipids_up": [f"LIPID{i}" for i in range(1, 11)],
             "de_all_types": [f"ISG{i}" for i in range(1, 21)], "de_alpha_only": ["CXCL12"],
             "splicing_alpha": [f"SPL{i}" for i in range(1, 5)], "splicing_null": [f"SPL{i}" for i in range(5, 9)],
             "apa_beta": [f"APA{i}" for i in range(1, 5)], "apa_null": [f"APA{i}" for i in range(5, 9)],
             "velocity_genes": [f"VEL{i}" for i in range(1, 11)], "velocity_sign": {"Alpha cells": 1, "Gamma cells": -1},
             "interaction_up": {"source": "Alpha cells", "target": "Beta cells", "ligand": "CXCL12", "receptor": "CXCR4"},
             "interaction_same": {"source": "Gamma cells", "target": "Alpha cells", "ligand": "CCL5", "receptor": "CCR5"}}
    with open(os.path.join(a.out, "truth.json"), "w") as f:
        json.dump(truth, f)
    print(f"Wrote {len(samples)} samples, {3 * a.cells} cells each, {len(genes)} genes to {a.out}")


if __name__ == "__main__":
    main()
