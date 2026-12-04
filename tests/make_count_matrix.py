#!/usr/bin/env python3
"""Build a QuantSeq-style PAS x sample count matrix (apa.pas_counts.tsv) from count BEDs.

Mirrors bin/apa_quantify.R of the QuantSeq pipeline (goodwright/nf-quantseq): pas_id is
chr:pos:strand with pos the cluster 3' end, then the annotation columns, then one column
per sample, rows ordered by chr and start.

Usage: make_count_matrix.py <counts_dir> <suffix> <out.tsv>
"""
import csv
import glob
import os
import sys

counts_dir, suffix, out = sys.argv[1:4]
files = sorted(glob.glob(os.path.join(counts_dir, "*" + suffix)))
samples = [os.path.basename(f)[: -len(suffix)] for f in files]
rows = {}
for s, f in zip(samples, files):
    with open(f) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            chrom, start, end, strand = c[0], int(c[1]), int(c[2]), c[5]
            pos = end if strand == "+" else start + 1
            key = (f"{chrom}:{pos}:{strand}", chrom, start, end, strand, pos, c[6], c[7], c[8])
            rows.setdefault(key, {})[s] = rows.get(key, {}).get(s, 0) + int(c[9])
with open(out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["pas_id", "chr", "start", "end", "strand", "pas_pos", "gene_id", "gene_name", "region"] + samples)
    for key in sorted(rows, key=lambda k: (k[1], k[2])):
        w.writerow(list(key) + [rows[key].get(s, 0) for s in samples])
print(f"{len(rows)} PAS x {len(samples)} samples -> {out}")
