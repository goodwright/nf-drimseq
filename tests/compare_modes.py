#!/usr/bin/env python3
"""Compare DRIMSeq results from the count-BED input and the count-matrix input.

PAS IDs differ between the two (atlas names vs chr:pos:strand), so sites are matched on
chr, start, end and strand. The two runs are not bit-identical: the PAS order within each
gene differs with the IDs, which changes DRIMSeq's numerical optimisation slightly (on the
bundled data: usage change within 4e-4, 1,905 of 1,907 significant PAS shared, one gene
whose fit failed in one run only). Fails if the agreement is worse than that.

Usage: compare_modes.py <bed_mode_all_sites.csv> <matrix_mode_all_sites.csv>
"""
import csv
import math
import sys


def load(p):
    with open(p) as fh:
        return {(r["chr"], r["start"], r["end"], r["strand"]): r for r in csv.DictReader(fh)}


a, b = load(sys.argv[1]), load(sys.argv[2])
common = a.keys() & b.keys()
print(f"sites: BED mode {len(a)}, matrix mode {len(b)}, shared {len(common)}")


def num(x):
    return float("nan") if x in ("NA", "") else float(x)


def sig(r):
    p, d = num(r["twostep_feature_padj"]), num(r["change_in_usage"])
    return p <= 0.05 and abs(d) >= 0.1  # False for NaN


def same(x, y, tol):
    return (math.isnan(x) and math.isnan(y)) or abs(x - y) <= tol


sa = {k for k in a if sig(a[k])}
sb = {k for k in b if sig(b[k])}
jacc = len(sa & sb) / max(1, len(sa | sb))
print(f"significant: BED mode {len(sa)}, matrix mode {len(sb)}, shared {len(sa & sb)}, Jaccard {jacc:.3f}")
def one_na(k, col):
    return math.isnan(num(a[k][col])) != math.isnan(num(b[k][col]))


# NA in one run only: a gene whose fit failed in that run
na_mismatch = sum(one_na(k, "twostep_feature_padj") or one_na(k, "change_in_usage") for k in common)
usage_mismatch = sum(not one_na(k, "change_in_usage") and
                     not same(num(a[k]["change_in_usage"]), num(b[k]["change_in_usage"]), 1e-3)
                     for k in common)
pairs = [(num(a[k]["twostep_feature_padj"]), num(b[k]["twostep_feature_padj"])) for k in common]
lp = [(-math.log10(max(x, 1e-300)), -math.log10(max(y, 1e-300))) for x, y in pairs
      if not (math.isnan(x) or math.isnan(y))]
n = len(lp)
mx = sum(x for x, _ in lp) / n
my = sum(y for _, y in lp) / n
cov = sum((x - mx) * (y - my) for x, y in lp)
r = cov / math.sqrt(sum((x - mx) ** 2 for x, _ in lp) * sum((y - my) ** 2 for _, y in lp))
print(f"sites with a different change_in_usage (>1e-3): {usage_mismatch}; NA padj in one mode only: {na_mismatch}")
print(f"correlation of -log10 padj over {n} sites with padj in both: {r:.4f}")
ok = (len(common) >= 0.99 * max(len(a), len(b)) and jacc >= 0.99 and usage_mismatch == 0
      and na_mismatch <= 0.001 * n and r >= 0.999)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
