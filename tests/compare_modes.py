#!/usr/bin/env python3
"""Compare DRIMSeq results from the count-BED input and the count-matrix input.

PAS IDs differ between the two (atlas names vs chr:pos:strand), so sites are matched on
chr, start, end and strand. Fails if the significant sets or adjusted p-values disagree.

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


def sig(r):
    return float(r["twostep_feature_padj"]) <= 0.05 and abs(float(r["change_in_usage"])) >= 0.1


sa = {k for k in a if sig(a[k])}
sb = {k for k in b if sig(b[k])}
jacc = len(sa & sb) / max(1, len(sa | sb))
print(f"significant: BED mode {len(sa)}, matrix mode {len(sb)}, shared {len(sa & sb)}, Jaccard {jacc:.3f}")
diff_usage = max(abs(float(a[k]["change_in_usage"]) - float(b[k]["change_in_usage"])) for k in common)
lp = [(-math.log10(max(float(a[k]["twostep_feature_padj"]), 1e-300)),
       -math.log10(max(float(b[k]["twostep_feature_padj"]), 1e-300))) for k in common]
n = len(lp)
mx = sum(x for x, _ in lp) / n
my = sum(y for _, y in lp) / n
cov = sum((x - mx) * (y - my) for x, y in lp)
r = cov / math.sqrt(sum((x - mx) ** 2 for x, _ in lp) * sum((y - my) ** 2 for _, y in lp))
print(f"max |difference| in change_in_usage {diff_usage:.2e}; correlation of -log10 padj {r:.4f}")
ok = len(common) >= 0.99 * max(len(a), len(b)) and jacc >= 0.95 and diff_usage < 1e-6 and r >= 0.99
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
