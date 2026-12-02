#!/usr/bin/env python3
import os, csv, math, subprocess, statistics
from collections import defaultdict

BASE = os.path.expanduser("~/FinalProject")
HC   = f"{BASE}/proteins/HCDSEM.faa"
MAG  = f"{BASE}/magtdc_cds/ncbi_dataset/data/GCA_002774925.1/protein.faa"
OUT  = f"{BASE}/verified_tables"

# 1. BLASTp MAGTDC proteins -> HCDSEM (assign each MAGTDC protein to its best HCDSEM ortholog)
out = subprocess.check_output(
    ["blastp", "-query", MAG, "-subject", HC, "-evalue", "1e-5",
     "-outfmt", "6 qseqid sseqid pident length qlen slen evalue bitscore"], text=True
)
mag_best_hc = {}
for l in out.splitlines():
    c = l.split("\t")
    q, s = c[0], c[1]
    pid, alen, qlen, slen, ev, bits = float(c[2]), int(c[3]), int(c[4]), int(c[5]), float(c[6]), float(c[7])
    if alen / min(qlen, slen) >= 0.40 or ev <= 1e-10:
        if q not in mag_best_hc or bits > mag_best_hc[q][2]:
            mag_best_hc[q] = (s, pid, bits)

# Group MAGTDC proteins by HCDSEM ortholog -> count copies & best % identity
hc_to_mag = defaultdict(list)
for mag_id, (hc_id, pid, bits) in mag_best_hc.items():
    hc_to_mag[hc_id].append((pid, bits, mag_id))

# Load T. undata copy status + combine into one tidy two-species table
rows = []
tet_sc, tet_mc = [], []
with open(f"{OUT}/tetund_copy_status.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        st = "Multi-copy" if r["Copy_Status"] == "Two-copy" else "Single-copy"
        p = float(r["Best_Pident"])
        copies = 2 if st == "Multi-copy" else 1
        rows.append(["T. undata (2-circle)", r["HCDSEM_ID"], r["Gene_Name"], r["COG_Cat"], st, copies, p])
        (tet_mc if st == "Multi-copy" else tet_sc).append(p)

mag_sc, mag_mc = [], []
for hc_id, hits in sorted(hc_to_mag.items()):
    copies = len(hits)
    best_p = max(x[0] for x in hits)
    st = "Multi-copy" if copies >= 2 else "Single-copy"
    rows.append(["M. tredecim (27-circle)", hc_id, "-", "-", st, copies, round(best_p, 2)])
    (mag_mc if st == "Multi-copy" else mag_sc).append(best_p)

with open(f"{OUT}/copy_status_both_species.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Species", "HCDSEM_ID", "Gene_Name", "COG_Cat", "Copy_Status", "Copy_Count", "Best_Pident"])
    w.writerows(rows)

def mwu(x, y):
    vals = sorted([(v, 0) for v in x] + [(v, 1) for v in y])
    ranks, i, n, tc = [0.0]*len(vals), 0, len(vals), 0.0
    while i < n:
        j = i
        while j < n and vals[j][0] == vals[i][0]: j += 1
        avg = (i + j + 1) / 2.0
        for k in range(i, j): ranks[k] = avg
        t = j - i; tc += t**3 - t; i = j
    n1, n2 = len(x), len(y)
    r1 = sum(r for r, (_, g) in zip(ranks, vals) if g == 0)
    u1 = r1 - n1*(n1+1)/2.0
    sd = math.sqrt((n1*n2/12.0) * ((n1+n2+1) - tc/((n1+n2)*(n1+n2-1))))
    z = abs(u1 - n1*n2/2.0) / sd if sd else 0
    return z, math.erfc(z / math.sqrt(2.0))

z1, p1 = mwu(tet_mc, tet_sc)
z2, p2 = mwu(mag_mc, mag_sc)
print(f"T. undata   (2-circle):  Multi-copy (n={len(tet_mc):2d}) med={statistics.median(tet_mc):.2f}% | Single-copy (n={len(tet_sc):2d}) med={statistics.median(tet_sc):.2f}% | MWU z={z1:.2f}, p={p1:.2e}")
print(f"M. tredecim (27-circle): Multi-copy (n={len(mag_mc):2d}) med={statistics.median(mag_mc):.2f}% | Single-copy (n={len(mag_sc):2d}) med={statistics.median(mag_sc):.2f}% | MWU z={z2:.2f}, p={p2:.2e}")
print("Saved:", f"{OUT}/copy_status_both_species.tsv")
