#!/usr/bin/env python3
import os, csv
from collections import defaultdict

BASE = os.path.expanduser("~/FinalProject")
EGG = os.path.join(BASE, "eggNOG")
OUT = os.path.join(BASE, "verified_tables")
os.makedirs(OUT, exist_ok=True)

GENOMES = ["HCDSEM", "HCTETUND1", "HCTETUND2", "MAGTDC", "SMDSEM", "SMTETUND"]

# 1. Load cog-20.def.tab (latin-1 avoids NCBI encoding errors)
cog_def = {}
with open(os.path.join(EGG, "cog-20.def.tab"), encoding="latin-1") as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 4:
            cog_def[parts[0]] = {
                "cat": parts[1],
                "desc": parts[2],
                "gene": parts[3] if parts[3] else parts[0]
            }

# 2. Parse all 6 raw .emapper.annotations files
genome_rows = {}
for g in GENOMES:
    rows = []
    path = os.path.join(EGG, f"{g}.emapper.annotations")
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 14:
                continue
            cog_id = cols[7].strip()
            pref = cols[8].strip()
            ko = cols[11].strip()
            mods = cols[13].strip()
            info = cog_def.get(cog_id, {"cat": "-", "desc": "", "gene": pref})
            rows.append({
                "query": cols[0],
                "cog_id": cog_id,
                "cog_cat": info["cat"],
                "cog_gene": info["gene"],
                "cog_desc": info["desc"],
                "pref_name": pref,
                "ko": ko,
                "modules": [] if mods in ("-", "") else [m.strip() for m in mods.split(",") if m.strip()]
            })
    genome_rows[g] = rows

# ---------------------------------------------------------
# TABLE A: COG Functional Categories (properly splitting multi-letter COGs)
# ---------------------------------------------------------
all_letters = set()
counts_all = {g: defaultdict(int) for g in GENOMES}
counts_uniq_cog = {g: defaultdict(set) for g in GENOMES}

for g in GENOMES:
    for r in genome_rows[g]:
        cat = r["cog_cat"]
        if cat in ("-", ""):
            continue
        for ch in cat:
            all_letters.add(ch)
            counts_all[g][ch] += 1
            counts_uniq_cog[g][ch].add(r["cog_id"])

letters_sorted = sorted(all_letters)
with open(os.path.join(OUT, "cog_categories_long.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Genome", "COG_Letter", "Protein_Hits", "Pct_All", "Pct_NoJ", "Unique_COGs", "Pct_Unique_All", "Pct_Unique_NoJ"])
    for g in GENOMES:
        tot_all = sum(counts_all[g].values())
        tot_noj = sum(v for k, v in counts_all[g].items() if k != "J")
        utot_all = sum(len(v) for v in counts_uniq_cog[g].values())
        utot_noj = sum(len(v) for k, v in counts_uniq_cog[g].items() if k != "J")
        for ch in letters_sorted:
            c = counts_all[g][ch]
            u = len(counts_uniq_cog[g][ch])
            w.writerow([
                g, ch, c,
                round(100 * c / tot_all, 2) if tot_all else 0,
                round(100 * c / tot_noj, 2) if (tot_noj and ch != "J") else 0,
                u,
                round(100 * u / utot_all, 2) if utot_all else 0,
                round(100 * u / utot_noj, 2) if (utot_noj and ch != "J") else 0,
            ])

# ---------------------------------------------------------
# TABLE B: KEGG Target Modules (All 10 Essential AAs + Chorismate + B12 + Cofactors)
# Counts UNIQUE KO assignments per module (avoids MAGTDC multi-circle inflation)
# AND includes HCTETUND_combined (union of HCTETUND1 + HCTETUND2)
# ---------------------------------------------------------
TARGET_MODULES = [
    ("Karelsulcia Essential AA", "M00016", "Lysine biosynthesis (DAP)"),
    ("Karelsulcia Essential AA", "M00018", "Threonine biosynthesis"),
    ("Karelsulcia Essential AA", "M00019", "Valine/Isoleucine biosynthesis"),
    ("Karelsulcia Essential AA", "M00570", "Isoleucine biosynthesis (from Thr)"),
    ("Karelsulcia Essential AA", "M00432", "Leucine biosynthesis"),
    ("Karelsulcia Essential AA", "M00022", "Shikimate/Chorismate (Trp/Phe precursor)"),
    ("Karelsulcia Essential AA", "M00023", "Tryptophan biosynthesis"),
    ("Karelsulcia Essential AA", "M00024", "Phenylalanine biosynthesis"),
    ("Karelsulcia Essential AA", "M00028", "Ornithine biosynthesis (Arg part 1)"),
    ("Karelsulcia Essential AA", "M00845", "Arginine biosynthesis (from Glu)"),
    ("Karelsulcia Essential AA", "M00844", "Arginine biosynthesis (Orn -> Arg)"),
    ("Shared / Collaborative AA", "M00017", "Methionine biosynthesis"),
    ("Hodgkinia Essential AA", "M00026", "Histidine biosynthesis"),
    ("Hodgkinia Vitamin B12", "M00122", "Cobalamin (cobinamide -> B12)"),
    ("Hodgkinia Vitamin B12", "M00924", "Cobalamin (anaerobic)"),
    ("Hodgkinia Vitamin B12", "M00925", "Cobalamin (aerobic)"),
    ("Other Cofactors", "M00125", "Riboflavin (B2)"),
    ("Other Cofactors", "M00126", "Tetrahydrofolate (B9)"),
    ("Other Cofactors", "M00119", "Pantothenate (B5)"),
    ("Other Cofactors", "M00121", "Heme biosynthesis"),
]

mod_kos = {g: defaultdict(set) for g in GENOMES}
mod_genes = {g: defaultdict(set) for g in GENOMES}
for g in GENOMES:
    for r in genome_rows[g]:
        if r["ko"] in ("-", ""):
            continue
        label = r["pref_name"] if r["pref_name"] not in ("-", "") else r["cog_gene"]
        for m in r["modules"]:
            mod_kos[g][m].add(r["ko"])
            mod_genes[g][m].add(label)

print("=== VERIFIED KEGG MODULES (Unique KO-steps per module) ===")
header = ["Category", "Module_ID", "Module_Name", "HCDSEM", "HCTETUND1", "HCTETUND2", "HCTETUND_Union", "MAGTDC", "SMDSEM", "SMTETUND"]
print("\t".join(header))
with open(os.path.join(OUT, "kegg_modules_verified.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(header)
    for cat, mid, mname in TARGET_MODULES:
        union_tet = mod_kos["HCTETUND1"][mid] | mod_kos["HCTETUND2"][mid]
        row = [
            cat, mid, mname,
            len(mod_kos["HCDSEM"][mid]),
            len(mod_kos["HCTETUND1"][mid]),
            len(mod_kos["HCTETUND2"][mid]),
            len(union_tet),
            len(mod_kos["MAGTDC"][mid]),
            len(mod_kos["SMDSEM"][mid]),
            len(mod_kos["SMTETUND"][mid]),
        ]
        w.writerow(row)
        print("\t".join(map(str, row)))

# ---------------------------------------------------------
# TABLE C: ALL COG Class L Genes (including multi-letter like DL, JLK)
# ---------------------------------------------------------
classL_meta = {}
classL_counts = defaultdict(lambda: defaultdict(int))
for g in GENOMES:
    for r in genome_rows[g]:
        if "L" in r["cog_cat"]:
            cid = r["cog_id"]
            if cid not in classL_meta:
                gene = r["pref_name"] if r["pref_name"] not in ("-", "") else r["cog_gene"]
                classL_meta[cid] = (gene, r["cog_cat"], r["ko"], r["cog_desc"])
            classL_counts[cid][g] += 1

print("\n=== VERIFIED CLASS L GENES (All hits with 'L' in COG category) ===")
l_hdr = ["COG_ID", "Gene", "COG_Cat", "KEGG_ko", "HCDSEM", "HCTETUND1", "HCTETUND2", "MAGTDC", "SMDSEM", "SMTETUND", "Description"]
print("\t".join(l_hdr))
with open(os.path.join(OUT, "class_L_verified.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(l_hdr)
    for cid in sorted(classL_meta, key=lambda x: classL_meta[x][0].lower()):
        gene, cat, ko, desc = classL_meta[cid]
        row = [cid, gene, cat, ko] + [classL_counts[cid][g] for g in GENOMES] + [desc]
        w.writerow(row)
        print("\t".join(map(str, row)))

# ---------------------------------------------------------
# TABLE D: Combined RBH Percent Identity (Results 1)
# ---------------------------------------------------------
rbh_files = [
    ("Comp1_HC_vs_SM_dsem", os.path.join(BASE, "comparison1/shared_RBH.tsv")),
    ("Comp2_HC_dsem_vs_tetund", os.path.join(BASE, "comparison2/shared_RBH.tsv")),
    ("Comp3_SM_dsem_vs_tetund", os.path.join(BASE, "comparison3/shared_RBH.tsv")),
]
print("\n=== VERIFIED RBH PERCENT IDENTITY SUMMARY ===")
with open(os.path.join(OUT, "rbh_pid_combined.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Comparison", "Query", "Subject", "Percent_Identity"])
    for label, path in rbh_files:
        pids = []
        with open(path) as rf:
            for line in rf:
                if not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                pid = float(cols[2])
                pids.append(pid)
                w.writerow([label, cols[0], cols[1], pid])
        pids.sort()
        n = len(pids)
        med = pids[n//2] if n % 2 else (pids[n//2 - 1] + pids[n//2]) / 2
        mean = sum(pids) / n if n else 0
        print(f"{label:26s} n={n:3d}  mean={mean:5.2f}%  median={med:5.2f}%  min={min(pids):5.2f}%  max={max(pids):5.2f}%")

print("\nSaved verified tables to:", OUT)
