#!/usr/bin/env python3
import os, re, json, csv, math, tempfile, subprocess, statistics
from collections import defaultdict

BASE = os.path.expanduser("~/FinalProject")
MAGD = os.path.join(BASE, "magtdc_cds/ncbi_dataset/data/GCA_002774925.1")
RPT  = os.path.join(BASE, "magtdc_cds/ncbi_dataset/data/assembly_data_report.jsonl")
OUT  = os.path.join(BASE, "verified_tables")

# 1. Print official NCBI metadata for GCA_002774925.1
print("=== OFFICIAL NCBI ASSEMBLY STATS (GCA_002774925.1) ===")
with open(RPT) as f:
    meta = json.loads(f.readline())
stats = meta.get("assemblyStats", {})
info  = meta.get("assemblyInfo", {})
print("Organism:       ", meta.get("organism", {}).get("organismName"))
print("Assembly Level: ", info.get("assemblyLevel"))
print("Total Length:   ", stats.get("totalSequenceLength"), "bp")
print("Contigs/Circles:", stats.get("numberOfContigs"), "| Chromosomes/Replicons:", stats.get("totalNumberOfChromosomes"))
print("GC Percent:     ", stats.get("gcPercent"))

# 2. Load MAGTDC protein.faa and cds_from_genomic.fna matched by protein_id
def read_faa(path):
    d, cur = {}, None
    with open(path) as f:
        for l in f:
            l = l.strip()
            if l.startswith(">"):
                cur = l[1:].split()[0]
                d[cur] = []
            elif cur:
                d[cur].append(l)
    return {k: "".join(v).rstrip("*") for k, v in d.items()}

mag_faa = read_faa(os.path.join(MAGD, "protein.faa"))
mag_dna, mag_gene, mag_contig = {}, {}, {}
cur_pid = None
with open(os.path.join(MAGD, "cds_from_genomic.fna")) as f:
    for l in f:
        l = l.strip()
        if l.startswith(">"):
            mp = re.search(r"\[protein_id=([^\]]+)\]", l)
            mg = re.search(r"\[gene=([^\]]+)\]", l)
            mc = re.match(r">lcl\|([^_\s]+)", l)
            cur_pid = mp.group(1) if mp else None
            if cur_pid:
                mag_dna[cur_pid] = []
                mag_gene[cur_pid] = mg.group(1) if mg else "-"
                mag_contig[cur_pid] = mc.group(1) if mc else ""
        elif cur_pid:
            mag_dna[cur_pid].append(l.upper())

mag_dna = {k: "".join(v) for k, v in mag_dna.items()}
# Strip terminal stop codon (Code 4: TAA, TAG only! TGA is Trp!)
for k in list(mag_dna):
    s = mag_dna[k]
    if len(s) >= 6 and len(s) % 3 == 0 and s[-3:] in ("TAA", "TAG"):
        s = s[:-3]
    if len(s) >= 30 and len(s) % 3 == 0 and k in mag_faa:
        mag_dna[k] = s
    else:
        del mag_dna[k]

print(f"Matched {len(mag_dna)} MAGTDC CDS DNA <-> FAA pairs (across {len(set(mag_contig.values()))} unique contigs)")

# 3. Cluster MAGTDC proteins into gene families via all-vs-all blastp (excluding self-hits)
pfaa_path = os.path.join(MAGD, "protein.faa")
out_b = subprocess.check_output(
    ["blastp", "-query", pfaa_path, "-subject", pfaa_path, "-evalue", "1e-10",
     "-outfmt", "6 qseqid sseqid pident length qlen slen evalue bitscore"], text=True
)
# Build connected components (gene families) for distinct-locus paralogs with >=40% coverage
parent = {}
def find(x):
    while parent.setdefault(x, x) != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
def union(a, b):
    ra, rb = find(a), find(b)
    if ra != rb: parent[ra] = rb

pair_best = {}
for l in out_b.splitlines():
    c = l.split("\t")
    q, s = c[0], c[1]
    if q == s or q not in mag_dna or s not in mag_dna:
        continue
    pid, alen, qlen, slen, bits = float(c[2]), int(c[3]), int(c[4]), int(c[5]), float(c[7])
    if alen / min(qlen, slen) < 0.50:
        continue
    union(q, s)
    key = tuple(sorted((q, s)))
    if key not in pair_best or bits > pair_best[key][1]:
        pair_best[key] = (pid, bits)

# Group into gene families; pick ONE closest paralog pair per gene family (avoids pseudoreplication!)
fam_pairs = defaultdict(list)
for (a, b), (pid, bits) in pair_best.items():
    # Exclude 100% identical DNA copies (assembly duplicates)
    if mag_dna[a] == mag_dna[b]:
        continue
    fam_pairs[find(a)].append((pid, bits, a, b))

rep_pairs = []
for fam, plist in fam_pairs.items():
    # Pick highest-bitscore distinct paralog pair representing this multi-copy gene family
    plist.sort(key=lambda x: (-x[1], -x[0]))
    pid, bits, a, b = plist[0]
    rep_pairs.append((a, b, pid))

print(f"Found {len(rep_pairs)} distinct multi-copy gene families across M. tredecim circles")

# 4. Run mafft -> pal2nal.pl (Code 4) -> PAML yn00
def calc_yn00_code4(aa1, aa2, dna1, dna2):
    with tempfile.TemporaryDirectory() as td:
        p_in, p_aln, n_in = os.path.join(td,"p.faa"), os.path.join(td,"p.aln"), os.path.join(td,"n.fna")
        paml, ctl, yout = os.path.join(td,"c.paml"), os.path.join(td,"yn.ctl"), os.path.join(td,"yn.out")
        with open(p_in, "w") as f: f.write(f">s1\n{aa1}\n>s2\n{aa2}\n")
        with open(n_in, "w") as f: f.write(f">s1\n{dna1}\n>s2\n{dna2}\n")
        aln = subprocess.run(["mafft", "--quiet", "--auto", p_in], capture_output=True, text=True)
        if aln.returncode != 0 or not aln.stdout.strip(): return None
        with open(p_aln, "w") as f: f.write(aln.stdout)
        p2n = subprocess.run(["pal2nal.pl", p_aln, n_in, "-output", "paml", "-nogap", "-codontable", "4"], capture_output=True, text=True)
        if p2n.returncode != 0 or len(p2n.stdout.strip().splitlines()) < 3: return None
        with open(paml, "w") as f: f.write(p2n.stdout)
        with open(ctl, "w") as f:
            f.write(f"seqfile = {paml}\noutfile = {yout}\nverbose = 0\nicode = 3\nweighting = 0\ncommonf3x4 = 0\n")
        yn = subprocess.run(["yn00", ctl], cwd=td, capture_output=True, text=True)
        if yn.returncode != 0 or not os.path.exists(yout): return None
        with open(yout) as f: ytext = f.read()
        m = re.search(r"\(B\) Yang & Nielsen \(2000\) method.*?seq\.\s+seq\..*?\n\s*\d+\s+\d+\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+\+-\s+[\d.\-]+\s+([\d.\-]+)", ytext, re.S)
        if not m: return None
        return float(m.group(6)), float(m.group(7)), float(m.group(5))

# Also load previous dnds_results.tsv and combine
all_rows = []
with open(os.path.join(OUT, "dnds_results.tsv")) as f:
    r = csv.reader(f, delimiter="\t")
    hdr = next(r)
    all_rows.extend(r)

mag_unsat = []
mag_total = 0
for a, b, pid in rep_pairs:
    res = calc_yn00_code4(mag_faa[a], mag_faa[b], mag_dna[a], mag_dna[b])
    if res is None: continue
    dn, ds, om = res
    mag_total += 1
    sat = "YES" if (ds > 2.0 or ds < 0.005 or om > 10 or om < 0) else "NO"
    gname = mag_gene.get(a, "-")
    if gname == "-": gname = mag_gene.get(b, "-")
    all_rows.append(["Hodgkinia_magtdc_paralogs", a, b, gname, "-", round(pid,2), round(dn,4), round(ds,4), round(om,4), sat])
    if sat == "NO":
        mag_unsat.append((om, dn, ds, gname, pid))

with open(os.path.join(OUT, "dnds_results_all.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(hdr)
    w.writerows(all_rows)

print(f"\n=== Hodgkinia_magtdc_paralogs (Multi-circle paralogs, Code 4) ===")
print(f"Total computed: {mag_total} | Unsaturated (0.005 <= dS <= 2.0): {len(mag_unsat)}")
if mag_unsat:
    oms = [x[0] for x in mag_unsat]
    dns = [x[1] for x in mag_unsat]
    dss = [x[2] for x in mag_unsat]
    print(f"  omega (dN/dS): median={statistics.median(oms):.4f}  mean={statistics.mean(oms):.4f}  min={min(oms):.4f}  max={max(oms):.4f}")
    print(f"  dN:            median={statistics.median(dns):.4f}  |  dS: median={statistics.median(dss):.4f}")

# Mann-Whitney U comparisons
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
    return math.erfc(z / math.sqrt(2.0))

om_by, ds_by = defaultdict(list), defaultdict(list)
for row in all_rows:
    if row[9] == "NO":
        om_by[row[0]].append(float(row[8]))
        ds_by[row[0]].append(float(row[7]))

if om_by["Hodgkinia_magtdc_paralogs"]:
    print("\n=== MANN-WHITNEY U: M. TREDECIM PARALOGS vs OTHER GROUPS ===")
    for other in ("Karelsulcia_dsem_vs_tetund", "Hodgkinia_tetund_F1_vs_F2", "Hodgkinia_dsem_vs_tetund"):
        p_om = mwu(om_by["Hodgkinia_magtdc_paralogs"], om_by[other])
        p_ds = mwu(ds_by["Hodgkinia_magtdc_paralogs"], ds_by[other])
        print(f"  MAGTDC paralogs vs {other:26s}  omega p={p_om:.2e} | dS p={p_ds:.2e}")

print("\nSaved combined table to:", os.path.join(OUT, "dnds_results_all.tsv"))
