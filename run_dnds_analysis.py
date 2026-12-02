#!/usr/bin/env python3
import os, re, csv, tempfile, subprocess, statistics
from collections import defaultdict

BASE = os.path.expanduser("~/FinalProject")
RAW  = os.path.join(BASE, "rawData")
PROT = os.path.join(BASE, "proteins")
EGG  = os.path.join(BASE, "eggNOG")
OUT  = os.path.join(BASE, "verified_tables")
os.makedirs(OUT, exist_ok=True)

# 1. Load COG categories + gene names from eggNOG + cog-20.def.tab
cog_def = {}
with open(os.path.join(EGG, "cog-20.def.tab"), encoding="latin-1") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 4:
            cog_def[p[0]] = (p[1], p[3])

def load_emap(genome):
    d = {}
    with open(os.path.join(EGG, f"{genome}.emapper.annotations"), encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#") or not line.strip(): continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 12: continue
            cat, cg = cog_def.get(c[7].strip(), ("-", "-"))
            gname = c[8].strip() if c[8].strip() not in ("-", "") else cg
            d[c[0]] = (cat, gname)
    return d

emap = {g: load_emap(g) for g in ("HCDSEM", "HCTETUND1", "HCTETUND2", "SMDSEM", "SMTETUND")}

# 2. Extract DNA CDS + AA sequences directly from GenBank files
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
def revcomp(seq):
    return seq.translate(COMP)[::-1]

def parse_gb_cds(gb_path):
    with open(gb_path, encoding="utf-8", errors="replace") as f:
        text = f.read()
    m_orig = re.search(r"\nORIGIN\s*\n(.*?)\n//", text, re.S)
    genome_seq = re.sub(r"[^a-zA-Z]", "", m_orig.group(1)).upper() if m_orig else ""
    feat_block = text.split("FEATURES")[1].split("\nORIGIN")[0]

    cds_dna, cds_gene = {}, {}
    lines = feat_block.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("     CDS             "):
            loc = line[21:].strip()
            i += 1
            while i < len(lines) and lines[i].startswith("                     ") and not lines[i].strip().startswith("/"):
                loc += lines[i].strip()
                i += 1
            quals = defaultdict(str)
            cur_k = None
            while i < len(lines) and lines[i].startswith("                     "):
                s = lines[i].strip()
                qm = re.match(r'^/(\w+)="?(.*)', s)
                if qm:
                    cur_k = qm.group(1)
                    quals[cur_k] = qm.group(2).rstrip('"')
                elif cur_k:
                    quals[cur_k] += s.rstrip('"')
                i += 1
            lt = quals.get("locus_tag", "")
            if not lt or "pseudo" in quals or "pseudogene" in quals:
                continue
            # Parse simple or join locations
            is_comp = loc.startswith("complement(")
            coords = re.findall(r"(\d+)\.\.(\d+)", loc)
            if not coords:
                continue
            parts = [genome_seq[int(a)-1:int(b)] for a, b in coords]
            dna = "".join(parts)
            if is_comp:
                dna = revcomp(dna)
            # Trim terminal stop codon if present and length divisible by 3
            if len(dna) >= 6 and len(dna) % 3 == 0 and dna[-3:] in ("TAA", "TAG", "TGA"):
                dna = dna[:-3]
            if len(dna) >= 30 and len(dna) % 3 == 0:
                cds_dna[lt] = dna
                cds_gene[lt] = quals.get("gene", "")
        else:
            i += 1
    return cds_dna, cds_gene

def read_faa(path):
    seqs = {}
    cur = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            elif cur:
                seqs[cur].append(line)
    return {k: "".join(v).rstrip("*") for k, v in seqs.items()}

dna_db, gene_db, faa_db = {}, {}, {}
for g in ("HCDSEM", "HCTETUND1", "HCTETUND2", "SMDSEM", "SMTETUND"):
    dna_db[g], gene_db[g] = parse_gb_cds(os.path.join(RAW, f"{g}.gb"))
    faa_db[g] = read_faa(os.path.join(PROT, f"{g}.faa"))
    print(f"Loaded {g:10s}: {len(dna_db[g]):3d} CDS DNA, {len(faa_db[g]):3d} FAA")

# 3. Get pairwise RBH sets
def blastp_rbh(faa1, faa2):
    def run(q, s):
        out = subprocess.check_output(
            ["blastp", "-query", q, "-subject", s, "-evalue", "1e-5",
             "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore"], text=True
        )
        best = {}
        for l in out.splitlines():
            c = l.split("\t")
            if int(c[3]) / int(c[4]) >= 0.4 or float(c[5]) <= 1e-10:
                if c[0] not in best or float(c[6]) > best[c[0]][2]:
                    best[c[0]] = (c[1], float(c[2]), float(c[6]))
        return best
    b1 = run(faa1, faa2)
    b2 = run(faa2, faa1)
    rbh = []
    for q, (s, pid, _) in b1.items():
        if s in b2 and b2[s][0] == q:
            rbh.append((q, s, pid))
    return rbh, b1

# Karelsulcia RBH (already verified in comparison3/shared_RBH.tsv)
sm_pairs = []
with open(os.path.join(BASE, "comparison3/shared_RBH.tsv")) as f:
    for l in f:
        c = l.strip().split("\t")
        if len(c) >= 3:
            sm_pairs.append((c[0], c[1], float(c[2])))

# Hodgkinia within-host paralogs (HCTETUND1 vs HCTETUND2 RBH)
hc_paralog_pairs, _ = blastp_rbh(os.path.join(PROT, "HCTETUND1.faa"), os.path.join(PROT, "HCTETUND2.faa"))

# Hodgkinia inter-species (HCDSEM vs HCTETUND1 & HCTETUND2) for Single vs Two-Copy table
_, h1_best = blastp_rbh(os.path.join(PROT, "HCDSEM.faa"), os.path.join(PROT, "HCTETUND1.faa"))
_, h2_best = blastp_rbh(os.path.join(PROT, "HCDSEM.faa"), os.path.join(PROT, "HCTETUND2.faa"))

copy_rows = []
hc_inter_pairs = []
for gid in sorted(set(h1_best) | set(h2_best)):
    in1, in2 = gid in h1_best, gid in h2_best
    p1 = h1_best[gid][1] if in1 else ""
    p2 = h2_best[gid][1] if in2 else ""
    if in1 and in2:
        status = "Two-copy"
        if h1_best[gid][1] >= h2_best[gid][1]:
            best_p, best_g, best_id = h1_best[gid][1], "HCTETUND1", h1_best[gid][0]
        else:
            best_p, best_g, best_id = h2_best[gid][1], "HCTETUND2", h2_best[gid][0]
    else:
        status = "Single-copy"
        best_g = "HCTETUND1" if in1 else "HCTETUND2"
        best_id = h1_best[gid][0] if in1 else h2_best[gid][0]
        best_p = h1_best[gid][1] if in1 else h2_best[gid][1]
    cat, egname = emap["HCDSEM"].get(gid, ("-", "-"))
    gname = gene_db["HCDSEM"].get(gid) or egname
    copy_rows.append([gid, gname, cat, status, p1, p2, best_p])
    hc_inter_pairs.append((gid, best_g, best_id, best_p))

with open(os.path.join(OUT, "tetund_copy_status.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["HCDSEM_ID", "Gene_Name", "COG_Cat", "Copy_Status", "Frag1_Pident", "Frag2_Pident", "Best_Pident"])
    w.writerows(copy_rows)

# 4. Run mafft -> pal2nal.pl -> PAML yn00 per gene pair
def calc_yn00(aa1, aa2, dna1, dna2, code_table):
    icode = 3 if code_table == 4 else 0
    with tempfile.TemporaryDirectory() as td:
        p_in  = os.path.join(td, "pep.faa")
        p_aln = os.path.join(td, "pep.aln")
        n_in  = os.path.join(td, "nuc.fna")
        paml  = os.path.join(td, "codon.paml")
        ctl   = os.path.join(td, "yn00.ctl")
        yout  = os.path.join(td, "yn.out")
        with open(p_in, "w") as f:
            f.write(f">s1\n{aa1}\n>s2\n{aa2}\n")
        with open(n_in, "w") as f:
            f.write(f">s1\n{dna1}\n>s2\n{dna2}\n")
        aln = subprocess.run(["mafft", "--quiet", "--auto", p_in], capture_output=True, text=True)
        if aln.returncode != 0 or not aln.stdout.strip():
            return None
        with open(p_aln, "w") as f:
            f.write(aln.stdout)
        p2n = subprocess.run(
            ["pal2nal.pl", p_aln, n_in, "-output", "paml", "-nogap", "-codontable", str(code_table)],
            capture_output=True, text=True
        )
        if p2n.returncode != 0 or len(p2n.stdout.strip().splitlines()) < 3:
            return None
        with open(paml, "w") as f:
            f.write(p2n.stdout)
        with open(ctl, "w") as f:
            f.write(f"seqfile = {paml}\noutfile = {yout}\nverbose = 0\nicode = {icode}\nweighting = 0\ncommonf3x4 = 0\n")
        yn = subprocess.run(["yn00", ctl], cwd=td, capture_output=True, text=True)
        if yn.returncode != 0 or not os.path.exists(yout):
            return None
        with open(yout) as f:
            ytext = f.read()
        m = re.search(r"\(B\) Yang & Nielsen \(2000\) method.*?seq\.\s+seq\..*?\n\s*\d+\s+\d+\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+([\d.\-]+)\s+\+-\s+[\d.\-]+\s+([\d.\-]+)", ytext, re.S)
        if not m:
            return None
        omega, dn, ds = float(m.group(5)), float(m.group(6)), float(m.group(7))
        return dn, ds, omega

dnds_rows = []

def process_set(label, pairs_iter, code_table):
    ok, unsat = 0, []
    for g1_genome, id1, g2_genome, id2, pid in pairs_iter:
        if id1 not in dna_db[g1_genome] or id2 not in dna_db[g2_genome]:
            continue
        if id1 not in faa_db[g1_genome] or id2 not in faa_db[g2_genome]:
            continue
        res = calc_yn00(faa_db[g1_genome][id1], faa_db[g2_genome][id2], dna_db[g1_genome][id1], dna_db[g2_genome][id2], code_table)
        if res is None:
            continue
        dn, ds, om = res
        ok += 1
        sat = "YES" if (ds > 2.0 or ds < 0.005 or om > 10 or om < 0) else "NO"
        cat, eg = emap[g1_genome].get(id1, ("-", "-"))
        gname = gene_db[g1_genome].get(id1) or eg
        dnds_rows.append([label, id1, id2, gname, cat, round(pid, 2), round(dn, 4), round(ds, 4), round(om, 4), sat])
        if sat == "NO":
            unsat.append((om, dn, ds, gname, cat, pid, id1, id2))
    print(f"\n=== {label} (Code {code_table}) ===")
    print(f"Total computed: {ok} | Unsaturated (0.005 <= dS <= 2.0): {len(unsat)}")
    if unsat:
        oms = [x[0] for x in unsat]
        dns = [x[1] for x in unsat]
        dss = [x[2] for x in unsat]
        print(f"  omega (dN/dS): median={statistics.median(oms):.4f}  mean={statistics.mean(oms):.4f}  min={min(oms):.4f}  max={max(oms):.4f}")
        print(f"  dN:            median={statistics.median(dns):.4f}  |  dS: median={statistics.median(dss):.4f}")
    return unsat

sm_unsat = process_set(
    "Karelsulcia_dsem_vs_tetund",
    [("SMDSEM", a, "SMTETUND", b, p) for a, b, p in sm_pairs],
    11
)
hc_para_unsat = process_set(
    "Hodgkinia_tetund_F1_vs_F2",
    [("HCTETUND1", a, "HCTETUND2", b, p) for a, b, p in hc_paralog_pairs],
    4
)
hc_inter_unsat = process_set(
    "Hodgkinia_dsem_vs_tetund",
    [("HCDSEM", a, bg, b, p) for a, bg, b, p in hc_inter_pairs],
    4
)

with open(os.path.join(OUT, "dnds_results.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Comparison", "Gene1", "Gene2", "Gene_Name", "COG_Cat", "AA_Pident", "dN", "dS", "omega", "dS_Saturated"])
    w.writerows(dnds_rows)

print("\n=== TOP 10 HIGHEST omega (MOST RELAXED) T. UNDATA HODGKINIA PARALOGS ===")
for x in sorted(hc_para_unsat, reverse=True)[:10]:
    print(f"  {x[3]:10s} COG={x[4]:3s} AA_ID={x[5]:5.1f}%  dN={x[1]:.4f}  dS={x[2]:.4f}  omega={x[0]:.4f}")

print("\n=== TOP 10 LOWEST omega (STRONGEST PURIFYING) T. UNDATA HODGKINIA PARALOGS ===")
for x in sorted(hc_para_unsat)[:10]:
    print(f"  {x[3]:10s} COG={x[4]:3s} AA_ID={x[5]:5.1f}%  dN={x[1]:.4f}  dS={x[2]:.4f}  omega={x[0]:.4f}")

print("\nSaved dnds_results.tsv and tetund_copy_status.tsv to:", OUT)
