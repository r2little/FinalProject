#!/usr/bin/env python3
import os, re, subprocess
from collections import defaultdict

BASE = os.path.expanduser("~/FinalProject")
OUT  = os.path.join(BASE, "proksee_tracks")
os.makedirs(OUT, exist_ok=True)

GB_FILE  = os.path.join(BASE, "rawData/HCDSEM.gb")
HC_FAA   = os.path.join(BASE, "proteins/HCDSEM.faa")
F1_FAA   = os.path.join(BASE, "proteins/HCTETUND1.faa")
F2_FAA   = os.path.join(BASE, "proteins/HCTETUND2.faa")
HC_EMAP  = os.path.join(BASE, "eggNOG/HCDSEM.emapper.annotations")
MAG_EMAP = os.path.join(BASE, "eggNOG/MAGTDC.emapper.annotations")

SEQID = "CP001226"
SEQ_LEN = 143795

# 1. Parse CDS features from HCDSEM.gb
cds_list = []
with open(GB_FILE, encoding="utf-8", errors="replace") as f:
    in_features = False
    cur = None
    cur_key = None
    for line in f:
        if line.startswith("FEATURES"):
            in_features = True
            continue
        if line.startswith("ORIGIN"):
            if cur:
                cds_list.append(cur)
            break
        if not in_features:
            continue

        if line.startswith("     ") and not line.startswith("                     "):
            if cur:
                cds_list.append(cur)
                cur = None
            parts = line.strip().split(None, 1)
            if len(parts) == 2 and parts[0] == "CDS":
                loc = parts[1]
                strand = "-" if "complement" in loc else "+"
                nums = [int(x) for x in re.findall(r"\d+", loc)]
                if len(nums) >= 2:
                    cur = {
                        "start": min(nums),
                        "end": max(nums),
                        "strand": strand,
                        "locus_tag": "",
                        "gene": "",
                        "product": ""
                    }
            cur_key = None
        elif cur is not None and line.startswith("                     "):
            s = line.strip()
            m = re.match(r'^/(\w+)="?(.*?)"?$', s)
            if m:
                k, v = m.group(1), m.group(2)
                cur_key = k
                if k in ("locus_tag", "gene", "product"):
                    cur[k] = v.rstrip('"')
            elif cur_key in ("product", "gene") and not s.startswith("/"):
                cur[cur_key] += " " + s.rstrip('"')

cds_by_id = {c["locus_tag"]: c for c in cds_list if c["locus_tag"]}
print(f"Parsed {len(cds_by_id)} CDS features from HCDSEM.gb")

# 2. Run protein-level blastp: HCDSEM vs HCTETUND1 and HCTETUND2
def run_blastp(query_faa, subject_faa):
    cmd = [
        "blastp", "-query", query_faa, "-subject", subject_faa,
        "-evalue", "1e-5",
        "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore"
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    best = {}
    for line in res.stdout.splitlines():
        cols = line.split("\t")
        qid, sid = cols[0], cols[1]
        pid, alen, qlen, ev, bits = float(cols[2]), int(cols[3]), int(cols[4]), float(cols[5]), float(cols[6])
        cov = alen / qlen if qlen else 0
        # Keep genuine protein hits (coverage >= 40% OR strong e-value <= 1e-10)
        if cov >= 0.40 or ev <= 1e-10:
            if qid not in best or bits > best[qid]["bits"]:
                best[qid] = {"sid": sid, "pid": pid, "cov": cov, "ev": ev, "bits": bits}
    return best

f1_hits = run_blastp(HC_FAA, F1_FAA)
f2_hits = run_blastp(HC_FAA, F2_FAA)

# 3. Map MAGTDC functional orthologs via shared COG ID or KEGG KO from eggNOG
def parse_emapper(path):
    rows = {}
    cogs, kos = set(), set()
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 14:
                continue
            qid, cog, pref, ko, mods = c[0], c[7].strip(), c[8].strip(), c[11].strip(), c[13].strip()
            ko_set = set() if ko in ("-", "") else {k.strip() for k in ko.split(",") if k.strip().startswith("K")}
            cog_val = cog if cog.startswith("COG") else ""
            mod_set = set() if mods in ("-", "") else {m.strip() for m in mods.split(",") if m.strip()}
            rows[qid] = {"cog": cog_val, "pref": pref, "kos": ko_set, "mods": mod_set}
            if cog_val:
                cogs.add(cog_val)
            kos |= ko_set
    return rows, cogs, kos

hc_emap, _, _ = parse_emapper(HC_EMAP)
_, mag_cogs, mag_kos = parse_emapper(MAG_EMAP)

mag_hits = {}
for qid, info in hc_emap.items():
    if (info["cog"] and info["cog"] in mag_cogs) or (info["kos"] & mag_kos):
        mag_hits[qid] = info

# 4. Identify Key Functional Landmarks (Histidine, B12, Methionine, DNA Pol III)
LANDMARK_MODS = {
    "M00026": "Histidine",
    "M00017": "Methionine",
    "M00122": "B12",
    "M00924": "B12",
    "M00925": "B12",
}
LANDMARK_GENES = {"dnaE", "dnaQ", "exoX", "metH", "metE"}

landmarks = {}
for qid, c in cds_by_id.items():
    em = hc_emap.get(qid, {"cog": "", "pref": "-", "kos": set(), "mods": set()})
    gname = c["gene"] if c["gene"] else (em["pref"] if em["pref"] not in ("-", "") else "")
    cat = None
    for m, label in LANDMARK_MODS.items():
        if m in em["mods"]:
            cat = label
            break
    if gname in ("dnaE", "dnaQ", "exoX") or em["pref"] in ("dnaE", "dnaQ", "exoX"):
        cat = "Pol_III"
        if not gname:
            gname = em["pref"]
    elif gname.lower().startswith(("his", "cob", "cbi", "met")):
        if not cat:
            if gname.lower().startswith("his"): cat = "Histidine"
            elif gname.lower().startswith(("cob", "cbi")): cat = "B12"
            elif gname.lower().startswith("met"): cat = "Methionine"
    if cat:
        label = gname if gname else qid
        landmarks[qid] = (cat, label)

# 5. Write 4 clean GFF3 files for Proksee
def write_gff(filename, feat_type, qids, label_fn=None):
    path = os.path.join(OUT, filename)
    with open(path, "w") as out:
        out.write("##gff-version 3\n")
        out.write(f"##sequence-region {SEQID} 1 {SEQ_LEN}\n")
        for qid in sorted(qids, key=lambda x: cds_by_id[x]["start"] if x in cds_by_id else 0):
            if qid not in cds_by_id:
                continue
            c = cds_by_id[qid]
            name = label_fn(qid, c) if label_fn else (c["gene"] if c["gene"] else qid)
            prod = c["product"].replace(";", ",").replace("=", " ")
            out.write(f"{SEQID}\tCustom\t{feat_type}\t{c['start']}\t{c['end']}\t.\t{c['strand']}\t.\tID={feat_type}_{qid};Name={name};Note={prod}\n")
    return path

write_gff("1_T_undata_Frag1.gff",       "T_undata_Frag1",       f1_hits.keys())
write_gff("2_T_undata_Frag2.gff",       "T_undata_Frag2",       f2_hits.keys())
write_gff("3_M_tredecim_27circles.gff", "M_tredecim_27circles", mag_hits.keys())
write_gff("4_Key_Pathway_Landmarks.gff","Key_Pathway",          landmarks.keys(),
          label_fn=lambda qid, c: landmarks[qid][1])

# 6. Print verification summary
union_f12 = set(f1_hits) | set(f2_hits)
f1_only = set(f1_hits) - set(f2_hits)
f2_only = set(f2_hits) - set(f1_hits)
both_12 = set(f1_hits) & set(f2_hits)

print("\n=== PROKSEE TRACK SUMMARY ===")
print(f"Reference HCDSEM total CDS:      {len(cds_by_id)} ({len(hc_emap)} eggNOG-annotated)")
print(f"T. undata Frag 1 (blastp hits):  {len(f1_hits)}  (unique to Frag 1: {len(f1_only)})")
print(f"T. undata Frag 2 (blastp hits):  {len(f2_hits)}  (unique to Frag 2: {len(f2_only)})")
print(f"T. undata 1+2 Union:             {len(union_f12)}  (shared by both:   {len(both_12)})")
print(f"M. tredecim 27 circles (eggNOG): {len(mag_hits)} / {len(hc_emap)} annotated HCDSEM genes")

print("\n=== KEY PATHWAY LANDMARKS CHECK (F1 | F2 | MAGTDC) ===")
print(f"{'Locus':12s} {'Pathway':11s} {'Gene':10s} {'F1':4s} {'F2':4s} {'MAG':4s}")
for qid in sorted(landmarks, key=lambda x: (landmarks[x][0], cds_by_id[x]["start"])):
    cat, label = landmarks[qid]
    print(f"{qid:12s} {cat:11s} {label:10s} {'YES' if qid in f1_hits else '-':4s} {'YES' if qid in f2_hits else '-':4s} {'YES' if qid in mag_hits else '-':4s}")

print("\nSaved 4 Proksee GFF3 files to:", OUT)
