import gzip
import re
import csv
from collections import defaultdict
from pathlib import Path

out = Path("revision_20261210/R01_strandedness")
gtf = "GSE163044/ref/gencode.v50.annotation.gtf.gz"

ids = set(re.findall(
    r"ENSG\d+",
    Path("cis_analysis/15_lncRNA_ids.txt").read_text()
))
assert len(ids) == 15, f"Expected 15 candidates, found {len(ids)}"

def merge(intervals):
    result = []
    for s, e in sorted(intervals):
        if result and s <= result[-1][1]:
            result[-1] = (result[-1][0], max(e, result[-1][1]))
        else:
            result.append((s, e))
    return result

def length(intervals):
    return sum(e-s for s,e in intervals)

def intersect(a,b):
    result = []
    for s,e in a:
        for x,y in b:
            if max(s,x) < min(e,y):
                result.append((max(s,x),min(e,y)))
    return merge(result)

genes = {}
exons = defaultdict(list)

with gzip.open(gtf,"rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip().split("\t")
        if len(p) != 9 or p[2] not in ("gene","exon"):
            continue
        a = dict(re.findall(r'(\S+) "([^"]+)"',p[8]))
        gid = a["gene_id"].split(".")[0]
        if p[2] == "gene":
            genes[gid] = {
                "chr":p[0], "strand":p[6],
                "name":a.get("gene_name",gid),
                "type":a.get("gene_type","unknown"),
                "start":int(p[3])-1,
                "end":int(p[4])
            }
        else:
            exons[gid].append((int(p[3])-1,int(p[4])))

for gid in exons:
    exons[gid] = merge(exons[gid])

assert ids <= genes.keys(), "Candidate missing from annotation"

bychr = defaultdict(list)
for gid,g in genes.items():
    bychr[g["chr"]].append(gid)

summary = []
details = []

for gid in sorted(ids):
    g = genes[gid]
    own = exons[gid]
    total = length(own)
    all_overlap = []
    opposite_coding = []
    same_strand = []
    partners = []

    for other in bychr[g["chr"]]:
        if other == gid:
            continue
        h = genes[other]
        if h["end"] <= g["start"] or h["start"] >= g["end"]:
            continue

        ov = intersect(own,exons[other])
        if not ov:
            continue

        all_overlap.extend(ov)
        opposite = g["strand"] != h["strand"]

        if not opposite:
            same_strand.extend(ov)

        if opposite and h["type"] == "protein_coding":
            opposite_coding.extend(ov)

        partners.append(h["name"])
        details.append([
            gid,g["name"],other,h["name"],h["type"],
            "opposite" if opposite else "same",
            length(ov),round(100*length(ov)/total,2)
        ])

    any_bp = length(merge(all_overlap))
    opp_bp = length(merge(opposite_coding))
    same_bp = length(merge(same_strand))
    unique_bp = total-any_bp

    summary.append([
        gid,g["name"],g["chr"],g["strand"],total,
        opp_bp,round(100*opp_bp/total,2),
        same_bp,any_bp,unique_bp,
        round(100*unique_bp/total,2),
        ";".join(sorted(set(partners)))
    ])

header = [
    "gene_id","gene_name","chr","strand","exonic_bp",
    "opposite_coding_overlap_bp","opposite_coding_overlap_pct",
    "same_strand_overlap_bp","any_gene_overlap_bp",
    "unambiguous_bp","unambiguous_pct","overlapping_genes"
]

summary.sort(key=lambda x:x[10])

with open(out/"candidate_exon_overlap.tsv","w") as f:
    w = csv.writer(f,delimiter="\t")
    w.writerow(header)
    w.writerows(summary)

with open(out/"candidate_overlap_partners.tsv","w") as f:
    w = csv.writer(f,delimiter="\t")
    w.writerow([
        "candidate_id","candidate_name","partner_id",
        "partner_name","partner_type","relative_strand",
        "overlap_bp","overlap_pct"
    ])
    w.writerows(details)

print("\t".join(header))
for row in summary:
    print("\t".join(map(str,row)))

print("\nCandidates audited:",len(summary))
print("Annotated genes:",len(genes))
print("Candidates with opposite-strand coding overlap:",
      sum(x[5]>0 for x in summary))
print("Candidates with no unambiguous exonic sequence:",
      sum(x[9]==0 for x in summary))
