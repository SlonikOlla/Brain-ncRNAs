import gzip
import re
from pathlib import Path
from collections import defaultdict, Counter

R = Path("revision_20261210/R01_strandedness")
gtf = "GSE163044/ref/gencode.v50.annotation.gtf.gz"

exons = defaultdict(list)
names = {}
types = {}

def merge(intervals):
    out = []
    for s,e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0],max(e,out[-1][1]))
        else:
            out.append((s,e))
    return out

with gzip.open(gtf,"rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip().split("\t")
        if len(p) != 9 or p[2] != "exon":
            continue
        a = dict(re.findall(r'(\S+) "([^"]+)"',p[8]))
        gid = a["gene_id"].split(".")[0]
        names[gid] = a.get("gene_name",gid)
        types[gid] = a.get("gene_type","unknown")
        exons[(p[0],p[6],gid)].append(
            (int(p[3])-1,int(p[4]))
        )

events = defaultdict(list)
standard_bp = Counter()
unique_bp = Counter()
strands = {}

with open(R/"ref/standard_exons.saf","w") as f:
    f.write("GeneID\tChr\tStart\tEnd\tStrand\n")
    for (chrom,strand,gid), intervals in sorted(exons.items()):
        strands[(chrom,gid)] = strand
        for s,e in merge(intervals):
            standard_bp[gid] += e-s
            f.write(f"{gid}\t{chrom}\t{s+1}\t{e}\t{strand}\n")
            events[chrom].append((s,1,gid))
            events[chrom].append((e,-1,gid))

unique = defaultdict(list)

for chrom, ev in sorted(events.items()):
    ev.sort()
    active = Counter()
    prev = ev[0][0]
    i = 0

    while i < len(ev):
        pos = ev[i][0]

        if pos > prev and len(active) == 1:
            gid = next(iter(active))
            unique[(chrom,gid)].append((prev,pos))

        while i < len(ev) and ev[i][0] == pos:
            _,delta,gid = ev[i]
            active[gid] += delta
            if active[gid] == 0:
                del active[gid]
            i += 1

        prev = pos

with open(R/"ref/nonoverlapping_exons.saf","w") as f:
    f.write("GeneID\tChr\tStart\tEnd\tStrand\n")
    for (chrom,gid), intervals in sorted(unique.items()):
        for s,e in merge(intervals):
            unique_bp[gid] += e-s
            strand = strands[(chrom,gid)]
            f.write(f"{gid}\t{chrom}\t{s+1}\t{e}\t{strand}\n")

with open(R/"ref/genomewide_exonic_lengths.tsv","w") as f:
    f.write("gene_id\tgene_name\tgene_type\tstandard_bp\t"
            "nonoverlapping_bp\tretained_pct\n")
    for gid in sorted(standard_bp):
        n = standard_bp[gid]
        u = unique_bp[gid]
        f.write(f"{gid}\t{names[gid]}\t{types[gid]}\t"
                f"{n}\t{u}\t{100*u/n:.4f}\n")

print("===== ANNOTATION SUMMARY =====")
print("Genes with annotated exons:",len(standard_bp))
print("Genes retaining nonoverlapping exons:",
      sum(unique_bp[g]>0 for g in standard_bp))
print("Genes with no nonoverlapping exons:",
      sum(unique_bp[g]==0 for g in standard_bp))
print("Standard exonic bp:",sum(standard_bp.values()))
print("Nonoverlapping exonic bp:",sum(unique_bp.values()))

ids = set(re.findall(
    r"ENSG\d+",
    Path("cis_analysis/15_lncRNA_ids.txt").read_text()
))

print("\n===== FROZEN CANDIDATES =====")
for gid in sorted(ids):
    n = standard_bp[gid]
    u = unique_bp[gid]
    print(gid,names[gid],n,u,round(100*u/n,2),sep="\t")
