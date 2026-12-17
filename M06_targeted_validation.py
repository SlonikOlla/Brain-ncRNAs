import h5py
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from pathlib import Path

root = Path("developmental_memory/M06_independent/Braun2023")

candidates = {
    "ENSG00000287281": ("ENSG00000287281", -1),
    "ENSG00000257935": ("LHX5-AS1", 1),
    "ENSG00000237523": ("LINC00857", -1),
    "ENSG00000233429": ("HOTAIRM1", -1)
}

anterior = ["Forebrain", "Telencephalon"]
posterior = ["Hindbrain", "Medulla", "Pons"]

with h5py.File(root / "processed/HumanFetalBrainPool.h5", "r") as f:
    g = f["shoji"]

    donor = g["Donor"].asstr()[:]
    region = g["Region"].asstr()[:]
    cellclass = g["CellClass"].asstr()[:]
    total = g["TotalUMIs"][:]

    valid = (
        g["ValidCells"][:]
        & ~g["DoubletFlag"][:]
        & (total > 0)
        & (cellclass == "Radial glia")
    )

    A = valid & np.isin(region, anterior)
    P = valid & np.isin(region, posterior)

    eligible = [
        d for d in np.unique(donor[valid])
        if np.sum(A & (donor == d)) >= 100
        and np.sum(P & (donor == d)) >= 100
    ]

    print("===== ELIGIBLE DONORS =====")
    print("Matched donors:", len(eligible))

    for d in eligible:
        print(d, np.sum(A & (donor == d)),
              np.sum(P & (donor == d)), sep="\t")

    selected = (A | P) & np.isin(donor, eligible)

    ids = np.array([
        x.split(".")[0]
        for x in g["Accession"].asstr()[:]
    ])

    genes = g["Gene"].asstr()[:]

    expr = g["Expression"]

    rows = []
    summary = []

    print("\n===== FROZEN CANDIDATES =====")

    for gene_id, (symbol, expected) in candidates.items():

        matches = np.flatnonzero(ids == gene_id)

        if len(matches) != 1:
            print(gene_id, "UNRESOLVED", len(matches))
            summary.append({
                "GeneID": gene_id,
                "Symbol": symbol,
                "Status": "Unresolved",
                "P": np.nan
            })
            continue

        j = int(matches[0])

        print(gene_id, genes[j],
              "column:", j, flush=True)

        counts = np.zeros(len(donor), dtype=np.uint16)
        step = expr.chunks[0]

        for start in range(0, len(donor), step):
            stop = min(start + step, len(donor))

            if selected[start:stop].any():
                counts[start:stop] = expr[start:stop, j]

        differences = []
        informative = 0

        for d in eligible:

            a = A & (donor == d)
            p = P & (donor == d)

            ca = int(counts[a].sum())
            cp = int(counts[p].sum())

            la = int(total[a].sum())
            lp = int(total[p].sum())

            cpm_a = 1e6 * ca / la
            cpm_p = 1e6 * cp / lp

            lfc = np.log2(
                (cpm_a + 0.1) / (cpm_p + 0.1)
            )

            differences.append(lfc)

            if ca + cp >= 10:
                informative += 1

            rows.append({
                "GeneID": gene_id,
                "Symbol": symbol,
                "Donor": d,
                "AnteriorCells": int(a.sum()),
                "PosteriorCells": int(p.sum()),
                "AnteriorCounts": ca,
                "PosteriorCounts": cp,
                "AnteriorTotalUMIs": la,
                "PosteriorTotalUMIs": lp,
                "AnteriorCPM": cpm_a,
                "PosteriorCPM": cpm_p,
                "Log2FC": lfc
            })

        dif = np.asarray(differences)

        if informative >= 6 and np.any(dif != 0):
            pvalue = wilcoxon(
                dif, alternative="two-sided"
            ).pvalue
            status = "Tested"
        else:
            pvalue = np.nan
            status = "Insufficient detection"

        summary.append({
            "GeneID": gene_id,
            "Symbol": symbol,
            "Status": status,
            "MatchedDonors": len(eligible),
            "InformativeDonors": informative,
            "ExpectedDirection": expected,
            "MedianLog2FC": np.median(dif),
            "ConcordantDonors": int(
                np.sum(np.sign(dif) == expected)
            ),
            "DiscordantDonors": int(
                np.sum(np.sign(dif) == -expected)
            ),
            "ZeroDifferenceDonors": int(
                np.sum(dif == 0)
            ),
            "P": pvalue
        })

df = pd.DataFrame(rows)
s = pd.DataFrame(summary)

# BH correction across the four frozen candidates.
p = s["P"].fillna(1).to_numpy()
order = np.argsort(p)
q = np.empty(len(p))

q[order] = np.minimum(
    1,
    np.minimum.accumulate(
        (p[order] * len(p) /
         np.arange(1, len(p) + 1))[::-1]
    )[::-1]
)

s["FDR"] = np.where(s["P"].notna(), q, np.nan)

df.to_csv(
    root / "results/M06_candidate_donor_pseudobulk.tsv",
    sep="\t", index=False
)

s.to_csv(
    root / "results/M06_candidate_validation_summary.tsv",
    sep="\t", index=False
)

print("\n===== INDEPENDENT VALIDATION SUMMARY =====")
print(s.to_string(index=False))

print("\n===== M06 TARGETED VALIDATION COMPLETE =====")
