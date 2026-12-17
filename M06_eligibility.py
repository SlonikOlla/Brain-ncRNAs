import h5py
import numpy as np
import pandas as pd
from pathlib import Path

root = Path("developmental_memory/M06_independent/Braun2023")

with h5py.File(root / "processed/HumanFetalBrainPool.h5", "r") as f:
    g = f["shoji"]

    valid = (
        g["ValidCells"][:].astype(bool)
        & ~g["DoubletFlag"][:].astype(bool)
        & (g["TotalUMIs"][:] > 0)
    )

    data = {}

    for key in [
        "Donor", "Region", "Subregion",
        "Subdivision", "CellClass", "SampleID"
    ]:
        data[key] = g[key].asstr()[:][valid]

    data["Age"] = g["Age"][:][valid]

    df = pd.DataFrame(data)

print("===== CELL QUALITY CONTROL =====")
print("Total cells:", len(valid))
print("Eligible cells:", len(df))
print("Unique donors:", df["Donor"].nunique())

print("\n===== CELL CLASSES =====")
print(df["CellClass"].value_counts().to_string())

print("\n===== ANATOMICAL HIERARCHY =====")

anatomy = (
    df.groupby(["Region", "Subregion", "Subdivision"])
    .size()
    .reset_index(name="NCells")
)

anatomy.to_csv(
    root / "results/M06_anatomical_inventory.tsv",
    sep="\t", index=False
)

print(anatomy.to_string(index=False))

print("\n===== RADIAL GLIAL POPULATIONS =====")

rg = df[
    df["CellClass"].str.contains(
        r"radial\s*glia", case=False, regex=True, na=False
    )
].copy()

print("Radial glial cells:", len(rg))

inventory = (
    rg.groupby(["Donor", "Age", "Region", "Subregion"])
    .agg(
        NCells=("CellClass", "size"),
        NSamples=("SampleID", "nunique")
    )
    .reset_index()
)

inventory.to_csv(
    root / "results/M06_radial_glia_inventory.tsv",
    sep="\t", index=False
)

print("\n===== DONOR BY REGION =====")

table = pd.crosstab(
    [rg["Donor"], rg["Age"]],
    rg["Region"]
)

table.to_csv(
    root / "results/M06_radial_glia_donor_region.tsv",
    sep="\t"
)

print(table.to_string())

print("\n===== EXPRESSION-BLIND ELIGIBILITY COMPLETE =====")
