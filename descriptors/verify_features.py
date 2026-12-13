"""
Checks that the descriptor columns in data/desulfurization_dataset.csv match the
descriptor files in data/descriptors/. Run the four descriptor scripts first.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DESC = ROOT / "data" / "descriptors"

df = pd.read_csv(ROOT / "data" / "desulfurization_dataset.csv", skiprows=1)
cat = pd.read_csv(DESC / "cation_with_pca.csv").set_index("cation")
an_raw = pd.read_csv(DESC / "anion_raw_descriptors.csv").set_index("anion")
an_pca = pd.read_csv(DESC / "anion_with_pca.csv").set_index("anion")
sol = pd.read_csv(DESC / "solute_raw_descriptors.csv").set_index("solute")

# Real-diesel entries share DBT's molecular identity
solute_key = df["Sulfur_Compound_raw"].str.replace(r" \(real diesel.*\)", "", regex=True)

expected = pd.DataFrame({
    "cation_bulkiness": df["Cation_raw"].map(cat["PC1"]),
    "cation_hbond_strength": df["Cation_raw"].map(cat["PC2"]),
    "cation_pi_strength": df["Cation_raw"].map(cat["PC3"]),
    "is_metal_complex_cation": df["Cation_raw"].map(cat["is_metal_complex_cation"]),
    "anion_size_polarizability": df["Anion_raw"].map(an_pca["PC1"]),
    "anion_charge_delocalization": df["Anion_raw"].map(an_pca["PC2"]),
    "is_metal_complex_anion": df["Anion_raw"].map(an_raw["is_metal_complex_anion"]),
    "solute_aromaticity": solute_key.map(sol["NumAromaticRings"]),
    "solute_sulfur_count": solute_key.map(sol["NumSulfur"]),
    "solute_size_hydrophobicity": solute_key.map(sol["MolWt"]),
})

for col in expected:
    ok = np.allclose(expected[col], df[col], equal_nan=True)
    print(f"{col:30s} {'OK' if ok else 'MISMATCH'}")
