"""
PCA on the cation and anion descriptors. Component scores become the model features:
  cation: PC1 -> cation_bulkiness, PC2 -> cation_hbond_strength, PC3 -> cation_pi_strength
  anion:  PC1 -> anion_size_polarizability, PC2 -> anion_charge_delocalization
Metal-complex anions are excluded from the anion PCA and have no continuous anion features.

Run after cation_descriptors.py and anion_descriptors.py.
Outputs: data/descriptors/cation_with_pca.csv, anion_with_pca.csv
"""
from pathlib import Path

import pandas as pd
import numpy as np
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

pd.set_option("display.width", 160)

OUT = Path(__file__).resolve().parents[1] / "data" / "descriptors"

cat = pd.read_csv(OUT / "cation_raw_descriptors.csv")
an = pd.read_csv(OUT / "anion_raw_descriptors.csv")

print("="*70)
print("CATION descriptor set -- correlation matrix")
print("="*70)
cat_num_cols = ["MolWt", "TPSA", "MolMR", "NumAromaticRings", "NumHDonors", "NumRotatableBonds", "HeavyAtomCount"]
print(cat[cat_num_cols].corr().round(2))

Xc = StandardScaler().fit_transform(cat[cat_num_cols])
pca_c = PCA().fit(Xc)
print("\nExplained variance ratio (cumulative):")
print(np.round(np.cumsum(pca_c.explained_variance_ratio_), 3))
print("\nPC1-PC3 loadings:")
loadings_c = pd.DataFrame(pca_c.components_[:3].T, index=cat_num_cols, columns=["PC1","PC2","PC3"])
print(loadings_c.round(2))

print()
print("="*70)
print("ANION descriptor set -- correlation matrix")
print("="*70)
an_num_cols = ["MolWt", "MolMR", "TPSA", "NumF", "HeavyAtomCount", "beta_rank_literature"]
# Metal-complex anions are excluded: their descriptors are not on the same physical
# basis as the others, so they are handled through the categorical flag instead
an_organic = an[an["is_metal_complex_anion"] == 0].reset_index(drop=True)
print(an_organic[an_num_cols].corr().round(2))

Xa = StandardScaler().fit_transform(an_organic[an_num_cols])
pca_a = PCA().fit(Xa)
print("\nExplained variance ratio (cumulative):")
print(np.round(np.cumsum(pca_a.explained_variance_ratio_), 3))
print("\nPC1-PC3 loadings:")
loadings_a = pd.DataFrame(pca_a.components_[:3].T, index=an_num_cols, columns=["PC1","PC2","PC3"])
print(loadings_a.round(2))

# Save component scores for use as features (three for cations, two for anions)
cat_scores = pca_c.transform(Xc)[:, :3]
cat["PC1"], cat["PC2"], cat["PC3"] = cat_scores[:, 0], cat_scores[:, 1], cat_scores[:, 2]
cat.to_csv(OUT / "cation_with_pca.csv", index=False)

an_organic_scores = pca_a.transform(Xa)[:, :2]
an_organic["PC1"], an_organic["PC2"] = an_organic_scores[:,0], an_organic_scores[:,1]
an_organic.to_csv(OUT / "anion_with_pca.csv", index=False)
