"""
Cation descriptors.

Most cations in the dataset are generic classes (e.g. "Imidazolium") with no alkyl
chain specified, so one representative compound stands in for each class (for example
1,3-dimethylimidazolium for "Imidazolium"). Descriptors are computed with RDKit from
that representative SMILES. They describe the class, not the exact cation, and the
`confidence` column marks how well the representative fits.

Metal-coordinated entries (Imidazolium-Fe, 3,4-Methylpyridinium-Zn,
N-methylpyrrolidone.SnCl2) have is_metal_complex_cation = 1. The organic fragment is
described as usual, but the metal coordination is not captured by these descriptors,
so the flag should carry that information in the model.

Output: data/descriptors/cation_raw_descriptors.csv
"""
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import pandas as pd

from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "data" / "descriptors"
OUT.mkdir(parents=True, exist_ok=True)

# name -> (representative SMILES, is_metal_complex, source_note, confidence)
CATIONS = {
    "Amidinium":                 ("CN=C[NH2+]C",                    0, "generic class, no chain specified; simplest N,N'-dialkylformamidinium used", "low"),
    "Guanidinium":                ("CN=C([NH2+]C)NC",                0, "guanidinium charge is delocalized over 3 N (Y-aromaticity)", "medium"),
    "Pyridinium":                 ("C[n+]1ccccc1",                   0, "1-methylpyridinium; pyridinium has lower H-bond acidity (alpha) than imidazolium; Venkatraman & Lethesh 2019", "medium"),
    "Benzyl-Imidazolium":         ("C[n+]1ccn(Cc2ccccc2)c1",         0, "1-benzyl-3-methylimidazolium", "medium"),
    "Benzyl-Pyrrolidinium":       ("c1ccc(C[N+]2(C)CCCC2)cc1",       0, "1-benzyl-1-methylpyrrolidinium", "medium"),
    "Carboxymethyl-Pyridinium":   ("OC(=O)C[n+]1ccccc1",             0, "1-(carboxymethyl)pyridinium betaine-type", "low"),
    "Carboxyethyl-Pyridinium":    ("OC(=O)CC[n+]1ccccc1",            0, "1-(2-carboxyethyl)pyridinium", "low"),
    "Imidazolium":                ("C[n+]1ccn(C)c1",                 0, "1,3-dimethylimidazolium; imidazolium has HIGHEST alpha (H-bond acidity) of common cation families; Venkatraman & Lethesh 2019", "high"),
    "Hexylpyridinium":            ("CCCCCC[n+]1ccccc1",              0, "1-hexylpyridinium", "high"),
    "Octylpyridinium":            ("CCCCCCCC[n+]1ccccc1",            0, "1-octylpyridinium", "high"),
    "3-Methylpyridinium":         ("Cc1ccc[nH+]c1",                  0, "3-methylpyridinium (protonated ring N)", "medium"),
    "Hexyl-Methylimidazolium":    ("CCCCCC[n+]1ccn(C)c1",            0, "1-hexyl-3-methylimidazolium", "high"),
    "Pyrrolidinium":              ("C[N+]1(C)CCCC1",                 0, "1,1-dimethylpyrrolidinium", "medium"),
    "Phosphonium":                ("CCCC[P+](CCCC)(CCCC)CCCC",       0, "tetrabutylphosphonium; phosphonium has LOWER alpha than ammonium/imidazolium; Venkatraman & Lethesh 2019", "medium"),
    "Thiazolium":                 ("C[n+]1ccsc1",                    0, "3-methylthiazolium", "low"),
    "N-methylpyrrolidone·SnCl2":  ("CN1CCCC1=O",                     1, "N-methylpyrrolidone coordinated to SnCl2 - not a classic organic cation, coordination complex", "low"),
    "Allyl-Imidazolium":          ("C[n+]1ccn(CC=C)c1",              0, "1-allyl-3-methylimidazolium", "medium"),
    "Allyl-Benzimidazolium":      ("C=CCn1c[nH+]c2ccccc21",          0, "1-allylbenzimidazolium", "medium"),
    "Imidazolium-Fe":             ("C[n+]1ccn(C)c1",                 1, "imidazolium ligated/paired with Fe - organic fragment same as Imidazolium, metal complex flag set", "low"),
    "3,4-Methylpyridinium-Zn":    ("Cc1cc[nH+]cc1C",                 1, "3,4-dimethylpyridinium coordinated with Zn - organic fragment approx, metal complex flag set", "low"),
}

rows = []
for name, (smi, is_metal, note, conf) in CATIONS.items():
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        print(f"WARNING: could not parse SMILES for {name}: {smi}")
        continue
    rows.append({
        "cation": name,
        "smiles_representative": smi,
        "MolWt": Descriptors.MolWt(mol),
        "TPSA": Descriptors.TPSA(mol),
        "MolMR": Descriptors.MolMR(mol),          # polarizability proxy (molar refractivity)
        "NumAromaticRings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "NumHDonors": Descriptors.NumHDonors(mol),
        "NumRotatableBonds": Descriptors.NumRotatableBonds(mol),
        "HeavyAtomCount": mol.GetNumHeavyAtoms(),
        "is_metal_complex_cation": is_metal,
        "source_note": note,
        "confidence": conf,
    })

df = pd.DataFrame(rows)
df.to_csv(OUT / "cation_raw_descriptors.csv", index=False)
print(df.to_string(index=False))
