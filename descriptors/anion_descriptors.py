"""
Anion descriptors.

Conventional (non-metal) anions are computed with RDKit from their SMILES.

`beta_rank_literature` is an ordinal (1 = low, 2 = moderate, 3 = high) ranking of
Kamlet-Taft hydrogen-bond basicity, based on Venkatraman & Lethesh (2019), Front. Chem.
7:605. It is not derived from the extraction-efficiency target.
  low:      NTf2-, PF6-, BF4-, N(CN)2-
  moderate: SCN-, alkylsulfates (MeSO4-, EtSO4-, OctylSO4-), HSO4-
  high:     phosphates (DMP-, DEP-, dibutylphosphate), OAc-, Cl-, Br-

"Im-" is treated as a generic bis(sulfonyl)imide, i.e. NTf2- without the fluorinated
groups, because the exact substituents are unknown (low confidence).

Metal-complex / Lewis-acidic anions (FeCl4-, AlCl4-, SnCl2 complex, FeCl3/Cl-,
Cl-/ZnCl2) have is_metal_complex_anion = 1. They are not on the Kamlet-Taft beta scale
and their bonding is different (redox/catalytic rather than simple H-bond acceptance),
so they are left out of the PCA (see pca_analysis.py) and rely on the flag alone.

Output: data/descriptors/anion_raw_descriptors.csv
"""
from rdkit import Chem
from rdkit.Chem import Descriptors
import pandas as pd

from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "data" / "descriptors"
OUT.mkdir(parents=True, exist_ok=True)

# name -> (SMILES, is_metal_complex, beta_rank(1=low,2=mod,3=high,0=N/A), source_note, confidence)
ANIONS = {
    "Im⁻":                        ("[N-](S(=O)=O)S(=O)=O",        0, 2, "generic sulfonylimide; exact substituents unspecified, treated as unfluorinated analogue of NTf2-", "low"),
    "BF₄⁻":                       ("[B-](F)(F)(F)F",              0, 1, "weakly coordinating, low beta; Venkatraman & Lethesh 2019", "high"),
    "NTf₂⁻":                      ("[N-](S(=O)(=O)C(F)(F)F)S(=O)(=O)C(F)(F)F", 0, 1, "weakly coordinating, low beta, most delocalized common IL anion", "high"),
    "SCN⁻":                       ("[S-]C#N",                     0, 2, "moderate beta, linear, polarizable", "high"),
    "OAc⁻":                       ("CC(=O)[O-]",                  0, 3, "strong H-bond base, high beta - carboxylate", "high"),
    "FeCl₄⁻":                     ("[Fe-](Cl)(Cl)(Cl)Cl",         1, 0, "chlorometallate, Lewis acidic, not on KT beta scale", "low"),
    "N(CN)₂⁻":                    ("[N-](C#N)C#N",                0, 1, "dicyanamide, weakly coordinating, delocalized", "medium"),
    "PF₆⁻":                       ("F[P-](F)(F)(F)(F)F",          0, 1, "weakly coordinating, low beta, symmetric octahedral", "high"),
    "HSO₄⁻":                      ("OS(=O)(=O)[O-]",              0, 2, "moderate beta", "medium"),
    "OctylSO₄⁻":                  ("CCCCCCCCOS(=O)(=O)[O-]",      0, 2, "moderate beta core, chain drives hydrophobicity", "medium"),
    "EtSO₄⁻":                     ("CCOS(=O)(=O)[O-]",            0, 2, "moderate beta core, alkylsulfate", "medium"),
    "MeSO₄⁻":                     ("COS(=O)(=O)[O-]",             0, 2, "moderate beta core, alkylsulfate", "medium"),
    "AlCl₄⁻":                     ("[Al-](Cl)(Cl)(Cl)Cl",         1, 0, "chlorometallate, Lewis acidic, not on KT beta scale", "low"),
    "DMP⁻ (dimethylphosphate)":   ("COP(=O)([O-])OC",             0, 3, "phosphonate-type, high beta", "medium"),
    "DEP⁻ (diethylphosphate)":    ("CCOP(=O)([O-])OCC",           0, 3, "phosphonate-type, high beta", "medium"),
    "Dibutylphosphate":           ("CCCCOP(=O)([O-])OCCCC",       0, 3, "phosphonate-type, high beta", "medium"),
    "SnCl₂ complex":              ("Cl[Sn]Cl",                    1, 0, "tin-chloride coordination complex, not on KT beta scale", "low"),
    "Cl⁻":                        ("[Cl-]",                       0, 3, "small, strongly coordinating, high beta", "high"),
    "FeCl₃/Cl⁻":                  ("[Fe](Cl)(Cl)Cl.[Cl-]",        1, 0, "iron trichloride / chloride mixed system, not on KT beta scale", "low"),
    "Br⁻":                        ("[Br-]",                       0, 3, "small, strongly coordinating, high beta", "high"),
    "Cl⁻/ZnCl₂":                  ("Cl[Zn]Cl.[Cl-]",              1, 0, "zinc-chloride complex system, not on KT beta scale", "low"),
}

rows = []
for name, (smi, is_metal, beta_rank, note, conf) in ANIONS.items():
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        print(f"WARNING: could not parse SMILES for {name}: {smi}")
        continue
    rows.append({
        "anion": name,
        "smiles": smi,
        "MolWt": Descriptors.MolWt(mol),
        "MolMR": Descriptors.MolMR(mol),   # polarizability proxy
        "TPSA": Descriptors.TPSA(mol),
        "NumF": sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "F"),
        "HeavyAtomCount": mol.GetNumHeavyAtoms(),
        "beta_rank_literature": beta_rank,
        "is_metal_complex_anion": is_metal,
        "source_note": note,
        "confidence": conf,
    })

df = pd.DataFrame(rows)
df.to_csv(OUT / "anion_raw_descriptors.csv", index=False)
print(df.to_string(index=False))
