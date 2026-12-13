"""
Solute (sulfur compound) descriptors, computed with RDKit from exact SMILES.

Real-diesel entries (590 ppmw S / 2573 ppmw S) are mapped to DBT, since they share its
molecular identity. The fuel-matrix effect is kept as a separate binary column
(`real_diesel_matrix`) in the dataset rather than in these descriptors.

Output: data/descriptors/solute_raw_descriptors.csv
"""
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import pandas as pd

from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "data" / "descriptors"
OUT.mkdir(parents=True, exist_ok=True)

SOLUTES = {
    "Thiophene":  "c1ccsc1",
    "BT":         "c1ccc2c(c1)ccs2",          # benzothiophene
    "DBT":        "c1ccc2c(c1)sc1ccccc12",     # dibenzothiophene
    "4,6-DMDBT":  "Cc1cccc2c1sc1c(C)cccc12",   # 4,6-dimethyldibenzothiophene
}

rows = []
for name, smi in SOLUTES.items():
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        print(f"WARNING: could not parse {name}: {smi}")
        continue
    rows.append({
        "solute": name,
        "smiles": smi,
        "MolWt": Descriptors.MolWt(mol),
        "NumAromaticRings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "MolMR": Descriptors.MolMR(mol),
        "NumSulfur": sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "S"),
        "TPSA": Descriptors.TPSA(mol),
    })

df = pd.DataFrame(rows)
df.to_csv(OUT / "solute_raw_descriptors.csv", index=False)
print(df.to_string(index=False))
