"""
Reference schema for the model features (documentation only; not imported anywhere).

Cation and anion features are PCA component scores of RDKit descriptors, see
pca_analysis.py. The anion "sulfur affinity" feature was deliberately not included,
since assigning it by hand would encode the known NTf2 > PF6 > BF4 > SCN > Cl trend
directly into a feature.

Metal-complex cations and anions carry is_metal_complex_* = 1. For anions this also
means the continuous features are missing (NaN), which XGBoost handles natively.

The `confidence` fields (cation_confidence, anion_confidence) are kept in the dataset for
traceability but are not model inputs. They could be used for a sensitivity check that
drops low-confidence rows.
"""
from dataclasses import dataclass


@dataclass
class CationFeatures:
    cation_bulkiness: float       # PC1: MolWt / MolMR / rotatable-bond composite (58% of variance)
    cation_hbond_strength: float  # PC2: TPSA / NumHDonors composite (25% of variance)
    cation_pi_strength: float     # PC3: aromatic ring count (14% of variance)
    is_metal_complex_cation: int  # 1 for Imidazolium-Fe, 3,4-Methylpyridinium-Zn, NMP.SnCl2
    confidence: str               # 'high'/'medium'/'low' -- traceability for generic-class assignments


@dataclass
class AnionFeatures:
    anion_size_polarizability: float   # PC1: MolWt / MolMR / TPSA composite (56% of variance)
    anion_charge_delocalization: float # PC2: F-count vs literature beta rank (29% of variance)
    is_metal_complex_anion: int        # 1 for FeCl4-, AlCl4-, SnCl2 complex, FeCl3/Cl-, Cl-/ZnCl2
    confidence: str


@dataclass
class SoluteFeatures:
    solute_aromaticity: float          # NumAromaticRings (RDKit, exact)
    solute_sulfur_count: float         # NumSulfur (RDKit, exact)
    solute_size_hydrophobicity: float  # MolWt or MolMR (RDKit, exact)


@dataclass
class SystemConditions:
    temperature: float
    il_oil_ratio: float
    method: str
    time: float


@dataclass
class ILExtractionSystem:
    cation: CationFeatures
    anion: AnionFeatures
    solute: SoluteFeatures
    conditions: SystemConditions
