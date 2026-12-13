# Predicting Ionic Liquid Desulfurization Efficiency

Ionic liquids can pull sulfur compounds out of fuel, but there are many possible cation and anion pairs and testing them in the lab is slow. This project uses XGBoost to predict which efficiency range a given system falls in: **0–40%, 40–80% or 80–100%**.

## Data

164 experimental data points covering 52 ionic liquids, compiled from published studies.

| Feature group | Columns |
|---|---|
| Cation | bulkiness, H-bond strength, π-interaction strength, metal complex flag |
| Anion | size/polarizability, charge delocalization, metal complex flag |
| Sulfur compound | aromaticity, sulfur count, size/hydrophobicity |
| Conditions | temperature, time, IL:oil ratio, extraction method (EDS, OEDS, ECODS) |

Class counts: 32 (0–40%), 80 (40–80%), 52 (80–100%).

### How the features were built

Cation, anion and solute descriptors are computed with RDKit and reduced with PCA (code in `descriptors/`).

- **Cations** are mostly generic classes with no chain length specified, so each class is represented by one simple compound (e.g. 1,3-dimethylimidazolium for "Imidazolium"). Three PCA components become `cation_bulkiness`, `cation_hbond_strength` and `cation_pi_strength`.
- **Anions** are computed from exact SMILES. Two PCA components become `anion_size_polarizability` and `anion_charge_delocalization`. The latter mixes fluorine count with a literature ranking of H-bond basicity (Venkatraman & Lethesh, 2019).
- **Metal-complex ions** (e.g. FeCl₄⁻, ZnCl₂ systems) carry a binary flag. Their continuous anion features are left missing (15 rows), which XGBoost handles natively.
- **Sulfur compounds** use exact RDKit values: aromatic ring count, sulfur count and molecular weight.

`python descriptors/verify_features.py` checks that these files reproduce the descriptor columns in the dataset.

## Results

| Evaluation | Accuracy | Macro F1 |
|---|---|---|
| Stratified 5-fold CV | 0.714 ± 0.103 | 0.676 ± 0.113 |
| Single 80/20 split (33 test rows) | 0.818 | 0.803 |
| Always predict the majority class | 0.49 | 0.22 |

The cross-validation score is the one to rely on. The single split is a favorable draw: fold accuracy ranges from 0.58 to 0.85.

![Confusion matrix pooled across 5 folds](results/confusion_matrix_pooled_cv.png)

### What drives the predictions

Extraction method is by far the most important feature by gain. EDS is plain extraction, while OEDS and ECODS add an oxidation step, and they reach much higher efficiencies in this dataset. The gap persists when restricted to [BMIM][BF4] and [OMIM][BF4].

![Mean efficiency by method](results/efficiency_by_method.png)

## Limitations

- The dataset is small, so scores vary widely between folds.
- Folds are split by row, so the same ionic liquid can appear in both training and test sets. These scores do not measure performance on unseen ionic liquids.
- Cations are described by class, not exact structure. For example, all 23 imidazolium ionic liquids share identical cation features, so [BMIM][BF4] and [OMIM][BF4] look the same to the model.
- The data comes from different studies with different experimental setups.
- The method comparison is observational. The controlled subset is small (35 rows, only 5 of them OEDS) and does not hold other conditions fixed.

## Run it

```bash
pip install -r requirements.txt
jupyter notebook desulfurization_classifier.ipynb
```

Run all cells. Figures are saved to `results/`.

To regenerate the descriptors (needs RDKit), run from the repo root:

```bash
python descriptors/cation_descriptors.py
python descriptors/anion_descriptors.py
python descriptors/solute_descriptors.py
python descriptors/pca_analysis.py
python descriptors/verify_features.py
```

## Layout

```
├── desulfurization_classifier.ipynb   # model and evaluation
├── data/
│   ├── desulfurization_dataset.csv    # model-ready dataset
│   └── descriptors/                   # RDKit and PCA outputs
├── descriptors/                       # feature construction scripts
├── results/                           # figures
└── requirements.txt
```

## Author

Jaime Mizrahi
