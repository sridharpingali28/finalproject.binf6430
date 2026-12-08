import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

IN  = "/scratch/ramaraj.s/icm_group/data/ICM_scportal_05.24.2022.h5ad"
OUT = "/scratch/varada.sr/icm_partB/results/pseudobulk"
CT, DON, MIN_NUC = "cell_type_leiden0.5", "donor_id", 25
os.makedirs(OUT, exist_ok=True)

ad = sc.read_h5ad(IN)
obs = ad.obs.copy()
obs[CT] = obs[CT].astype(str)
obs[DON] = obs[DON].astype(str)
obs["disease"] = obs["disease"].astype(str)

# 1. Both matrices should hold integer counts
layers = {"cellbender": sp.csr_matrix(ad.X),
          "cellranger": sp.csr_matrix(ad.layers["cellranger_raw"])}
for name, M in layers.items():
    d = M.data
    print(f"{name}: nnz={M.nnz:,}  max={d.max():.0f}  integer={np.allclose(d, np.round(d))}")

# 2. Donor metadata: one disease/sex/age value per donor
check = obs.groupby(DON)[["disease", "sex", "age"]].nunique()
assert (check == 1).all().all(), "a donor has conflicting metadata"
meta = obs.groupby(DON)[["disease", "sex", "age"]].first()
meta.to_csv(f"{OUT}/donor_metadata.csv")
print(meta.sort_values("disease"))

# 3. Nuclei per cell type per donor
nuc = pd.crosstab(obs[CT], obs[DON])
nuc.to_csv(f"{OUT}/nuclei_per_celltype_donor.csv")

# 4. Pseudobulk per cell type
groups = sorted(meta["disease"].unique())
summary = []
for ct in sorted(obs[CT].unique()):
    keep = [d for d in nuc.columns if nuc.loc[ct, d] >= MIN_NUC]
    sel = np.where((obs[CT] == ct).values & obs[DON].isin(keep).values)[0]
    donors = obs[DON].values[sel]
    dis = obs["disease"].values[sel]
    onehot = sp.csr_matrix(pd.get_dummies(pd.Categorical(donors, categories=keep)).values.astype(np.float32))
    tag = ct.replace(" ", "_").replace("/", "-")

    for name, M in layers.items():
        pb = (onehot.T @ M[sel]).toarray().T
        pd.DataFrame(np.rint(pb).astype(np.int64), index=ad.var_names, columns=keep) \
          .to_csv(f"{OUT}/{tag}__{name}.csv.gz")

    sub = layers["cellbender"][sel]
    pct = {f"pct_{g}": np.asarray((sub[dis == g] > 0).astype(np.float32).mean(axis=0)).ravel()
           for g in groups if (dis == g).any()}
    pd.DataFrame(pct, index=ad.var_names).to_csv(f"{OUT}/{tag}__pct_expressed.csv.gz")

    n_by_group = meta.loc[keep, "disease"].value_counts().to_dict()
    summary.append({"cell_type": ct, "n_donors": len(keep), "n_nuclei": len(sel),
                    **{f"n_{k}": v for k, v in n_by_group.items()}})
    print(f"{ct:30s} donors={len(keep):2d} {n_by_group}")

pd.DataFrame(summary).to_csv(f"{OUT}/summary.csv", index=False)
print("Done.")
