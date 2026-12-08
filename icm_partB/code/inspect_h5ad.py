import scanpy as sc
ad = sc.read_h5ad('/scratch/ramaraj.s/icm_group/data/ICM_scportal_05.24.2022.h5ad', backed='r')
print(ad)
print(ad.obs.columns.tolist())
print(ad.obs.head(3).T)
print('layers:', list(ad.layers.keys()), '| raw:', ad.raw is not None)
print(ad.X[:5, :5])
for col in ['donor_id', 'disease__ontology_label', 'sex']:
    if col in ad.obs:
        print(ad.obs.groupby(col, observed=True).size())
