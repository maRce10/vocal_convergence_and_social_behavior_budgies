import numpy as np
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
N_PERM, PERC = 20, 95
X = np.load("birdnet_embeddings_bp.npy")
Xs = StandardScaler().fit_transform(X)
obs = PCA().fit(Xs).explained_variance_
rp = np.random.default_rng(2)
null = np.zeros((N_PERM, len(obs)))
for r in range(N_PERM):
    Xp = np.column_stack([rp.permutation(Xs[:, j]) for j in range(Xs.shape[1])])
    null[r] = PCA().fit(Xp).explained_variance_
thr = np.percentile(null, PERC, axis=0)
keep = 0
for k in range(len(obs)):
    if obs[k] > thr[k]: keep = k + 1
    else: break
print("PCs kept:", keep, flush=True)
Z = PCA(n_components=keep).fit_transform(Xs)
np.save("pcs_BirdNET_bp.npy", Z)
print("saved", Z.shape, flush=True)
