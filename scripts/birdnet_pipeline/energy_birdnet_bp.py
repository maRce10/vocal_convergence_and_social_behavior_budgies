"""Energy distances between birds on the BirdNET (2 s noise-padded) parallel-analysis PCs.

Same definition as the MFCC pipeline in stats_v06_energy.qmd:
  energy = 2*mean(D[a,b]) - sum(D[a,a])/(na(na-1)) - sum(D[b,b])/(nb(nb-1))
with D the call-to-call Euclidean distances within a group and block, and within-bird
terms excluding self-pairs. Bootstrap SE from 100 resamples of each bird's calls.
Only birds with at least 10 calls in a block are used (same rule as the MFCC version).
"""
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

import os
WORK = os.environ.get("BIRDNET_WORK", "birdnet_work")  # relative to the project root
N_BOOT = 100
MIN_CALLS = 10
rng = np.random.default_rng(123)

pcs = np.load(f"{WORK}/pcs_BirdNET_bp.npy")
meta = pd.read_csv(f"{WORK}/mfcc_features.csv", usecols=["ID", "group", "block"])
assert len(meta) == len(pcs)
meta["row"] = np.arange(len(meta))

# keep individual/blocks with at least MIN_CALLS calls
counts = meta.groupby(["ID", "block"]).size()
ok = counts[counts >= MIN_CALLS].index
meta = meta.set_index(["ID", "block"]).loc[ok].reset_index()


def energy_from_D(D, ia, ib):
    na, nb = len(ia), len(ib)
    within_a = D[np.ix_(ia, ia)].sum() / (na * (na - 1))
    within_b = D[np.ix_(ib, ib)].sum() / (nb * (nb - 1))
    return 2 * D[np.ix_(ia, ib)].mean() - within_a - within_b


rows = []
for (grp, blk), Y in meta.groupby(["group", "block"]):
    ids = sorted(Y.ID.unique())
    if len(ids) < 2:
        continue
    idx = Y.row.values
    D = cdist(pcs[idx], pcs[idx])
    local = {i: np.where(Y.ID.values == i)[0] for i in ids}
    for a in range(len(ids)):
        for b in range(a + 1, len(ids)):
            ia, ib = local[ids[a]], local[ids[b]]
            boot = np.array([
                energy_from_D(D, rng.choice(ia, len(ia)), rng.choice(ib, len(ib)))
                for _ in range(N_BOOT)
            ])
            rows.append({
                "indiv.1": ids[a], "indiv.2": ids[b], "time": blk,
                "n.calls.1": len(ia), "n.calls.2": len(ib),
                "energy": energy_from_D(D, ia, ib), "energy_se": boot.std(ddof=1)})
    print(f"group {grp} block {blk}: {len(ids)} birds", flush=True)

out = pd.DataFrame(rows)
out.to_csv(f"{WORK}/energy_birdnet_bp.csv", index=False)
print("pairs:", len(out), flush=True)
