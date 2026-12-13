# Saved iCAMP runs

| Directory | Role | Samples |
| --- | --- | --- |
| `reviewed_pool_castor/` | Pooled run used by Figure 1 and the supplementary iCAMP figure | 76 soil, porewater, and sediment libraries |

Keep canonical `icamp_result.rds` files, manifests/settings, sample identities,
and inference diagnostics. `pooled_samples.csv` is the sample table as it stood at
the run, with the three network groups used then.

Figure scripts reuse completed results. Distance caches
require matching input hashes, tree-tip order, completion records, and numerical
checks before reuse; checkpoints require the same run identity and versions.
