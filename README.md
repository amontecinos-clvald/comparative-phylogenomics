# Comparative phylogenomics

24 independently generated protein families across four synthetic taxa. OrthoFinder infers orthogroups; MAFFT aligns inferred single-copy groups; IQ-TREE estimates gene trees and a concatenated maximum-likelihood tree with ultrafast bootstrap. Membership is compared with the generating design; the expected unrooted split is AB|CD. No claim of gene-tree reconciliation or biological orthology from artificial sequences.

## Reproduce
```bash
python3 scripts/retry_benchmark.py --self-test
python3 scripts/retry_benchmark.py --project P11 --env-root /path/to/conda/envs --out run --threads 4
```

All sequences are generated independently at runtime; no unpublished biological data are distributed. See the observed integration status below.


The original OrthoFinder run failed to recover the expected families. The retry uses a BLAST search backend; reciprocal best-hit cliques are a separate fallback, not OrthoFinder results. The family identifiers are used only for evaluation.

## Observed integration status

| Stage | Status | Scope |
|---|---|---|
| OrthoFinder_BLAST | FAIL | 0/24 expected single-copy families; alternative search backend |
| BLASTP_RBH | PASS | 24/24; reciprocal best-hit cliques, not OrthoFinder |
| MAFFT | PASS | 24 groups aligned using BLASTP reciprocal best-hit cliques |
| gene_trees | PASS | 24 inferred gene trees |
| IQ-TREE | PASS | Concatenated ML tree, 1000 ultrafast bootstraps; expected split True |

![gene_tree_concordance](figures/gene_tree_concordance.svg)

![orthology](figures/orthology.svg)

