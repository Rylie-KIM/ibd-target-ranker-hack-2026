# Evidence-weighted STRING network

- Nodes: 9,655 genes after excluding hard `remove` genes and the explicit `housekeeping` rule
- Isolated nodes: 147 genes whose qualifying STRING links are only outside this dataset
- Edges: 73,867 STRING v12 experimental/database associations at score >= 0.7
- Node weight: equal mean of percentile(DE), percentile(S2), percentile(LR), positive-percentile(fibroblast Geneformer z), and positive-percentile(ITGA4+ macrophage Geneformer z)
- DE: maximum of the fibroblast and myeloid context scores; each context is the mean percentile of absolute log2 fold-change and -log10 adjusted P
- Excluded from node weights: `rwr_score`, `net_degree`, clinical labels and filter metadata
- `weighted_score = string_score * sqrt(source_node_weight * target_node_weight)`; `string_score` remains the primary biological linkage
