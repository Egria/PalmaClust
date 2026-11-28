import json
import numpy as np
from pathlib import Path
from .select_genes import select_genes
from .activate import make_binary
from .graph.make_graph import make_graph
from .graph.graph_mix import mix_knn_graphs


def make_channel_graphs(params, gene_stats, matrix, genes_f, labels, cells_f, cells,
                        b5=None, b4=None, b3=None, b2=None, b1=None,
                        bands=None, band_weights=None):
    """Build five affinity graphs; keep legacy explicit function overrides."""
    if bands is None:
        specs = params.resolved_bands()
        for spec, override in zip(specs, (b5, b4, b3, b2, b1)):
            if override is not None:
                spec['score_weights'] = override
        bands = [(s['name'], s['score_weights'], s['idf_min'], s['n_genes']) for s in specs]
    if len(bands) != 5:
        raise ValueError('Expected five bands in B5, B4, B3, B2, B1 order')
    if band_weights is None:
        band_weights = params.resolved_band_weights()
    band_graphs, band_genes, details = [], [], []
    for name, scores, idf_min, n_genes in bands:
        genes, _ = select_genes(params, gene_stats, scores, n_genes, idf_min)
        if len(genes) == 0:
            raise ValueError(f'Band {name} has no genes; lower its idf_min or check QC')
        activated, zero_cells = make_binary(params, matrix, genes_f, genes)
        band_graphs.append(make_graph(params, activated))
        band_genes.append(genes)
        details.append(dict(name=name, score_weights=scores, idf_min=idf_min,
                            requested_genes=n_genes, selected_genes=len(genes),
                            zero_active_cells=int(zero_cells.sum())))
    graph = mix_knn_graphs(
        band_graphs, band_weights, is_distance=False,
        per_graph_normalize=params.graphmix_normalize,
        symmetrize=params.graphmix_symmetrize,
        clip_range=params.graphmix_clip_range, prune_topk=params.graphmix_prune_topk,
    )
    # Downstream clustering and refinement share one undirected affinity graph.
    # 'none' is safe for symmetric inputs; require an explicit policy otherwise.
    difference = graph - graph.T
    if difference.nnz:
        scale = max(1.0, float(np.max(np.abs(graph.data))))
        if np.max(np.abs(difference.data)) > 1e-12 * scale:
            raise ValueError('The mixed graph is asymmetric; set graphmix_symmetrize=max, mean, min or sum')
        graph = (graph + graph.T) * 0.5  # roundoff from duplicate-edge summation
    Path(params.output_folder, 'band_summary.json').write_text(
        json.dumps(dict(bands=details, graph_weights=list(band_weights)), indent=2) + '\n', encoding='utf-8')
    return graph, band_genes
