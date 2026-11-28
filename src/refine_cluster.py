import numpy as np
import pandas as pd
from .refine.band2_refine import detect_rare_B2
from .refine.band1_refine import detect_ultrarare_B1


def refine_cluster(params, mat, genes, labels, band_genes, global_graph):
    """All refinement hyperparameters come from Parameters, including the seed."""
    current = np.asarray(labels).copy()
    for b, detector, index in (('b2', detect_rare_B2, 3), ('b1', detect_ultrarare_B1, 4)):
        if not getattr(params, f'refine_{b}_enabled'):
            continue
        options = {
            'output_path': params.output_folder, 'random_state': params.random_seed,
            'n_pcs': getattr(params, f'npca_{b}'), 'k_knn': getattr(params, f'knn_{b}'),
            'conn_min': getattr(params, f'conn_{b}'), 'stab_min': getattr(params, f'stab_{b}'),
            'svd_options': params.svd_options(b), 'knn_n_jobs': params.threads,
        }
        for name in ('use_arctan', 'auc_min', 'n_markers_min', 'stab_bootstrap', 'stab_frac',
                     'knn_mode', 'knn_row_normalize', 'leiden_n_iterations'):
            options[name] = getattr(params, f'{name}_{b}')
        weights = getattr(params, f'gene_weights_{b}')
        options[f'{b.upper()}_weights'] = None if weights is None else pd.Series(weights, dtype=float)
        if b == 'b2':
            options.update(
                A_global=global_graph, resolution=params.resolution_b2, mix_alpha=params.mix_alpha_b2,
                size_min_abs=params.size_min_abs_b2, size_min_frac_parent=params.size_min_b2,
                size_min_floor=params.size_min_floor_b2, size_min_fraction_total=params.size_min_fraction_total_b2,
            )
        else:
            for name in ('seed_top_frac', 'seed_mad_k', 'grow_q', 'min_comp_size', 's_mad_accept',
                         'parent_min_size', 'parent_size_margin', 'stability_resolution',
                         'propagate_border', 'prop_steps', 'prop_pmin'):
                options[name] = getattr(params, f'{name}_b1')
        current, _ = detector(mat, genes, current, band_genes[index], **options)
    return current
