"""Validated, backward-compatible flat JSON configuration.

DEFAULTS is the authoritative list of accepted fields. The complete example in
cfg/config_all_parameters.json and docs/CONFIG_REFERENCE.md are generated from it.
"""
from copy import deepcopy
import json
import math
from pathlib import Path
import re
import warnings

DEFAULT_RANDOM_SEED = 1453

DEFAULTS = {
    'raw_filename': '', 'output_folder': 'result',
    'cell_type_column': 'cell_type', 'gene_name_column': 'Gene',
    'random_seed': DEFAULT_RANDOM_SEED, 'threads': 1, 'overwrite_output': False,
    'min_cells': 3, 'min_genes': 1000, 'expression_cutoff': 0.0,
    'log2_cutoffl': 0.0, 'log2_cutoffh': 20.0, 'mir_regex': 'MIR|Mir',
    'filter_log2_eps': 0.1, 'gini_unbiased': True, 'log2_eps': 0.0,
    'palma_alpha': 1e-6, 'palma_upper': 0.1, 'palma_lower': 0.4, 'palma_winsor': 0.0,
    'detrend_gini': True, 'detrend_palma': True,
    'gini_lowess_span': 0.9, 'gini_lowess_outlier': 0.75,
    'palma_lowess_span': 0.9, 'palma_lowess_outlier': 0.75, 'lowess_iterations': 0,
    'fano_nfeatures': 500, 'gini_nfeatures': 500, 'palma_nfeatures': 500,
    'b2_nfeatures': 500, 'b1_nfeatures': 500,
    'b2_gini': 0.45, 'b2_palma': 0.55, 'b1_gini': 0.6, 'b1_palma': 0.4,
    'fano_balance': 0.35, 'gini_balance': 0.4, 'palma_balance': 0.25,
    'bands': None, 'band_weights': None,
    'activation': 'binarize', 'jaccard_gamma': 0.9,
    'graph_method': 'knn', 'distance_metric': 'jaccard',
    'knn_k': 30, 'knn_mode': 'union', 'knn_sym_weight': 'max',
    'knn_block_size': 4096, 'knn_ensure_binary': True,
    'euclidean_similarity': 'reciprocal', 'euclidean_sigma': None,
    'radius_eps': None, 'radius_block_size': 2048,
    'graphmix_normalize': 'none', 'graphmix_symmetrize': 'none',
    'graphmix_clip_range': None, 'graphmix_prune_topk': None,
    'clustering': 'leiden', 'leiden_resolution': 1.0, 'leiden_n_iterations': -1,
    'clustering_batch_edges': 1000000,
    'louvain_resolution_like': None, 'louvain_loops_strategy': 'degree',
    'dbscan_eps': 0.3, 'dbscan_minpts': 3,
    'refine_b2_enabled': True, 'refine_b1_enabled': True,
    'npca_b2': 20, 'knn_b2': 20, 'resolution_b2': 1.5, 'mix_alpha_b2': 0.7,
    'size_min_abs_b2': None, 'size_min_b2': 0.001,
    'size_min_floor_b2': 10, 'size_min_fraction_total_b2': 0.003,
    'conn_b2': 0.5, 'auc_min_b2': 0.8, 'n_markers_min_b2': 1,
    'stab_bootstrap_b2': 20, 'stab_frac_b2': 0.8, 'stab_b2': 0.5,
    'npca_b1': 15, 'knn_b1': 20,
    'seed_top_frac_b1': 0.005, 'seed_mad_k_b1': 3.0, 'grow_q_b1': 0.95,
    'min_comp_size_b1': 5, 's_mad_accept_b1': 1.0,
    'parent_min_size_b1': 20, 'parent_size_margin_b1': 5,
    'conn_b1': 0.5, 'auc_min_b1': 0.85, 'n_markers_min_b1': 1,
    'stab_bootstrap_b1': 20, 'stab_frac_b1': 0.8, 'stab_b1': 0.5,
    'stability_resolution_b1': 1.5,
    'propagate_border_b1': False, 'prop_steps_b1': 2, 'prop_pmin_b1': 0.8,
}
for _band in ('b2', 'b1'):
    DEFAULTS.update({
        f'use_arctan_{_band}': False, f'gene_weights_{_band}': None,
        f'knn_mode_{_band}': 'union', f'knn_row_normalize_{_band}': True,
        f'leiden_n_iterations_{_band}': -1,
        f'svd_algorithm_{_band}': 'randomized', f'svd_n_iter_{_band}': 5,
        f'svd_n_oversamples_{_band}': 10,
        f'svd_power_iteration_normalizer_{_band}': 'auto', f'svd_tol_{_band}': 0.0,
    })

ALIASES = {'n_pcs': 'npca_b2', 'mix_alpha': 'mix_alpha_b2',
           'n_pcs_b2': 'npca_b2', 'n_pcs_b1': 'npca_b1'}
DEPRECATED = {'method', 'pval_threshold'}  # previously read, but never used
BAND_IDS = ('B5', 'B4', 'B3', 'B2', 'B1')


def _number(value, key, lo=None, hi=None, *, integer=False, open_lo=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f'{key} must be a finite number')
    if integer and not isinstance(value, int):
        raise ValueError(f'{key} must be an integer')
    if lo is not None and (value <= lo if open_lo else value < lo):
        raise ValueError(f'{key} must be {">" if open_lo else ">="} {lo}')
    if hi is not None and value > hi:
        raise ValueError(f'{key} must be <= {hi}')


class Parameters:
    def __init__(self, config_filename):
        if isinstance(config_filename, dict):
            config = deepcopy(config_filename)
        else:
            with open(config_filename, encoding='utf-8') as handle:
                config = json.load(handle)
        if not isinstance(config, dict):
            raise ValueError('Configuration must be a JSON object')
        for old, new in ALIASES.items():
            if old in config:
                if new in config and config[new] != config[old]:
                    raise ValueError(f'Conflicting {old} and {new}')
                config[new] = config.pop(old)
        for old in DEPRECATED:
            if old in config:
                warnings.warn(f'{old} had no effect in the pipeline and is deprecated', UserWarning)
                config.pop(old)
        for shortcut, fields in {
            'ngeneral': ('fano_nfeatures', 'gini_nfeatures', 'palma_nfeatures'),
            'nrefine': ('b2_nfeatures', 'b1_nfeatures'),
        }.items():
            if shortcut in config:
                if config.get('bands') is not None:
                    raise ValueError(f'{shortcut} cannot be combined with explicit bands')
                value = config.pop(shortcut)
                _number(value, shortcut, 1, integer=True)
                for field in fields:
                    if field in config and config[field] != value:
                        raise ValueError(f'Conflicting {shortcut} and {field}; use one representation')
                    config[field] = value
        unknown = set(config) - set(DEFAULTS)
        if unknown:
            raise ValueError('Unknown configuration fields: ' + ', '.join(sorted(unknown)))
        values = deepcopy(DEFAULTS)
        values.update(config)
        self.__dict__.update(values)
        self.validate()

    def validate(self):
        for key, default in DEFAULTS.items():
            value = getattr(self, key)
            if isinstance(default, bool):
                if not isinstance(value, bool):
                    raise ValueError(f'{key} must be true or false')
            elif isinstance(default, int):
                _number(value, key, integer=True)
            elif isinstance(default, float):
                _number(value, key)
            elif isinstance(default, str) and not isinstance(value, str):
                raise ValueError(f'{key} must be a string')
        for key in ('raw_filename', 'output_folder', 'cell_type_column', 'gene_name_column'):
            if key != 'raw_filename' and not getattr(self, key).strip():
                raise ValueError(f'{key} cannot be empty')
        re.compile(self.mir_regex)
        _number(self.random_seed, 'random_seed', 0, 2**32-1, integer=True)
        _number(self.threads, 'threads', 1, integer=True)
        for key in ('min_cells', 'min_genes', 'expression_cutoff', 'filter_log2_eps', 'log2_eps', 'lowess_iterations'):
            _number(getattr(self, key), key, 0)
        if self.log2_cutoffl > self.log2_cutoffh:
            raise ValueError('log2_cutoffl must not exceed log2_cutoffh')
        for key in ('palma_upper', 'palma_lower', 'jaccard_gamma',
                    'gini_lowess_span', 'palma_lowess_span'):
            _number(getattr(self, key), key, 0, 1, open_lo=True)
        _number(self.palma_alpha, 'palma_alpha', 0, open_lo=True)
        _number(self.palma_winsor, 'palma_winsor', 0, 0.499999999)
        for key in ('gini_lowess_outlier', 'palma_lowess_outlier'):
            _number(getattr(self, key), key, 0, 1)
        for key in ('fano_nfeatures', 'gini_nfeatures', 'palma_nfeatures', 'b2_nfeatures', 'b1_nfeatures',
                    'knn_k', 'knn_block_size', 'radius_block_size', 'clustering_batch_edges', 'dbscan_minpts'):
            _number(getattr(self, key), key, 1, integer=True)
        for key in ('b2_gini', 'b2_palma', 'b1_gini', 'b1_palma', 'fano_balance', 'gini_balance', 'palma_balance'):
            _number(getattr(self, key), key, 0)
        enums = {
            'activation': ('binarize', 'arctan', 'none'), 'graph_method': ('knn', 'radius'),
            'distance_metric': ('jaccard', 'euclidean', 'l2'), 'knn_mode': ('union', 'mutual'),
            'knn_sym_weight': ('max', 'mean', 'min'), 'euclidean_similarity': ('reciprocal', 'gaussian'),
            'graphmix_normalize': ('none', 'row_l1', 'max'),
            'graphmix_symmetrize': ('none', 'max', 'mean', 'min', 'sum'),
            'clustering': ('leiden', 'louvain', 'dbscan'), 'louvain_loops_strategy': ('degree', 'uniform'),
        }
        for b in ('b1', 'b2'):
            enums.update({f'knn_mode_{b}': ('union', 'mutual'),
                          f'svd_algorithm_{b}': ('randomized', 'arpack'),
                          f'svd_power_iteration_normalizer_{b}': ('auto', 'QR', 'LU', 'none')})
        for key, choices in enums.items():
            if getattr(self, key) not in choices:
                raise ValueError(f'{key} must be one of {choices}')
        for key in ('leiden_n_iterations', 'leiden_n_iterations_b2', 'leiden_n_iterations_b1'):
            v = getattr(self, key)
            if v != -1 and v < 1:
                raise ValueError(f'{key} must be -1 or a positive integer')
        for key in ('leiden_resolution', 'resolution_b2', 'stability_resolution_b1', 'dbscan_eps'):
            _number(getattr(self, key), key, 0, open_lo=True)
        for key in ('euclidean_sigma', 'louvain_resolution_like'):
            if getattr(self, key) is not None:
                _number(getattr(self, key), key, 0, open_lo=True)
        if self.radius_eps is not None:
            _number(self.radius_eps, 'radius_eps', 0, 1)
        if self.distance_metric == 'jaccard' and not self.knn_ensure_binary and self.activation != 'binarize':
            raise ValueError('Unbinarized Jaccard requires binary activation or knn_ensure_binary=true')
        if self.graph_method == 'radius':
            if self.distance_metric != 'jaccard' or self.activation != 'binarize':
                raise ValueError('radius graph requires binarize activation and Jaccard metric')
            _number(self.dbscan_eps if self.radius_eps is None else self.radius_eps, 'effective radius_eps', 0, 1)
        if self.graphmix_prune_topk is not None:
            _number(self.graphmix_prune_topk, 'graphmix_prune_topk', 1, integer=True)
        if self.graphmix_clip_range is not None:
            if not isinstance(self.graphmix_clip_range, list) or len(self.graphmix_clip_range) != 2:
                raise ValueError('graphmix_clip_range must be null or [min, max]')
            lo, hi = self.graphmix_clip_range
            if lo is not None: _number(lo, 'graphmix_clip_range[0]', 0)
            if hi is not None: _number(hi, 'graphmix_clip_range[1]', 0, open_lo=True)
            if lo is not None and hi is not None and lo > hi:
                raise ValueError('graphmix clip minimum must not exceed maximum')
        for b in ('b2', 'b1'):
            for stem in ('npca', 'knn', 'svd_n_oversamples', 'stab_bootstrap'):
                _number(getattr(self, f'{stem}_{b}'), f'{stem}_{b}', 1, integer=True)
            for stem in ('svd_n_iter', 'n_markers_min'):
                _number(getattr(self, f'{stem}_{b}'), f'{stem}_{b}', 0, integer=True)
            _number(getattr(self, f'svd_tol_{b}'), f'svd_tol_{b}', 0)
            for stem in ('conn', 'auc_min', 'stab'):
                _number(getattr(self, f'{stem}_{b}'), f'{stem}_{b}', 0, 1)
            _number(getattr(self, f'stab_frac_{b}'), f'stab_frac_{b}', 0, 1, open_lo=True)
            weights = getattr(self, f'gene_weights_{b}')
            if weights is not None:
                if not isinstance(weights, dict): raise ValueError(f'gene_weights_{b} must be an object or null')
                for gene, weight in weights.items(): _number(weight, f'gene_weights_{b}.{gene}', 0, 1)
        for key in ('mix_alpha_b2', 'size_min_b2', 'size_min_fraction_total_b2', 'grow_q_b1', 'prop_pmin_b1'):
            _number(getattr(self, key), key, 0, 1)
        _number(self.seed_top_frac_b1, 'seed_top_frac_b1', 0, 1, open_lo=True)
        for key in ('size_min_floor_b2', 'min_comp_size_b1', 'parent_min_size_b1', 'prop_steps_b1'):
            _number(getattr(self, key), key, 1, integer=True)
        _number(self.parent_size_margin_b1, 'parent_size_margin_b1', 0, integer=True)
        for key in ('seed_mad_k_b1', 's_mad_accept_b1'):
            _number(getattr(self, key), key, 0)
        if self.size_min_abs_b2 is not None:
            _number(self.size_min_abs_b2, 'size_min_abs_b2', 1, integer=True)
        if self.propagate_border_b1 and not self.knn_row_normalize_b1:
            raise ValueError('B1 border propagation requires knn_row_normalize_b1=true')
        bands = self.resolved_bands()
        if not isinstance(bands, list) or len(bands) != 5:
            raise ValueError('bands must contain exactly B5, B4, B3, B2, B1 in that order')
        for bid, band in zip(BAND_IDS, bands):
            if not isinstance(band, dict) or set(band) != {'name', 'score_weights', 'idf_min', 'n_genes'}:
                raise ValueError(f'{bid}: require name, score_weights, idf_min, n_genes')
            if not isinstance(band['name'], str) or not band['name']:
                raise ValueError(f'{bid}.name must be a nonempty string')
            _number(band['n_genes'], f'{bid}.n_genes', 1, integer=True)
            if band['idf_min'] is not None: _number(band['idf_min'], f'{bid}.idf_min', 0)
            w = band['score_weights']
            if not isinstance(w, dict) or not w or set(w) - {'fano', 'gini', 'palma'}:
                raise ValueError(f'{bid}.score_weights supports fano, gini, palma only')
            for key, val in w.items(): _number(val, f'{bid}.{key}', 0)
            if sum(w.values()) <= 0: raise ValueError(f'{bid} needs a positive score weight')
        weights = self.resolved_band_weights()
        if not isinstance(weights, list) or len(weights) != 5:
            raise ValueError('band_weights must have five entries in B5 to B1 order')
        for val in weights: _number(val, 'band_weights', 0)
        if sum(weights) <= 0: raise ValueError('At least one graph weight must be positive')

    def resolved_bands(self):
        if self.bands is not None:
            return deepcopy(self.bands)
        return [
            dict(name='50-30', score_weights={'fano': 1.0}, idf_min=0.0, n_genes=self.fano_nfeatures),
            dict(name='30-10', score_weights={'gini': 1.0}, idf_min=0.0, n_genes=self.gini_nfeatures),
            dict(name='10-3', score_weights={'palma': 1.0}, idf_min=3.5, n_genes=self.palma_nfeatures),
            dict(name='3-1', score_weights={'gini': self.b2_gini, 'palma': self.b2_palma}, idf_min=1.0, n_genes=self.b2_nfeatures),
            dict(name='1-0.1', score_weights={'gini': self.b1_gini, 'palma': self.b1_palma}, idf_min=3.5, n_genes=self.b1_nfeatures),
        ]

    def resolved_band_weights(self):
        return deepcopy(self.band_weights) if self.band_weights is not None else [self.fano_balance, self.gini_balance, self.palma_balance, 0.0, 0.0]

    def to_dict(self):
        return {key: deepcopy(getattr(self, key)) for key in DEFAULTS}

    def resolved_dict(self):
        result = self.to_dict()
        result['bands'] = self.resolved_bands()
        result['band_weights'] = self.resolved_band_weights()
        return result

    def save(self, path):
        Path(path).write_text(json.dumps(self.resolved_dict(), indent=2, ensure_ascii=False) + '\n', encoding='utf-8')

    def svd_options(self, band):
        return {key: getattr(self, f'svd_{key}_{band}') for key in
                ('algorithm', 'n_iter', 'n_oversamples', 'power_iteration_normalizer', 'tol')}


def apply_overrides(base, overrides):
    """CLI overrides replace base values, including aliases/group shortcuts."""
    merged = deepcopy(base)
    for alias, canonical in ALIASES.items():
        if alias in merged:
            if canonical in merged and merged[canonical] != merged[alias]:
                raise ValueError(f'Conflicting {alias} and {canonical} in base config')
            merged[canonical] = merged.pop(alias)
    updates = deepcopy(overrides)
    for alias, canonical in ALIASES.items():
        if alias in updates:
            if canonical in updates and updates[canonical] != updates[alias]:
                raise ValueError(f'Conflicting overrides {alias} and {canonical}')
            updates[canonical] = updates.pop(alias)
    for shortcut, fields, indices in (
        ('ngeneral', ('fano_nfeatures','gini_nfeatures','palma_nfeatures'), (0,1,2)),
        ('nrefine', ('b2_nfeatures','b1_nfeatures'), (3,4)),
    ):
        if shortcut not in updates:
            continue
        value=updates.pop(shortcut)
        _number(value, shortcut, 1, integer=True)
        for field in fields:
            if field in updates and updates[field] != value:
                raise ValueError(f'Conflicting overrides {shortcut} and {field}')
            updates[field]=value
        effective_bands=updates.get('bands',merged.get('bands'))
        if effective_bands is not None:
            effective_bands=deepcopy(effective_bands)
            for i in indices: effective_bands[i]['n_genes']=value
            updates['bands']=effective_bands
        merged.pop(shortcut,None)
    merged.update(updates)
    return merged
