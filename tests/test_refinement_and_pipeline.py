import json
import numpy as np
import pandas as pd
import scipy.sparse as sp
import pytest
from src.parameters import Parameters
from src.refine_cluster import refine_cluster
from src.refine.common import local_embedding, cosine_graph
from src.refine import band1_refine, band2_refine


def test_all_refinement_config_values_reach_detectors(tmp_path,monkeypatch):
    import src.refine_cluster as module
    p=Parameters({'output_folder':str(tmp_path),'random_seed':81,'threads':2,
                  'npca_b2':7,'knn_b2':13,'npca_b1':4,'knn_b1':11,
                  'resolution_b2':.7,'mix_alpha_b2':.3,'size_min_abs_b2':4,
                  'size_min_b2':.02,'size_min_floor_b2':3,'size_min_fraction_total_b2':.01,
                  'gene_weights_b2':{'g1':.5},'gene_weights_b1':{'g2':.8},
                  'parent_min_size_b1':8,'parent_size_margin_b1':2,
                  'seed_top_frac_b1':.2,'seed_mad_k_b1':1.,'grow_q_b1':.8,
                  'min_comp_size_b1':3,'s_mad_accept_b1':.2,
                  'propagate_border_b1':True,'prop_steps_b1':3,'prop_pmin_b1':.1,
                  'stability_resolution_b1':.9,
                  **{f'{key}_{b}':v for b in ('b1','b2') for key,v in
                      [('use_arctan',True),('conn',.2),('auc_min',.7),('n_markers_min',0),
                       ('stab_bootstrap',3),('stab_frac',.6),('stab',.1),
                       ('knn_mode','mutual'),('leiden_n_iterations',2),
                       ('svd_n_iter',3),('svd_n_oversamples',5),('svd_tol',.001)]}})
    calls={}
    def detector(b):
        def run(mat,genes,labels,selected,**kw):
            calls[b]=kw
            return labels,pd.DataFrame()
        return run
    monkeypatch.setattr(module,'detect_rare_B2',detector('b2'))
    monkeypatch.setattr(module,'detect_ultrarare_B1',detector('b1'))
    G=sp.eye(10,format='csr')
    refine_cluster(p,G,pd.Index([f'g{i}' for i in range(10)]),np.zeros(10),[[]]*5,G)
    for b in ('b1','b2'):
        c=calls[b]
        assert c['random_state']==81 and c['knn_n_jobs']==2
        assert c['n_pcs']==getattr(p,f'npca_{b}') and c['k_knn']==getattr(p,f'knn_{b}')
        for key in ('use_arctan','auc_min','n_markers_min','stab_bootstrap','stab_frac','knn_mode',
                    'knn_row_normalize','leiden_n_iterations'):
            assert c[key]==getattr(p,f'{key}_{b}')
        assert c['conn_min']==getattr(p,f'conn_{b}') and c['stab_min']==getattr(p,f'stab_{b}')
        assert c['svd_options']==p.svd_options(b)
    for key in ('seed_top_frac','seed_mad_k','grow_q','min_comp_size','s_mad_accept',
                'parent_min_size','parent_size_margin','propagate_border','prop_steps','prop_pmin','stability_resolution'):
        assert calls['b1'][key]==getattr(p,f'{key}_b1')
    for key,target in [('resolution','resolution_b2'),('mix_alpha','mix_alpha_b2'),
                       ('size_min_abs','size_min_abs_b2'),('size_min_frac_parent','size_min_b2'),
                       ('size_min_floor','size_min_floor_b2'),('size_min_fraction_total','size_min_fraction_total_b2')]:
        assert calls['b2'][key]==getattr(p,target)
    assert calls['b2']['A_global'] is G


def test_svd_seed_reaches_both_bands(monkeypatch):
    import src.refine.common as common
    seen=[]
    class Spy:
        def __init__(self,**kwargs):seen.append(kwargs)
        def fit_transform(self,X):return np.ones((X.shape[0],2))
    monkeypatch.setattr(common,'TruncatedSVD',Spy)
    X=sp.csr_matrix(np.ones((4,8)))
    for mod in (band1_refine,band2_refine):
        mod._pca_from_rows(X,n_components=2,random_state=71,n_iter=3)
    assert [d['random_state'] for d in seen]==[71,71]
    assert all(d['n_iter']==3 for d in seen)


def test_local_embedding_repeatable_and_small_graph():
    X=sp.csr_matrix(np.random.default_rng(31).normal(size=(20,40)))
    np.testing.assert_array_equal(local_embedding(X,5,77),local_embedding(X,5,77))
    A=cosine_graph(np.ones((4,2)),k=2)
    assert np.isfinite(A.data).all() and not np.any(A.diagonal())
    assert cosine_graph(np.ones((1,2)),k=10).shape==(1,1)


@pytest.mark.parametrize('module',[band1_refine,band2_refine])
def test_bootstrap_seed_fixed_but_samples_advance(module,monkeypatch):
    import leidenalg
    observed=[]
    original=leidenalg.find_partition
    def spy(graph,*args,**kwargs):
        observed.append((kwargs['seed'],tuple(graph.es['weight'])))
        return original(graph,*args,**kwargs)
    monkeypatch.setattr(leidenalg,'find_partition',spy)
    rng=np.random.default_rng(2)
    A=rng.random((12,12));A=(A+A.T)/2;np.fill_diagonal(A,0)
    result=module._bootstrap_stability(sp.csr_matrix(A),np.arange(12)<5,n_boot=4,frac=.6,seed=51,n_iterations=2)
    assert 0<=result<=1
    assert [seed for seed,_ in observed]==[51]*4
    assert len({w for _,w in observed})>1


def test_full_h5ad_pipeline_twice(tmp_path):
    import anndata as ad
    from src.cell_identify import cell_identify
    rng=np.random.default_rng(4)
    X=rng.poisson(1.5,size=(72,40))
    X[:36,:10]+=rng.poisson(7,size=(36,10))
    X[36:,10:20]+=rng.poisson(7,size=(36,10))
    adata=ad.AnnData(sp.csr_matrix(X),obs=pd.DataFrame({'cell_type':pd.Categorical(['a']*36+['b']*36)},index=[f'c{i}' for i in range(72)]))
    source=tmp_path/'input.h5ad';adata.write_h5ad(source)
    config={'raw_filename':str(source),'min_genes':0,'min_cells':1,'random_seed':123,
            'knn_k':6,'npca_b2':4,'knn_b2':5,'npca_b1':3,'knn_b1':4,
            'size_min_abs_b2':3,'conn_b2':0.,'stab_b2':0.,'n_markers_min_b2':0,
            'conn_b1':0.,'stab_b1':0.,'n_markers_min_b1':0,
            'seed_top_frac_b1':.3,'seed_mad_k_b1':0.,'grow_q_b1':.6,
            'min_comp_size_b1':2,'s_mad_accept_b1':0.,'parent_min_size_b1':3,'parent_size_margin_b1':0,
            'stab_bootstrap_b2':2,'stab_bootstrap_b1':2,
            'bands':[dict(name=b,score_weights={'fano':1.},idf_min=None,n_genes=25) for b in ['B5','B4','B3','B2','B1']]}
    a=cell_identify({**config,'output_folder':str(tmp_path/'a')})
    b=cell_identify({**config,'output_folder':str(tmp_path/'b')})
    np.testing.assert_array_equal(a['initial_labels'],b['initial_labels'])
    np.testing.assert_array_equal(a['refined_labels'],b['refined_labels'])
    assert a['ARI']==b['ARI'] and a['NMI']==b['NMI']
    # A fresh interpreter must reproduce the same barcode assignments too.
    import subprocess, sys
    third = {**config, 'output_folder': str(tmp_path/'c')}
    config_file=tmp_path/'fresh.json';config_file.write_text(json.dumps(third))
    run=subprocess.run([sys.executable,'main.py','--config',str(config_file)],capture_output=True,text=True)
    assert run.returncode==0, run.stderr
    pd.testing.assert_frame_equal(pd.read_csv(tmp_path/'a/refined_cluster_output.csv'),
                                  pd.read_csv(tmp_path/'c/refined_cluster_output.csv'))
    meta=json.loads((tmp_path/'a/run_metadata.json').read_text())
    assert meta['random_seed']==123 and meta['threads']==1
    assert len(meta['input_sha256'])==64
    for name in ('resolved_config.json','band_summary.json','refined_cluster_output.csv',
                 'refine_b1_embeddings.csv','refine_b2_embeddings.csv'):
        assert (tmp_path/'a'/name).exists()
