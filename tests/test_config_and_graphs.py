import json
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from src.parameters import Parameters, DEFAULTS
from src.detrend import detrend
from src.detrending.gini_lowess import lowess_twopass_detrending
from src.graph.knn_graph import knn_graph_from_binary_B
from src.graph.graph_mix import mix_knn_graphs
from src.graph.make_graph import make_graph
from src.graph.jaccard_radius_graph import jaccard_radius_graph_blockwise
from src.generate_cluster import generate_clusters, affinity_to_distance


@pytest.mark.parametrize('field,value', [('random_seed',-1), ('threads',0), ('knn_k',0),
    ('palma_upper',0), ('mix_alpha_b2',1.1), ('leiden_resolution',-1),
    ('stab_frac_b1',0), ('npca_b2',2.5), ('band_weights',[0]*5), ('mispelled',1)])
def test_reject_invalid(field,value):
    with pytest.raises(ValueError):Parameters({field:value})


def test_aliases_shortcuts_and_independent_pca_knn():
    p=Parameters({'n_pcs':37,'mix_alpha':.4,'ngeneral':101,'nrefine':57})
    assert p.npca_b2==37 and p.knn_b2==20 and p.mix_alpha_b2==.4
    assert [b['n_genes'] for b in p.resolved_bands()]==[101,101,101,57,57]
    with pytest.raises(ValueError):Parameters({'n_pcs':20,'npca_b2':21})
    with pytest.raises(ValueError):Parameters({'ngeneral':100,'fano_nfeatures':200})


def test_full_config_roundtrip_and_examples():
    for path in Path('cfg').glob('*.json'):
        p=Parameters(path)
        assert Parameters(p.resolved_dict()).resolved_dict()==p.resolved_dict()
    assert set(Parameters({}).to_dict())==set(DEFAULTS)


def test_detrend_uses_score_as_response_and_config(tmp_path):
    rng=np.random.default_rng(8)
    x=np.linspace(1,12,90)
    score=.1*x+.02*rng.normal(size=len(x));score[15]+=2
    frame=pd.DataFrame({'log2max':x,'gini':score,'palma':score*5,'fano':np.ones(len(x))})
    p=Parameters({'output_folder':str(tmp_path),'palma_lowess_span':.7,'palma_lowess_outlier':.8})
    out=detrend(p,frame)
    expected=lowess_twopass_detrending(gini=score*5,log2max=x,span=.7,outlier=.8)
    np.testing.assert_allclose(out.palma_d,expected)
    wrong=lowess_twopass_detrending(gini=x,log2max=score*5,span=.7,outlier=.8)
    assert not np.allclose(out.palma_d,wrong)
    assert out.palma_d.iloc[15]>1


@pytest.mark.parametrize('x', [[1,1,1],[1,1,2,2],[1],[1,2]])
def test_lowess_ties_and_small_inputs_finite(x):
    result=lowess_twopass_detrending(np.arange(len(x),dtype=float),np.array(x),span=1)
    assert np.isfinite(result).all()


@pytest.mark.parametrize('metric', ['jaccard', 'euclidean'])
def test_zero_distance_is_not_a_missing_edge(metric):
    binary=sp.csr_matrix([[1,1,0],[1,1,1],[0,0,1]])
    distance=knn_graph_from_binary_B(binary,k=2,return_distance=True,metric=metric)
    similarity=knn_graph_from_binary_B(binary,k=2,return_distance=False,metric=metric)
    assert distance[0,1]==0 and 1 in distance.indices[distance.indptr[0]:distance.indptr[1]]
    if metric=='jaccard':
        mixed=mix_knn_graphs([distance],[1.],is_distance=True)
        np.testing.assert_allclose(mixed.toarray(),similarity.toarray())
        assert mixed[0,1]==1


def test_graphmix_row_l1_and_pruning_symmetry():
    W=sp.csr_matrix([[0.,.9,.2],[.9,0,.5],[.2,.5,0]])
    normalized=mix_knn_graphs([W],[1.],is_distance=False,per_graph_normalize='row_l1')
    np.testing.assert_allclose(np.asarray(normalized.sum(axis=1)).ravel(),1)
    pruned=mix_knn_graphs([W],[1.],is_distance=False,prune_topk=1,symmetrize='max')
    assert (pruned-pruned.T).nnz==0


def test_clustering_receives_affinity_without_mutation(tmp_path,monkeypatch):
    import src.generate_cluster as module
    captured={}
    def spy(graph,**kwargs):
        captured.update(kwargs);captured['data']=graph.toarray()
        graph.data[:]=0
        return np.arange(graph.shape[0])
    monkeypatch.setattr(module,'leiden_from_radius_graph_inplace',spy)
    G=sp.csr_matrix([[0.,.9,1.2],[.9,0,.1],[1.2,.1,0]])
    before=G.copy()
    p=Parameters({'output_folder':str(tmp_path),'random_seed':77,'leiden_resolution':.4,'leiden_n_iterations':2})
    generate_clusters(p,G,['a','b','c'])
    assert captured['is_distance'] is False and captured['seed']==77
    assert captured['resolution']==.4 and captured['n_iterations']==2
    np.testing.assert_array_equal(captured['data'],before.toarray())
    np.testing.assert_array_equal(G.toarray(),before.toarray())


@pytest.mark.parametrize('method',['leiden','louvain','dbscan'])
def test_real_cluster_backends_reproducible(tmp_path,method):
    G=sp.csr_matrix([[0,1,0,0],[1,0,.05,0],[0,.05,0,1],[0,0,1,0]],dtype=float)
    p=Parameters({'output_folder':str(tmp_path),'clustering':method,'random_seed':312,'dbscan_minpts':2})
    a=generate_clusters(p,G,list('abcd'));b=generate_clusters(p,G,list('abcd'))
    np.testing.assert_array_equal(a,b)
    assert a[0]==a[1] and a[2]==a[3] and a[0]!=a[3]


def test_dbscan_distance_keeps_explicit_zero_neighbors():
    graph=sp.csr_matrix([[0.,2.,0],[2.,0,1.],[0,1.,0]])
    d=affinity_to_distance(graph)
    assert d[0,1]==0 and 1 in d.indices[d.indptr[0]:d.indptr[1]]
    assert d[1,2]==.5
    assert 2 not in d.indices[d.indptr[0]:d.indptr[1]]


@pytest.mark.parametrize('metric',['jaccard','euclidean'])
def test_knn_small_graph_and_config(metric):
    p=Parameters({'distance_metric':metric,'knn_k':10})
    graph=make_graph(p,sp.csr_matrix([[1.,2.],[1.,2.]]))
    assert sp.issparse(graph) and graph.shape==(2,2)
    assert graph[0,1]==pytest.approx(1)
    one=make_graph(p,sp.csr_matrix([[1.,2.]]))
    assert one.shape==(1,1)


def test_radius_block_indices_and_zero_distance():
    B=sp.csr_matrix(np.ones((5,3)))
    D=jaccard_radius_graph_blockwise(B,eps=.1,block=2)
    assert D.nnz==20  # all off-diagonal d=0 entries are explicitly stored
    p=Parameters({'graph_method':'radius','radius_eps':.1,'radius_block_size':2})
    G=make_graph(p,B)
    np.testing.assert_array_equal(G.toarray(),np.ones((5,5))-np.eye(5))


def test_cli_overrides_and_validation(tmp_path):
    import subprocess, sys
    from src.parameters import apply_overrides
    base=Parameters('cfg/config_102580.json').to_dict()
    merged=apply_overrides(base,{'n_pcs':9,'ngeneral':60,'nrefine':90})
    p=Parameters(merged)
    assert p.npca_b2==9 and p.knn_b2==500
    assert [b['n_genes'] for b in p.resolved_bands()]==[60,60,60,90,90]
    explicit=apply_overrides(p.resolved_dict(),{'ngeneral':30,'nrefine':40})
    assert [b['n_genes'] for b in Parameters(explicit).resolved_bands()]==[30,30,30,40,40]
    cli=subprocess.run([sys.executable,'main.py','--config','cfg/config_102580.json',
                        '--set','random_seed=42','ngeneral=60','nrefine=90','--dry-run'],capture_output=True,text=True)
    assert cli.returncode==0 and '"random_seed": 42' in cli.stdout
    bad=subprocess.run([sys.executable,'main.py','--config','cfg/config_102580.json',
                        '--set','typo=1','--dry-run'],capture_output=True,text=True)
    assert bad.returncode!=0 and 'Unknown configuration' in bad.stderr


def test_channel_config_custom_bands_and_graphmix(tmp_path):
    from src.channels import make_channel_graphs
    rng=np.random.default_rng(22)
    matrix=sp.csr_matrix(rng.integers(0,8,size=(12,16)))
    genes=pd.Index([f'g{i}' for i in range(12)])
    stats=pd.DataFrame({'fano_final':np.arange(12),'gini_final':np.arange(12)[::-1],
                        'palma_final':np.arange(12),'idf':np.linspace(0,4,12)},index=genes)
    bands=[dict(name=f'b{i}',score_weights={'gini':1.},idf_min=None,n_genes=4+i) for i in range(5)]
    p=Parameters({'output_folder':str(tmp_path),'bands':bands,'band_weights':[0,0,0,1,1],
                  'knn_k':2,'graphmix_normalize':'row_l1','graphmix_symmetrize':'max','graphmix_prune_topk':2})
    graph,selected=make_channel_graphs(p,stats,matrix,genes,None,None,None,None)
    assert [len(s) for s in selected]==[4,5,6,7,8]
    assert (graph-graph.T).nnz==0 and np.isfinite(graph.data).all()
    stored=json.loads((tmp_path/'band_summary.json').read_text())
    assert stored['graph_weights']==[0,0,0,1,1]


@pytest.mark.parametrize('n_genes',[200,1000])
def test_jaccard_intersections_do_not_overflow_int8(n_genes):
    binary=sp.csr_matrix(np.ones((n_genes,3),dtype=np.int8))
    result=knn_graph_from_binary_B(binary,k=2,return_distance=False)
    np.testing.assert_array_equal(result.toarray(),np.ones((3,3))-np.eye(3))
