"""Central random seed, thread limits and reproducibility records."""
from contextlib import contextmanager
import hashlib
from importlib.metadata import version, PackageNotFoundError
import json
from pathlib import Path
import platform
import random
import subprocess
import numpy as np
import igraph as ig
from threadpoolctl import threadpool_limits, threadpool_info


@contextmanager
def reproducible_runtime(params):
    random.seed(params.random_seed)
    np.random.seed(params.random_seed)
    ig.set_random_number_generator(random.Random(params.random_seed))
    with threadpool_limits(limits=params.threads):
        yield


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write_run_metadata(params):
    root = Path(__file__).resolve().parents[1]
    versions = {}
    for name in ('numpy', 'scipy', 'pandas', 'scikit-learn', 'statsmodels', 'igraph', 'leidenalg', 'anndata', 'threadpoolctl'):
        try:
            versions[name] = version(name)
        except PackageNotFoundError:
            versions[name] = 'not installed'
    try:
        commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=root, text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = None
    sources = sorted(root.glob('src/**/*.py')) + [root / 'main.py']
    metadata = dict(random_seed=params.random_seed, threads=params.threads,
                    python=platform.python_version(), platform=platform.platform(),
                    dependencies=versions, git_commit=commit,
                    source_sha256={str(p.relative_to(root)): sha256_file(p) for p in sources},
                    input_sha256=sha256_file(params.raw_filename),
                    threadpools=threadpool_info())
    params.save(Path(params.output_folder) / 'resolved_config.json')
    Path(params.output_folder, 'run_metadata.json').write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')
