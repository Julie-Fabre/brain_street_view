"""Tests for the high-level interface: bsv.set_paths / bsv.load / Projections."""
import json
import os

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pytest

import bsv
from bsv import config
from bsv.fetch_connectivity_images import PROJECTION_GRID_SIZE


@pytest.fixture(autouse=True)
def clean_paths(monkeypatch):
    """Each test starts with no configured paths and no path env vars."""
    monkeypatch.setitem(config._paths, 'atlas', None)
    monkeypatch.setitem(config._paths, 'cache', None)
    for names in config._ENV_VARS.values():
        for name in names:
            monkeypatch.delenv(name, raising=False)


def _fake_experiment(cache, exp_id, value):
    save_dir = os.path.join(str(cache), str(exp_id))
    os.makedirs(save_dir, exist_ok=True)
    summary = [{'experimentID': exp_id, 'structure_id': 997, 'hemisphere_id': 3,
                'projection_volume': 2.0, 'sum_pixel_intensity': 1.0,
                'max_voxel_x': 50, 'max_voxel_y': 40, 'max_voxel_z': 30}]
    with open(os.path.join(save_dir, 'injectionSummary_all.json'), 'w') as f:
        json.dump(summary, f)
    np.full(PROJECTION_GRID_SIZE, value, dtype='<f4').tofile(os.path.join(save_dir, 'density.raw'))


def test_set_paths_and_env(tmp_path, monkeypatch):
    assert bsv.get_paths() == {'atlas': None, 'cache': None}
    with pytest.raises(ValueError, match='set_paths'):
        config.resolve_atlas_path()
    assert config.resolve_cache_path().endswith(os.path.join('.brain_street_view', 'cache'))

    monkeypatch.setenv('BSV_ATLAS_PATH', '/from/env')
    assert config.resolve_atlas_path() == '/from/env'

    bsv.set_paths(atlas=str(tmp_path / 'atlas'), cache=str(tmp_path / 'cache'))
    assert config.resolve_atlas_path() == str(tmp_path / 'atlas')  # set_paths wins over env
    assert config.resolve_atlas_path('/explicit') == '/explicit'   # argument wins over both
    assert bsv.get_paths()['cache'] == str(tmp_path / 'cache')


def test_load_from_experiment_ids(tmp_path):
    _fake_experiment(tmp_path, 1, 4.0)
    _fake_experiment(tmp_path, 2, 8.0)
    bsv.set_paths(atlas=str(tmp_path / 'atlas'), cache=str(tmp_path))

    proj = bsv.load(experiment_ids=[1, 2])

    assert isinstance(proj, bsv.Projections)
    assert proj.experiment_ids == [1, 2]
    assert proj.normalization == 'injectionVolume'
    np.testing.assert_allclose(proj.data, 3.0)  # mean of 4/2 and 8/2
    assert 'Projections' in repr(proj) and '2 experiments' in repr(proj)

    # still unpacks like the fetch_connectivity_data tuple
    data, injection_summary, individual, region_info = proj
    assert data is proj.data and individual is None
    assert proj[0] is proj.data


def test_load_argument_errors(tmp_path):
    bsv.set_paths(atlas=str(tmp_path), cache=str(tmp_path))
    with pytest.raises(ValueError, match='source'):
        bsv.load()
    with pytest.raises(ValueError, match='entries'):
        bsv.load(source=['VISp', 'VISl'], groups=[1])
    with pytest.raises(ValueError, match='not both'):
        bsv.load(source=['VISp'], groups=[1], separate=True)
    with pytest.raises(ValueError, match='needs source'):
        bsv.load(experiment_ids=[1], separate=True)


def test_load_and_plot(atlas_path, save_location, test_experiment_ids):
    """Full path with the real atlas: load once, then plot without re-passing anything."""
    bsv.set_paths(atlas=atlas_path, cache=save_location)
    proj = bsv.load(experiment_ids=test_experiment_ids, normalization='none')

    arr, coords = proj.plot('CP', slices=3, pixels=8)
    legacy, _ = bsv.plot_connectivity(proj.data, atlas_path, 'CP', 3, 8, 'coronal',
                                      True, 2, 'global', None, 'none')
    np.testing.assert_array_equal(arr, legacy)
    assert len(coords) == 3

    arrays, _ = proj.plot(['CP', 'ACB'], slices=2, pixels=6, plane='sagittal')
    assert set(arrays) == {'CP', 'ACB'}

    thresholded, _ = proj.threshold('CP', 90, slices=3, pixels=8)
    values = thresholded[~np.isnan(thresholded)]
    assert set(np.unique(values)) <= {0.0, 1.0}

    assert proj.plot_3d('CP', animate=False) is not None

    matrix, _ = bsv.plot_connectivity_matrix({'mix': proj}, target_regions=['CP', 'ACB'])
    assert matrix.shape == (1, 2)


@pytest.mark.network
def test_load_by_region_groups(atlas_path, save_location):
    """Search by source region and keep one row per region."""
    bsv.set_paths(atlas=atlas_path, cache=save_location)
    proj = bsv.load(source=['VISpl', 'VISli'], separate=True)
    assert proj.groups == [1, 2]
    assert proj.data.shape[3] == 2
    arr, _ = proj.plot('CP', slices=2, pixels=6)
    assert arr.shape[-1] == 2
