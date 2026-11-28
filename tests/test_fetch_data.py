import os
import sys
import json
import numpy as np
import pytest
import bsv
from bsv.fetch_connectivity_summary import fetch_connectivity_summary, load_injection_summary
from bsv.fetch_connectivity_images import fetch_connectivity_images, PROJECTION_GRID_SIZE


@pytest.mark.network
def test_fetch_summary(save_location, test_experiment_ids):
    exp_id = test_experiment_ids[0]
    save_dir = os.path.join(save_location, str(exp_id))

    # May already be cached, or may need to fetch
    json_path = os.path.join(save_dir, 'injectionSummary_all.json')
    if not os.path.exists(json_path):
        status = fetch_connectivity_summary(exp_id, save_dir)
        if not status:
            import pytest
            pytest.skip('API unreachable, cannot test fetch_summary')

    data = load_injection_summary(save_dir)
    assert len(data) > 0
    # Check expected fields
    entry = data[0]
    assert 'structure_id' in entry
    assert 'hemisphere_id' in entry
    assert 'projection_volume' in entry
    assert 'max_voxel_x' in entry
    assert entry['experimentID'] == exp_id
    print(f'Summary has {len(data)} injection entries')


@pytest.mark.network
def test_fetch_images(save_location, test_experiment_ids):
    exp_id = test_experiment_ids[0]
    save_dir = os.path.join(save_location, str(exp_id))
    status = fetch_connectivity_images(exp_id, save_dir)
    assert status

    raw_path = os.path.join(save_dir, 'density.raw')
    assert os.path.exists(raw_path)

    # Read and verify dimensions
    data = np.fromfile(raw_path, dtype='<f4')
    assert data.size == np.prod(PROJECTION_GRID_SIZE)
    data = data.reshape(PROJECTION_GRID_SIZE, order='F')
    assert data.shape == PROJECTION_GRID_SIZE
    assert data.max() > 0  # should have some signal
    print(f'Density data range: {data.min():.6f} to {data.max():.6f}')


def test_fetch_connectivity_data(save_location, atlas_path, test_experiment_ids):
    # Test with no normalization first (injectionIntensity divides by huge sum_pixel_intensity)
    combined, inj_info, _, region_info = bsv.fetch_connectivity_data(
        test_experiment_ids, save_location, '',
        'none', False,
        allen_atlas_path=atlas_path, load_all=False)

    assert combined.shape[:3] == PROJECTION_GRID_SIZE
    assert combined.shape[3] >= 1
    assert combined.max() > 0
    assert 'experimentIDs' in region_info
    assert len(region_info['experimentIDs']) == len(test_experiment_ids)
    print(f'Combined projection shape: {combined.shape}')
    print(f'Max projection value: {combined.max():.6f}')

    # Also test with injectionIntensity - should still run without error
    combined_norm, _, _, _ = bsv.fetch_connectivity_data(
        test_experiment_ids, save_location, '',
        'injectionIntensity', False,
        allen_atlas_path=atlas_path, load_all=False)
    assert combined_norm.shape[:3] == PROJECTION_GRID_SIZE
    print(f'Normalized max: {combined_norm.max():.10f}')


def _write_fake_experiment(save_location, exp_id, value):
    """Create a cached experiment (summary + density volume) without the network."""
    save_dir = os.path.join(str(save_location), str(exp_id))
    os.makedirs(save_dir, exist_ok=True)
    summary = [{'experimentID': exp_id, 'structure_id': 997, 'hemisphere_id': 3,
                'projection_volume': 2.0, 'sum_pixel_intensity': 1.0,
                'max_voxel_x': 50, 'max_voxel_y': 40, 'max_voxel_z': 30}]
    with open(os.path.join(save_dir, 'injectionSummary_all.json'), 'w') as f:
        json.dump(summary, f)
    np.full(PROJECTION_GRID_SIZE, value, dtype='<f4').tofile(os.path.join(save_dir, 'density.raw'))


def test_fetch_defaults_and_validation(tmp_path):
    """Only ids and cache folder are required; bad normalization names raise."""
    _write_fake_experiment(tmp_path, 1, 4.0)

    combined, _, individual, _ = bsv.fetch_connectivity_data([1], str(tmp_path), export_metadata=False)
    assert individual is None
    # default normalization divides by the injection volume (2.0)
    np.testing.assert_allclose(combined, 2.0)

    with pytest.raises(ValueError):
        bsv.fetch_connectivity_data([1], str(tmp_path), normalization_method='injectionintensity')


def test_fetch_failed_download_not_averaged(tmp_path, monkeypatch):
    """An experiment whose volume cannot be downloaded must not dilute the mean."""
    # bsv.fetch_connectivity_data is the function (it shadows its module)
    fcd = sys.modules['bsv.fetch_connectivity_data']
    _write_fake_experiment(tmp_path, 1, 4.0)
    _write_fake_experiment(tmp_path, 2, 4.0)
    os.remove(os.path.join(str(tmp_path), '2', 'density.raw'))
    monkeypatch.setattr(fcd, 'fetch_connectivity_images', lambda *a, **k: False)

    combined, _, _, _ = bsv.fetch_connectivity_data(
        [1, 2], str(tmp_path), normalization_method='none', export_metadata=False)
    np.testing.assert_allclose(combined, 4.0)


def test_fetch_reload_redownloads(tmp_path, monkeypatch):
    """reload=True discards cached files and fetches them again."""
    # bsv.fetch_connectivity_data is the function (it shadows its module)
    fcd = sys.modules['bsv.fetch_connectivity_data']
    _write_fake_experiment(tmp_path, 1, 4.0)
    calls = []

    def fake_summary(exp_id, save_dir):
        calls.append('summary')
        _write_fake_experiment(tmp_path, exp_id, 6.0)
        os.remove(os.path.join(save_dir, 'density.raw'))
        return True

    def fake_images(exp_id, save_dir):
        calls.append('images')
        np.full(PROJECTION_GRID_SIZE, 6.0, dtype='<f4').tofile(os.path.join(save_dir, 'density.raw'))
        return True

    monkeypatch.setattr(fcd, 'fetch_connectivity_summary', fake_summary)
    monkeypatch.setattr(fcd, 'fetch_connectivity_images', fake_images)

    combined, _, _, _ = bsv.fetch_connectivity_data(
        [1], str(tmp_path), normalization_method='none', export_metadata=False, reload=True)
    assert calls == ['summary', 'images']
    np.testing.assert_allclose(combined, 6.0)
