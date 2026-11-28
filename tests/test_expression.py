import io
import os
import zipfile

import numpy as np
import pytest

import bsv
from bsv import expression
from bsv.expression import EXPRESSION_GRID_SIZE, _read_expression_grid
from bsv.fetch_connectivity_images import PROJECTION_GRID_SIZE


def _write_grid(path, grid):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    grid.astype('<f4').ravel(order='F').tofile(path)


def test_read_grid_upsamples_and_marks_missing(tmp_path):
    grid = np.zeros(EXPRESSION_GRID_SIZE)
    grid[10, 5, 7] = 3.0
    grid[0, 0, 0] = -1.0
    raw = str(tmp_path / 'energy.raw')
    _write_grid(raw, grid)

    out = _read_expression_grid(raw)
    assert out.shape == PROJECTION_GRID_SIZE
    assert np.all(out[20:22, 10:12, 14:16] == 3.0)   # 200 um voxel -> 2x2x2 at 100 um
    assert np.nansum(out) == 3.0 * 8
    assert np.all(np.isnan(out[0:2, 0:2, 0:2]))


def test_fetch_expression_data_averages_per_gene(tmp_path):
    # Two cached experiments for GeneA (one with a missing voxel), one for GeneB.
    grids = {1: np.full(EXPRESSION_GRID_SIZE, 2.0), 2: np.full(EXPRESSION_GRID_SIZE, 4.0),
             3: np.full(EXPRESSION_GRID_SIZE, 1.0)}
    grids[2][0, 0, 0] = -1.0
    for exp_id, grid in grids.items():
        _write_grid(str(tmp_path / 'expression' / str(exp_id) / 'energy.raw'), grid)
    experiments = [{'id': 1, 'gene': 'GeneA', 'plane': 'coronal'},
                   {'id': 2, 'gene': 'GeneA', 'plane': 'sagittal'},
                   {'id': 3, 'gene': 'GeneB', 'plane': 'coronal'}]

    data, genes, loaded = bsv.fetch_expression_data(experiments, str(tmp_path))
    assert genes == ['GeneA', 'GeneB']
    assert len(loaded) == 3
    assert data.shape == (*PROJECTION_GRID_SIZE, 2)
    assert data[50, 40, 50, 0] == 3.0    # mean of 2 and 4
    assert data[0, 0, 0, 0] == 2.0       # only experiment 1 has data here
    assert np.all(data[..., 1] == 1.0)


def test_fetch_expression_images_download(tmp_path, monkeypatch):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w') as z:
        z.writestr('energy.raw', np.ones(EXPRESSION_GRID_SIZE, dtype='<f4').tobytes())
        z.writestr('data_set.xml', '<x/>')

    class FakeResponse:
        def raise_for_status(self):
            pass

        def iter_content(self, chunk_size):
            yield buf.getvalue()

    urls = []
    monkeypatch.setattr(expression.requests, 'get',
                        lambda url, **kw: urls.append(url) or FakeResponse())
    assert bsv.fetch_expression_images(42, str(tmp_path))
    assert urls == ['http://api.brain-map.org/grid_data/download/42?include=energy']
    assert sorted(os.listdir(tmp_path)) == ['energy.raw']
    assert bsv.fetch_expression_images(42, str(tmp_path))   # cached: no second request
    assert len(urls) == 1


def test_find_expression_experiments_parses_and_orders(monkeypatch):
    msg = [{'id': 9, 'genes': [{'acronym': 'Drd2'}], 'plane_of_section': {'name': 'sagittal'}},
           {'id': 5, 'genes': [{'acronym': 'Drd1'}], 'plane_of_section': {'name': 'sagittal'}},
           {'id': 7, 'genes': [{'acronym': 'Drd1'}], 'plane_of_section': {'name': 'coronal'}}]

    class FakeResponse:
        def json(self):
            return {'success': True, 'msg': msg}

    seen = {}
    monkeypatch.setattr(expression.requests, 'get',
                        lambda url, params=None: seen.update(params) or FakeResponse())
    found = bsv.find_expression_experiments(['Drd1', 'Drd2'], plane=None)
    assert [e['id'] for e in found] == [7, 5, 9]
    assert [e['gene'] for e in found] == ['Drd1', 'Drd1', 'Drd2']
    assert "genes[acronym$in'Drd1','Drd2']" in seen['criteria']
    assert 'plane_of_section[name' not in seen['criteria']


def test_bad_arguments():
    with pytest.raises(ValueError):
        bsv.find_expression_experiments(['Drd1'], plane='horizontal')
    with pytest.raises(ValueError):
        bsv.fetch_expression_images(1, '.', metric='bogus')


@pytest.mark.network
def test_expression_live(save_location):
    experiments = bsv.find_expression_experiments('Drd1', plane='coronal')
    assert experiments and all(e['gene'] == 'Drd1' for e in experiments)
    data, genes, loaded = bsv.fetch_expression_data(experiments[:1], save_location)
    assert genes == ['Drd1']
    assert data.shape == (*PROJECTION_GRID_SIZE, 1)
    assert np.nanmax(data) > 0


def test_expression_plot(atlas_path, tmp_path):
    import matplotlib
    matplotlib.use('Agg')
    rng = np.random.default_rng(0)
    data = rng.random((*PROJECTION_GRID_SIZE, 2))
    data[:, :, 57:, :] = np.nan   # one hemisphere only, like a sagittal series
    expr = bsv.Expression(data, ['GeneA', 'GeneB'], [], 'energy', atlas_path)
    arr, coords = expr.plot('CP', slices=4)
    assert arr.shape == (16, 16, 2, 4)
    assert np.nanmax(arr) > 0
    assert len(coords) == 4
