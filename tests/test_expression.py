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
    # 200 um voxel i is centred on 200*i um -> 100 um voxels 2i-1 and 2i
    assert np.all(out[19:21, 9:11, 13:15] == 3.0)
    assert np.nansum(out) == 3.0 * 8
    assert np.isnan(out[0, 0, 0]) and np.isnan(out).sum() == 1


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


def test_expression_plot_slices(atlas_path):
    import matplotlib
    matplotlib.use('Agg')
    data = np.ones((*PROJECTION_GRID_SIZE, 2))
    data[..., 1] = 5.0
    data[:, :, 57:, :] = np.nan
    expr = bsv.Expression(data, ['GeneA', 'GeneB'], [], 'energy', atlas_path)
    arr, slice_ap = expr.plot_slices(['CP', 'SNc'], slices=5)
    assert arr.shape == (80, 57, 2, 5)
    assert np.all(np.diff(slice_ap) > 0)
    assert np.nanmax(arr) == 1.0 and np.nanmin(arr) == 1.0   # each gene scaled to its own maximum
    assert np.isnan(arr[0, 0, 0, 0])                         # outside the brain
    with pytest.raises(ValueError):
        expr.plot_slices(['NotARegion'])
    # zoomed display returns the same kind of data
    zoomed, _ = expr.plot_slices(['SNc', 'VTA'], slices=3, margin=1000)
    assert zoomed.shape == (80, 57, 2, 3)


def test_allen_2011_atlas_conversion(tmp_path, monkeypatch):
    """The 2011 annotation is downloaded as NRRD and stored as structure-tree row numbers."""
    import gzip
    import pandas as pd
    from bsv import atlas_utils

    pd.DataFrame({'id': [997, 672, 374], 'acronym': ['root', 'CP', 'SNc'],
                  'color_hex_triplet': ['FFFFFF', '98D6F9', 'FF90FF']}).to_csv(
        tmp_path / 'structure_tree_safe_2017.csv', index=False)
    ids = np.zeros((4, 3, 2), dtype='<u4')
    ids[1, 0, 0], ids[2, 1, 1], ids[3, 2, 1] = 672, 374, 12345   # last id is not in the tree

    def fake_download(url, dest_path, filename):
        assert 'mouse_2011/annotation_25.nrrd' in url
        header = b'NRRD0004\ntype: unsigned int\ndimension: 3\nsizes: 4 3 2\nencoding: gzip\n\n'
        with open(dest_path, 'wb') as f:
            f.write(header + gzip.compress(ids.tobytes(order='F')))

    monkeypatch.setattr(atlas_utils, '_download_file', fake_download)
    av, st = atlas_utils.load_atlas(str(tmp_path), 'allen2011', 25)
    assert av.shape == (4, 3, 2) and av.dtype == np.uint16
    assert av[1, 0, 0] == 2 and av[2, 1, 1] == 3          # 1-based rows of CP and SNc
    assert av[0, 0, 0] == 1 and av[3, 2, 1] == 1          # outside the brain / unknown id -> root
    assert atlas_utils.find_structure_indices(st, 'SNc') == [3]
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        'allen2011_annotation_25um.npy', 'structure_tree_safe_2017.csv']
    monkeypatch.setattr(atlas_utils, '_download_file', None)   # second load must not download
    atlas_utils.load_atlas(str(tmp_path), 'allen2011', 25)
    with pytest.raises(ValueError):
        atlas_utils.ensure_allen_2011_atlas(str(tmp_path), 10)


def test_load_expression_outlines_argument():
    with pytest.raises(ValueError):
        bsv.load_expression('Drd1', outlines='ccfv2', atlas='.', cache='.')


def _section_meta():
    # alignment of Allen ISH experiment 79587715, section image 79592987
    image = {'id': 79592987, 'section_number': 233, 'width': 10337, 'height': 7233, 'resolution': 1.049,
             'alignment2d': [1.04777, 0.0507262, -0.0507262, 1.04777, 737.615, 1433.64]}
    return {'experiment_id': 79587715, 'section_thickness': 25.0, 'images': [image],
            'alignment3d': [0.019123, 0.00223203, -1.01195, 0.0230403, 1.06074, 0.00208724,
                            1.03204, -0.0247354, 0.0191123, 13234.7, -1592.01, -975.383]}


def test_image_to_reference_matches_allen_service():
    """Values returned by api.brain-map.org/api/v2/image_to_reference/79592987.json."""
    from bsv.expression_sections import image_to_reference
    meta = _section_meta()
    ref = image_to_reference(meta, meta['images'][0], [5000, 2000], [3500, 6000])
    np.testing.assert_allclose(ref, [[7468.593, 3703.562, 5367.230], [7417.095, 6574.011, 2185.530]], atol=0.01)


def test_fetch_section_metadata_parses_and_caches(tmp_path, monkeypatch):
    from bsv import expression_sections
    meta = _section_meta()
    image = meta['images'][0]
    msg = [{'section_thickness': 25.0,
            'alignment3d': {f'tvr_{k:02d}': v for k, v in enumerate(meta['alignment3d'])},
            'section_images': [
                dict(image, failed=False, alignment2d={f'tsv_{k:02d}': v for k, v in enumerate(image['alignment2d'])}),
                dict(image, id=1, failed=True, alignment2d=None)]}]

    class FakeResponse:
        def json(self):
            return {'success': True, 'msg': msg}

    calls = []
    monkeypatch.setattr(expression_sections.requests, 'get',
                        lambda url, params=None: calls.append(params) or FakeResponse())
    out = expression_sections.fetch_section_metadata(79587715, str(tmp_path))
    assert out == meta                       # failed image dropped, alignments flattened
    assert expression_sections.fetch_section_metadata(79587715, str(tmp_path)) == meta
    assert len(calls) == 1                   # second call read the cache


@pytest.mark.network
def test_plot_sections_live(atlas_path, save_location):
    import matplotlib
    matplotlib.use('Agg')
    expr = bsv.load_expression('Prox1', plane='coronal', atlas=atlas_path, cache=save_location,
                               outlines='ccfv3')
    rows = expr.plot_sections('DG', slices=2, resolution=16)
    assert len(rows) == 1 and len(rows[0]) == 2
    assert rows[0][0]['image'].ndim == 3 and rows[0][0]['ap_um'] < rows[0][1]['ap_um']


@pytest.mark.network
@pytest.mark.atlas
def test_plot_interactive_static(atlas_path, save_location, tmp_path):
    """The section navigator draws one static frame and saves it."""
    import matplotlib
    matplotlib.use('Agg')
    expr = bsv.load_expression('Prox1', plane='coronal', atlas=atlas_path, cache=save_location,
                               outlines='ccfv3')
    out = tmp_path / 'frame.png'
    expr.plot_interactive('DG', resolution=32, align=False, static_ap=75, save_path=str(out))   # signal view
    assert out.exists() and out.stat().st_size > 10000
    # the tissue itself, warped into the atlas frame, then as imaged
    expr.plot_interactive('DG', resolution=32, view='ish', align=False, static_ap=75)
    expr.plot_interactive('DG', resolution=32, view='ish', align=False, static_ap=75, warp=False)
    with pytest.raises(ValueError):
        expr.plot_interactive('not_a_region', align=False, static_ap=75)


def test_smooth_outlines():
    """Borders between labels are drawn as soft lines; the labels themselves are kept."""
    from bsv.expression_sections import _smooth_outlines
    label = np.ones((40, 60), dtype=np.uint16)
    label[10:30, 15:45] = 7
    smooth, line = _smooth_outlines(label)
    assert smooth.shape == label.shape and set(np.unique(smooth)) == {1, 7}
    assert (smooth != label).mean() < 0.01              # only corners are rounded
    assert line.shape == label.shape and 0 <= line.min() and line.max() <= 1
    assert line[20, 15] > 0.5 and line[20, 30] == 0 and line[2, 2] == 0   # on the border / away from it


def test_align_section_recovers_a_known_shift(tmp_path, monkeypatch):
    """A section that is the atlas Nissl plane shifted by 3 pixels is registered back."""
    pytest.importorskip('itk', reason='needs the optional dependency itk-elastix')
    from scipy.ndimage import gaussian_filter
    from bsv import expression_sections, atlas_utils

    rng = np.random.default_rng(0)
    plane = gaussian_filter(rng.random((120, 160)), 3)
    plane = (plane - plane.min()) / (plane.max() - plane.min())          # DV x ML texture
    nissl = np.repeat((plane * 255).astype(np.uint8)[None], 8, axis=0)    # AP x DV x ML, 25 um voxels
    monkeypatch.setattr(atlas_utils, 'load_allen_nissl', lambda path, resolution=25: nissl)

    # image pixels of 25/16 um, so that the image downsampled 16x has 25 um pixels;
    # image x -> ML, image y -> DV, section number -> AP
    image = {'id': 1, 'section_number': 4, 'width': 160 * 16, 'height': 120 * 16, 'resolution': 25 / 16,
             'alignment2d': [25 / 16, 0, 0, 25 / 16, 0, 0]}
    meta = {'experiment_id': 7, 'section_thickness': 25.0, 'images': [image],
            'alignment3d': [0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0]}
    shift = 3
    stain = np.roll(plane, shift, axis=1)                                 # tissue sits 3 pixels to the right
    picture = np.repeat((255 - 200 * stain)[..., None], 3, axis=2).astype(np.uint8)
    monkeypatch.setattr(expression_sections, 'fetch_section_image', lambda *a, **k: picture)

    alignment = expression_sections.align_section(meta, image, str(tmp_path), 'unused')
    centre = (slice(30, 90), slice(40, 120))
    assert abs(np.median(alignment['dx'][centre]) + shift) < 0.5
    assert abs(np.median(alignment['dy'][centre])) < 0.5

    # a pixel of the section now maps to where that tissue is in the atlas: 3 pixels (75 um) to the left
    x, y = np.array([80.5 * 16]), np.array([60.5 * 16])
    plain = expression_sections.image_to_reference(meta, image, x, y)
    fixed = expression_sections.image_to_reference(meta, image, x, y, alignment)
    assert abs((fixed - plain)[0, 2] + shift * 25) < 15 and abs((fixed - plain)[0, 1]) < 15

    # cached: a second call does not recompute
    monkeypatch.setattr(expression_sections, 'fetch_section_image', None)
    again = expression_sections.align_section(meta, image, str(tmp_path), 'unused')
    np.testing.assert_array_equal(again['dx'], alignment['dx'])


def test_align_section_without_elastix(tmp_path, monkeypatch):
    """Without itk-elastix, align_section says how to install it."""
    import sys
    from bsv import expression_sections
    monkeypatch.setitem(sys.modules, 'itk', None)
    with pytest.raises(ImportError, match='itk-elastix'):
        expression_sections._elastix_displacement(np.zeros((8, 8)), np.zeros((8, 8)), 25.0)



def test_align_series_recovers_a_known_offset(tmp_path, monkeypatch):
    """A section series that really sits 150 um behind where it was placed is moved there."""
    pytest.importorskip('itk', reason='needs the optional dependency itk-elastix')
    from scipy.ndimage import gaussian_filter
    from bsv import expression_sections, atlas_utils

    rng = np.random.default_rng(1)
    volume = gaussian_filter(rng.random((88, 120, 160)), (8, 5, 5))       # AP x DV x ML, 25 um voxels
    volume = (volume - volume.min()) / (volume.max() - volume.min())
    nissl = (volume * 255).astype(np.uint8)
    monkeypatch.setattr(atlas_utils, 'load_allen_nissl', lambda path, resolution=25: nissl)

    # image x -> ML, image y -> DV, section number -> AP; one section every 200 um
    offset = 150
    images, pictures = [], {}
    for k in range(1, 10):
        image = {'id': k, 'section_number': 8 * k, 'width': 160 * 16, 'height': 120 * 16,
                 'resolution': 25 / 16, 'alignment2d': [25 / 16, 0, 0, 25 / 16, 0, 0]}
        images.append(image)
        plane = volume[(200 * k + offset) // 25, ::2, ::2]                # what the tissue really shows
        pictures[k] = np.repeat((255 - 200 * plane)[..., None], 3, axis=2).astype(np.uint8)
    meta = {'experiment_id': 9, 'section_thickness': 25.0, 'images': images,
            'alignment3d': [0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0]}
    monkeypatch.setattr(expression_sections, 'fetch_section_image',
                        lambda image_id, *a, **k: pictures[image_id])

    series = expression_sections.align_series(meta, str(tmp_path), 'unused')
    x, y = np.array([80.0 * 16]), np.array([60.0 * 16])                   # centre of a middle section
    plain = expression_sections.image_to_reference(meta, images[4], x, y)
    fixed = expression_sections.image_to_reference(meta, images[4], x, y, {'series': series})
    assert plain[0, 0] == 1000
    assert abs(fixed[0, 0] - (1000 + offset)) < 60                        # AP corrected
    assert np.abs((fixed - plain)[0, 1:]).max() < 60                      # DV, ML unchanged

    # cached: a second call does not recompute
    monkeypatch.setattr(expression_sections, 'fetch_section_image', None)
    again = expression_sections.align_series(meta, str(tmp_path), 'unused')
    np.testing.assert_array_equal(again['field'], series['field'])
