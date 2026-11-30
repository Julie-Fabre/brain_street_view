"""The ISH tissue sections of the Allen Mouse Brain Atlas, and how they sit in the atlas.

The expression grids used by :func:`bsv.load_expression` are coarse: 200 um
voxels. The tissue sections they were computed from were imaged at about 1 um
per pixel, one section every 200 um. The functions here download those images,
work out where each pixel is in the atlas, and draw the atlas on them.

The Allen Institute's own alignment of a section to the atlas is typically
100-200 um off, and sometimes much more. :func:`align_series` and
:func:`align_section` correct it by matching the tissue to the atlas (they need
the optional package ``itk-elastix``). Afterwards outlines are typically within
about 60 um of where they should be. They are still not exact: the gene
expression page of the documentation explains what to expect.
"""
import os
import json
import tempfile
import warnings

import numpy as np
import requests

_API = 'http://api.brain-map.org'
VIEWS = ('ish', 'expression')


def fetch_section_metadata(experiment_id, save_location, reload=False):
    """List the section images of an ISH experiment, with their Allen alignment to the atlas.

    Parameters
    ----------
    experiment_id : int
        Allen ISH experiment ID.
    save_location : str
        Cache directory; saved to ``<save_location>/expression/<id>/sections.json``.
    reload : bool
        Query the API again even if cached.

    Returns
    -------
    dict
        ``'section_thickness'`` (um), ``'alignment3d'`` (volume to reference
        affine, 12 numbers) and ``'images'``: one dict per section image with
        ``id``, ``section_number``, ``width``, ``height`` (pixels),
        ``resolution`` (um per pixel) and ``alignment2d`` (image to volume
        affine, 6 numbers).
    """
    save_dir = os.path.join(save_location, 'expression', str(experiment_id))
    path = os.path.join(save_dir, 'sections.json')
    if os.path.exists(path) and not reload:
        with open(path) as f:
            return json.load(f)

    criteria = (f'model::SectionDataSet,rma::criteria,[id$eq{experiment_id}],'
                'rma::include,alignment3d,section_images(alignment2d)')
    result = requests.get(f'{_API}/api/v2/data/query.json', params={'criteria': criteria}).json()
    if not result.get('success') or not result.get('msg'):
        raise RuntimeError(f'Allen API query for the sections of experiment {experiment_id} failed')
    entry = result['msg'][0]
    a3 = entry.get('alignment3d')
    if not a3:
        raise RuntimeError(f'Experiment {experiment_id} has no 3D alignment')
    images = []
    for image in entry.get('section_images', []):
        a2 = image.get('alignment2d')
        if image.get('failed') or not a2:
            continue
        images.append({'id': image['id'], 'section_number': image['section_number'],
                       'width': image['width'], 'height': image['height'],
                       'resolution': image['resolution'],
                       'alignment2d': [a2[f'tsv_{k:02d}'] for k in range(6)]})
    images.sort(key=lambda im: im['section_number'])
    meta = {'experiment_id': experiment_id, 'section_thickness': entry['section_thickness'],
            'alignment3d': [a3[f'tvr_{k:02d}'] for k in range(12)], 'images': images}
    os.makedirs(save_dir, exist_ok=True)
    with open(path, 'w') as f:
        json.dump(meta, f)
    return meta


def image_to_reference(meta, image, x, y, alignment=None):
    """Find where pixels of a section image are in the atlas.

    Without *alignment* this uses the Allen Institute's alignment, and gives
    the same answer as their ``image_to_reference`` web service without
    calling it. With the *alignment* returned by :func:`align_section` (or
    ``{'series': align_series(...)}`` for the 3D step alone), our corrections
    are applied as well.

    Parameters
    ----------
    meta : dict
        From :func:`fetch_section_metadata`.
    image : dict
        One entry of ``meta['images']``.
    x, y : array-like
        Pixel coordinates in the full-resolution image.
    alignment : dict, optional
        From :func:`align_section`.

    Returns
    -------
    numpy.ndarray
        Atlas coordinates in um, shape ``x.shape + (3,)``: AP, DV, ML.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    alignment = alignment or {}
    if 'dx' in alignment:               # correction within the plane of the section
        from scipy.ndimage import map_coordinates
        scale = alignment['scale']
        at = np.stack([y / scale - 0.5, x / scale - 0.5])
        x = x + scale * map_coordinates(alignment['dx'].astype(float), at, order=1, mode='nearest')
        y = y + scale * map_coordinates(alignment['dy'].astype(float), at, order=1, mode='nearest')
    t = image['alignment2d']
    volume = np.stack([t[0] * x + t[1] * y + t[4],
                       t[2] * x + t[3] * y + t[5],
                       np.full(x.shape, image['section_number'] * meta['section_thickness'])], axis=-1)
    series = alignment.get('series')
    if series is not None:              # correction of the whole series, in 3D
        from scipy.ndimage import map_coordinates
        at = [(volume[..., 2 - k] - series['origin'][2 - k]) / series['spacing'][2 - k] for k in range(3)]
        volume = volume + np.stack([map_coordinates(series['field'][..., k], at, order=1, mode='nearest')
                                    for k in range(3)], axis=-1)
    a = np.asarray(meta['alignment3d'])
    return volume @ a[:9].reshape(3, 3).T + a[9:]


def fetch_section_image(image_id, save_dir, downsample=0, left=0, top=0, width=None, height=None,
                        view='ish'):
    """Download (part of) an ISH section image.

    Parameters
    ----------
    image_id : int
        Section image ID.
    save_dir : str
        Folder the JPEG is cached in.
    downsample : int
        Number of times the image is halved (0 = full resolution).
    left, top, width, height : int
        Region to download, in full-resolution pixels (default: whole image).
    view : str
        ``'ish'`` for the stained tissue, ``'expression'`` for the Allen
        expression mask (detected expression, colour-coded by intensity).

    Returns
    -------
    numpy.ndarray
        RGB image.
    """
    import matplotlib.image as mpimg

    if view not in VIEWS:
        raise ValueError(f'view must be one of {VIEWS}, got {view!r}')
    os.makedirs(save_dir, exist_ok=True)
    name = f'{image_id}_{view}_d{downsample}'
    params = {'downsample': downsample}
    if width is not None and height is not None:
        params.update(left=int(left), top=int(top), width=int(width), height=int(height))
        name += f'_{int(left)}_{int(top)}_{int(width)}_{int(height)}'
    if view == 'expression':
        params['view'] = 'expression'
    path = os.path.join(save_dir, name + '.jpg')
    if not os.path.exists(path):
        resp = requests.get(f'{_API}/api/v2/image_download/{image_id}', params=params)
        resp.raise_for_status()
        with open(path, 'wb') as f:
            f.write(resp.content)
    return mpimg.imread(path)


_ALIGN_DOWNSAMPLE = 4        # sections are aligned at about 17 um per pixel
_ALIGN_VERSION = 4
_SERIES_DOWNSAMPLE = 5       # the series is stacked from images at about 33 um per pixel
_SERIES_GRID_UM = 50         # in-plane grid of the stacked volume
_SERIES_BSPLINE_UM = 1000    # spacing of the B-spline control points of the 3D correction
_ALIGN_GRID_UM = 300         # spacing of the B-spline control points
_ALIGN_BENDING_WEIGHT = 3.0  # stiffness (weight of the bending energy, lengths in mm)

_ELASTIX_MISSING = ('Aligning ISH sections needs elastix, which is not installed. Install it with '
                    '"pip install itk-elastix" (or "pip install brain-street-view[align]"), '
                    'or pass align=False to use the Allen alignment as is.')


def _elastix_displacement(fixed, moving, um_per_pixel, steps=('affine', 'bspline'), resolutions=4):
    """Register *moving* to *fixed* with elastix and return the displacement.

    *steps* are applied in turn: ``'translation'``, ``'rigid'``, ``'affine'``
    or ``'bspline'`` (a stiff B-spline), each over *resolutions* pyramid
    levels. Returns ``dx, dy`` in pixels: ``fixed[y, x]`` corresponds to
    ``moving[y + dy, x + dx]``.
    """
    try:
        import itk
        itk.ElastixRegistrationMethod
    except (ImportError, AttributeError) as err:
        raise ImportError(_ELASTIX_MISSING) from err
    from scipy.ndimage import gaussian_filter

    mm = um_per_pixel / 1000.0          # lengths in mm, so that the bending weight has a sensible scale
    images = []
    for img in (fixed, moving):
        img = itk.image_from_array(np.ascontiguousarray(gaussian_filter(img, 1.0), dtype=np.float32))
        img.SetSpacing([mm, mm])
        images.append(img)

    common = {'NumberOfResolutions': [str(resolutions)], 'MaximumNumberOfIterations': ['400'],
              'NumberOfSpatialSamples': ['4000'], 'NewSamplesEveryIteration': ['true'],
              'ImageSampler': ['RandomCoordinate'], 'NumberOfHistogramBins': ['32'],
              'AutomaticTransformInitialization': ['false'], 'WriteResultImage': ['false'],
              'RandomSeed': ['1'], 'DefaultPixelValue': ['0']}
    # mutual information: ISH staining and Nissl are different stains, so only the
    # statistical dependence of their intensities can be relied on
    metric = 'AdvancedMattesMutualInformation'
    parameters = itk.ParameterObject.New()
    for step in steps:
        if step == 'bspline':
            grid = _ALIGN_GRID_UM / 1000.0
            pmap = parameters.GetDefaultParameterMap('bspline', resolutions, grid)
            for key, value in common.items():
                pmap[key] = value
            pmap['FinalGridSpacingInPhysicalUnits'] = [str(grid)]
            # the bending energy penalty keeps the deformation smooth where the tissue is
            # uniform or torn, instead of letting it follow noise
            pmap['Registration'] = ['MultiMetricMultiResolutionRegistration']
            pmap['Metric'] = [metric, 'TransformBendingEnergyPenalty']
            pmap['Metric0Weight'] = ['1']
            pmap['Metric1Weight'] = [str(_ALIGN_BENDING_WEIGHT)]
        else:
            pmap = parameters.GetDefaultParameterMap(step, resolutions)
            for key, value in common.items():
                pmap[key] = value
            pmap['Metric'] = [metric]
        parameters.AddParameterMap(pmap)

    with tempfile.TemporaryDirectory() as scratch:      # elastix writes its files here, not in the working directory
        _, transform = itk.elastix_registration_method(images[0], images[1], parameter_object=parameters,
                                                       log_to_console=False, output_directory=scratch)
        field = itk.array_from_image(itk.transformix_deformation_field(
            images[1], transform, output_directory=scratch))                               # (h, w, [x, y]) in mm
    return (field[..., 0] / mm).astype(np.float32), (field[..., 1] / mm).astype(np.float32)


def _section_pair(meta, image, save_dir, atlas_path, alignment=None):
    """A section at the alignment resolution and the atlas Nissl plane it corresponds to.

    Returns ``stain, tissue, atlas, um_per_pixel``; *atlas* is None when the
    section lies outside the atlas volume.
    """
    from scipy.ndimage import map_coordinates
    from .atlas_utils import load_allen_nissl

    scale = 2 ** _ALIGN_DOWNSAMPLE
    stain, tissue = _stain(fetch_section_image(image['id'], save_dir, _ALIGN_DOWNSAMPLE))
    h, w = stain.shape
    nissl = load_allen_nissl(atlas_path, 25)
    gx, gy = np.meshgrid((np.arange(w) + 0.5) * scale, (np.arange(h) + 0.5) * scale)
    ref = image_to_reference(meta, image, gx, gy, alignment)
    lo = np.maximum(np.floor(ref.reshape(-1, 3).min(axis=0) / 25).astype(int) - 2, 0)
    hi = np.minimum(np.ceil(ref.reshape(-1, 3).max(axis=0) / 25).astype(int) + 3, nissl.shape)
    atlas = None
    if np.all(hi - lo >= 2):
        block = np.asarray(nissl[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]], dtype=float)
        coords = (ref / 25 - 0.5 - lo).reshape(-1, 3).T
        atlas = map_coordinates(block, coords, order=1, mode='constant', cval=0).reshape(h, w)
        if atlas.max() <= 0:
            atlas = None
    return stain, tissue, atlas, image['resolution'] * scale


def _stain(picture):
    """Darkness of an ISH image, with strong labelling capped so that it does not dominate."""
    picture = picture.astype(float)
    if picture.ndim == 3:
        picture = picture[..., :3].min(axis=2)
    stain = 255 - picture
    tissue = stain > 8
    if tissue.any():
        stain = np.minimum(stain, np.percentile(stain[tissue], 97))
    return stain, tissue


def align_series(meta, save_location, atlas_path, reload=False):
    """Put the whole series of sections of an experiment in the right place in the atlas.

    The Allen Institute stacked the sections of an experiment into a volume
    and placed that volume in the atlas with a single linear transform. For
    some experiments this leaves sections several hundred um from their true
    level (front-back, for a coronal series), or at the wrong angle. No
    correction inside a section can undo that: the outline would be taken
    from the wrong part of the atlas.

    Here the stacked volume is matched in 3D to the Nissl volume of the 2011
    Allen Reference Atlas, using all the sections together. This is done with
    elastix: a linear fit first, then a smooth deformation (a B-spline with
    control points every 1 mm).

    Needs the optional package ``itk-elastix``.

    Parameters
    ----------
    meta : dict
        From :func:`fetch_section_metadata`.
    save_location : str
        Cache directory.
    atlas_path : str
        Atlas folder (the Nissl volume is downloaded there on first use).
    reload : bool
        Recompute even if cached.

    Returns
    -------
    dict
        ``'field'``: displacement (z, y, x, 3) in um to add to a position in
        the stacked volume (x, y, z components) before applying the Allen 3D
        transform; ``'origin'`` and ``'spacing'`` (x, y, z) of its grid in um.
    """
    from scipy.ndimage import gaussian_filter, map_coordinates
    from .atlas_utils import load_allen_nissl

    save_dir = os.path.join(save_location, 'expression', str(meta['experiment_id']), 'sections')
    path = os.path.join(save_dir, f'series_alignment_v{_ALIGN_VERSION}.npz')
    if os.path.exists(path) and not reload:
        with np.load(path) as f:
            return {'field': f['field'], 'origin': f['origin'], 'spacing': f['spacing']}
    try:
        import itk
        itk.ElastixRegistrationMethod
    except (ImportError, AttributeError) as err:
        raise ImportError(_ELASTIX_MISSING) from err

    images = sorted(meta['images'], key=lambda im: im['section_number'])
    z_of = np.array([im['section_number'] * meta['section_thickness'] for im in images])
    dz = float(np.median(np.diff(z_of))) if len(images) > 1 else float(meta['section_thickness'])
    corners = []
    for im in images:
        t = im['alignment2d']
        cx = np.array([0, im['width'], 0, im['width']])
        cy = np.array([0, 0, im['height'], im['height']])
        corners.append(np.c_[t[0] * cx + t[1] * cy + t[4], t[2] * cx + t[3] * cy + t[5]])
    corners = np.vstack(corners)
    gx = np.arange(corners[:, 0].min(), corners[:, 0].max(), _SERIES_GRID_UM)
    gy = np.arange(corners[:, 1].min(), corners[:, 1].max(), _SERIES_GRID_UM)
    gz = np.arange(z_of.min(), z_of.max() + dz / 2, dz)
    vx, vy = np.meshgrid(gx, gy)

    # the sections, stacked with the Allen 2D transforms (nearest section where one is missing)
    scale = 2 ** _SERIES_DOWNSAMPLE
    fixed = np.zeros((len(gz), len(gy), len(gx)), dtype=np.float32)
    planes = {}
    for k, z in enumerate(gz):
        nearest = int(np.argmin(np.abs(z_of - z)))
        if nearest not in planes:
            im = images[nearest]
            stain, _ = _stain(fetch_section_image(im['id'], save_dir, _SERIES_DOWNSAMPLE))
            stain = gaussian_filter(stain, _SERIES_GRID_UM / (im['resolution'] * scale) / 2)
            t = im['alignment2d']
            inv = np.linalg.inv(np.array([[t[0], t[1]], [t[2], t[3]]]))
            px = inv[0, 0] * (vx - t[4]) + inv[0, 1] * (vy - t[5])
            py = inv[1, 0] * (vx - t[4]) + inv[1, 1] * (vy - t[5])
            planes[nearest] = map_coordinates(stain, [py / scale - 0.5, px / scale - 0.5], order=1,
                                              mode='constant', cval=0)
        fixed[k] = planes[nearest]

    # the atlas Nissl volume on the same grid, through the Allen 3D transform
    nissl = np.asarray(load_allen_nissl(atlas_path, 25))
    a = np.asarray(meta['alignment3d'])
    zz, yy, xx = np.meshgrid(gz, gy, gx, indexing='ij')
    ref = np.stack([xx, yy, zz], axis=-1) @ a[:9].reshape(3, 3).T + a[9:]
    moving = map_coordinates(nissl, (ref / 25 - 0.5).reshape(-1, 3).T, order=1, mode='constant',
                             cval=0).reshape(fixed.shape).astype(np.float32)

    step = 4                                   # the field is smooth: keep it every 200 um in the plane
    spacing = np.array([_SERIES_GRID_UM * step, _SERIES_GRID_UM * step, dz])
    origin = np.array([gx[0], gy[0], gz[0]])
    field = np.zeros((len(gz), len(gy[::step]), len(gx[::step]), 3), dtype=np.float32)
    if moving.max() > 0 and fixed.max() > 0 and len(gz) >= 4:
        mm = [_SERIES_GRID_UM / 1000.0, _SERIES_GRID_UM / 1000.0, dz / 1000.0]
        itk_images = []
        for volume in (fixed, moving):
            volume = itk.image_from_array(np.ascontiguousarray(volume))
            volume.SetSpacing(mm)
            itk_images.append(volume)
        common = {'NumberOfResolutions': ['3'], 'MaximumNumberOfIterations': ['500'],
                  'NumberOfSpatialSamples': ['8000'], 'NewSamplesEveryIteration': ['true'],
                  'ImageSampler': ['RandomCoordinate'], 'NumberOfHistogramBins': ['32'],
                  'AutomaticTransformInitialization': ['false'], 'WriteResultImage': ['false'],
                  'RandomSeed': ['1'],
                  # sections are far apart: only reduce the resolution within their plane
                  'ImagePyramidSchedule': ['4', '4', '1', '2', '2', '1', '1', '1', '1']}
        metric = 'AdvancedMattesMutualInformation'
        parameters = itk.ParameterObject.New()
        affine = parameters.GetDefaultParameterMap('affine', 3)
        for key, value in common.items():
            affine[key] = value
        affine['Metric'] = [metric]
        parameters.AddParameterMap(affine)
        grid = _SERIES_BSPLINE_UM / 1000.0
        bspline = parameters.GetDefaultParameterMap('bspline', 3, grid)
        for key, value in common.items():
            bspline[key] = value
        bspline['FinalGridSpacingInPhysicalUnits'] = [str(grid)]
        bspline['Registration'] = ['MultiMetricMultiResolutionRegistration']
        bspline['Metric'] = [metric, 'TransformBendingEnergyPenalty']
        bspline['Metric0Weight'] = ['1']
        bspline['Metric1Weight'] = [str(_ALIGN_BENDING_WEIGHT)]
        parameters.AddParameterMap(bspline)
        try:
            with tempfile.TemporaryDirectory() as scratch:      # elastix writes its files here
                _, transform = itk.elastix_registration_method(itk_images[0], itk_images[1],
                                                               parameter_object=parameters, log_to_console=False,
                                                               output_directory=scratch)
                full = itk.array_from_image(itk.transformix_deformation_field(itk_images[1], transform,
                                                                              output_directory=scratch))
            field = (full[:, ::step, ::step] * 1000.0).astype(np.float32)        # mm -> um
        except Exception as err:        # elastix found no solution: keep the Allen placement
            warnings.warn(f'Could not align the section series of experiment {meta["experiment_id"]} '
                          f'({err}); using the Allen placement for it.')
    os.makedirs(save_dir, exist_ok=True)
    np.savez_compressed(path, field=field, origin=origin, spacing=spacing)
    return {'field': field, 'origin': origin, 'spacing': spacing}


def align_section(meta, image, save_location, atlas_path, reload=False):
    """Line one ISH section up with the atlas, using the tissue itself.

    This happens in two steps:

    1. The whole series the section belongs to is put in the right place in
       the atlas, in 3D (:func:`align_series`). This corrects the level and
       angle of the section.
    2. The section is then corrected within its own plane. Every section is
       stretched a little differently when it is mounted, which the Allen
       alignment (a linear transform) cannot follow, so structures are
       typically 100-200 um from their outline. The section is matched to
       the Nissl plane of the 2011 Allen Reference Atlas that it corresponds
       to, with `elastix <https://elastix.dev>`_: a linear fit, then a
       smooth deformation (a B-spline with control points every 300 um).

    Both steps compare images by mutual information, which works for two
    different stains, and penalise sharp bending so that the deformation
    stays smooth where the tissue is uniform or torn. Only the look of the
    tissue is used, never the gene's expression pattern or the region you
    are interested in, and strong labelling is capped so it cannot steer the
    result. The same procedure therefore works for any gene.

    Needs the optional package ``itk-elastix``.

    How good is it? On marker genes, outlines end up about 60 um (median)
    from the labelled cells, instead of 170-200 um with the Allen alignment.
    It is not a guarantee: single sections can still be 100-300 um off,
    mostly in the brainstem, and about one section in seven ends up worse
    than with the Allen alignment. See the gene expression page of the
    documentation.

    Parameters
    ----------
    meta, image : dict
        From :func:`fetch_section_metadata`.
    save_location : str
        Cache directory.
    atlas_path : str
        Atlas folder (the Nissl volume is downloaded there on first use).
    reload : bool
        Recompute even if cached.

    Returns
    -------
    dict
        ``'dx'``, ``'dy'``: displacement, in pixels of the downsampled image,
        to add to a pixel position before applying the Allen transform;
        ``'scale'``: full-resolution pixels per pixel of the displacement field;
        ``'series'``: the 3D correction of the series, from :func:`align_series`.
        Pass the whole dictionary to :func:`image_to_reference`.
    """
    save_dir = os.path.join(save_location, 'expression', str(meta['experiment_id']), 'sections')
    path = os.path.join(save_dir, f'{image["id"]}_alignment_v{_ALIGN_VERSION}.npz')
    scale = 2 ** _ALIGN_DOWNSAMPLE
    um = image['resolution'] * scale
    series = align_series(meta, save_location, atlas_path, reload)

    if os.path.exists(path) and not reload:
        with np.load(path) as f:
            return {'dx': f['dx'], 'dy': f['dy'], 'scale': float(scale), 'series': series}

    stain, tissue, atlas, um = _section_pair(meta, image, save_dir, atlas_path, {'series': series})
    dy = dx = np.zeros(stain.shape, dtype=np.float32)
    if atlas is not None and tissue.any():
        try:
            dx, dy = _elastix_displacement(stain, atlas, um)
        except ImportError:
            raise
        except Exception as err:        # elastix found no solution: keep the Allen alignment
            warnings.warn(f'Could not align section image {image["id"]} ({err}); '
                          'using the Allen alignment for it.')
    os.makedirs(save_dir, exist_ok=True)
    np.savez_compressed(path, dx=dx, dy=dy, scale=scale)
    return {'dx': dx, 'dy': dy, 'scale': float(scale), 'series': series}


def _region_fraction_per_section(meta, av, atlas_resolution, region_idx, step_um=100, alignment=None):
    """For each section image, which pixels (on a coarse lattice) fall in the regions, per hemisphere."""
    midline = av.shape[2] * atlas_resolution / 2
    all_idx = np.concatenate(region_idx)
    out = []
    for image in meta['images']:
        step = step_um / image['resolution']
        xs = np.arange(step / 2, image['width'], step)
        ys = np.arange(step / 2, image['height'], step)
        gx, gy = np.meshgrid(xs, ys)
        ref = image_to_reference(meta, image, gx, gy, alignment)
        vox = np.floor(ref / atlas_resolution).astype(int)
        inside = np.all((vox >= 0) & (vox < np.array(av.shape)), axis=-1)
        label = np.zeros(gx.shape, dtype=av.dtype)
        label[inside] = av[vox[inside, 0], vox[inside, 1], vox[inside, 2]]
        in_region = np.isin(label, all_idx)
        out.append({'x': gx, 'y': gy, 'in_region': in_region, 'first_side': ref[..., 2] < midline,
                    'ap': float(ref[..., 0].mean())})
    return out


def plot_expression_sections(expr, regions, slices=6, margin=500, resolution=4, view='ish', align=True):
    """Plot full-resolution ISH section images through one or more regions.

    See :meth:`bsv.Expression.plot_sections`.
    """
    import matplotlib.pyplot as plt
    from .atlas_utils import load_atlas, find_structure_indices, get_structure_color

    if view not in VIEWS:
        raise ValueError(f'view must be one of {VIEWS}, got {view!r}')
    regions = [regions] if isinstance(regions, str) else list(regions)
    av, st = load_atlas(expr.atlas_path, expr.atlas_type, expr.atlas_resolution)
    res = expr.atlas_resolution

    region_idx, region_color = [], []
    for region in regions:
        idx = find_structure_indices(st, region)
        if not idx:
            raise ValueError(f'No atlas structure found for region {region!r}')
        region_idx.append(np.asarray(idx))
        region_color.append(get_structure_color(st, idx[0]))
    if any(np.abs(a - b).max() < 0.15 for i, a in enumerate(region_color) for b in region_color[i + 1:]):
        palette = [(0.84, 0.15, 0.16), (0.12, 0.47, 0.71), (0.17, 0.63, 0.17), (1.0, 0.5, 0.05)]
        region_color = [palette[k % len(palette)] for k in range(len(regions))]

    rows = []   # one per gene: list of panels
    for gene in expr.genes:
        experiment = _experiment_for_gene(expr, gene)
        meta = fetch_section_metadata(experiment['id'], expr.cache_path)
        save_dir = os.path.join(expr.cache_path, 'expression', str(experiment['id']), 'sections')
        series = None
        if align:       # which sections cross the regions depends on where the series really is
            try:
                series = {'series': align_series(meta, expr.cache_path, expr.atlas_path)}
            except ImportError as err:
                warnings.warn(f'{err} Drawing outlines with the Allen alignment.')
                align = False
        coarse = _region_fraction_per_section(meta, av, res, region_idx, alignment=series)
        # one hemisphere: the one with more of the regions in this experiment
        first = sum((c['in_region'] & c['first_side']).sum() for c in coarse)
        second = sum((c['in_region'] & ~c['first_side']).sum() for c in coarse)
        for c in coarse:
            c['mask'] = c['in_region'] & (c['first_side'] if first >= second else ~c['first_side'])
        hits = [k for k, c in enumerate(coarse) if c['mask'].any()]
        if not hits:
            raise ValueError(f'No section of experiment {experiment["id"]} ({gene}) crosses {regions}')
        if len(hits) > slices:
            hits = [hits[k] for k in np.floor(np.linspace(0, len(hits) - 1, slices) + 0.5).astype(int)]

        # same field of view (in um) for every section of this gene
        boxes = []
        for k in hits:
            c, image = coarse[k], meta['images'][k]
            x, y = c['x'][c['mask']], c['y'][c['mask']]
            boxes.append((x.min(), x.max(), y.min(), y.max(), image['resolution']))
        width_um = max((b[1] - b[0]) * b[4] for b in boxes) + 2 * margin + 100
        height_um = max((b[3] - b[2]) * b[4] for b in boxes) + 2 * margin + 100

        panels = []
        for k, box in zip(hits, boxes):
            image = meta['images'][k]
            px = image['resolution']
            downsample = int(max(0, np.floor(np.log2(max(resolution / px, 1)) + 0.5)))
            scale = 2 ** downsample
            w = int(min(width_um / px, image['width']))
            h = int(min(height_um / px, image['height']))
            left = int(np.clip((box[0] + box[1]) / 2 - w / 2, 0, image['width'] - w))
            top = int(np.clip((box[2] + box[3]) / 2 - h / 2, 0, image['height'] - h))
            picture = fetch_section_image(image['id'], save_dir, downsample, left, top, w, h, view)

            # atlas labels on a lattice at the atlas resolution, for the outlines
            step = res / px
            gx, gy = np.meshgrid(np.arange(left + step / 2, left + w, step),
                                 np.arange(top + step / 2, top + h, step))
            alignment = None
            if align:
                try:
                    alignment = align_section(meta, image, expr.cache_path, expr.atlas_path)
                except ImportError as err:
                    warnings.warn(f'{err} Drawing outlines with the Allen alignment.')
                    align = False
            ref = image_to_reference(meta, image, gx, gy, alignment)
            vox = np.floor(ref / res).astype(int)
            inside = np.all((vox >= 0) & (vox < np.array(av.shape)), axis=-1)
            label = np.zeros(gx.shape, dtype=av.dtype)
            label[inside] = av[vox[inside, 0], vox[inside, 1], vox[inside, 2]]
            panels.append({'image': picture, 'image_id': image['id'],
                           'section_number': image['section_number'],
                           'experiment_id': experiment['id'], 'gene': gene,
                           'ap_um': float(ref[..., 0].mean()), 'um_per_pixel': px * scale,
                           'left': left, 'top': top, 'label': label,
                           'label_x': (gx[0] - left) / scale, 'label_y': (gy[:, 0] - top) / scale})
        rows.append(sorted(panels, key=lambda p: p['ap_um']))   # anterior to posterior

    n_cols = max(len(r) for r in rows)
    fig, axes = plt.subplots(len(rows), n_cols, figsize=(3 * n_cols, 3 * len(rows) + 0.3), squeeze=False)
    fig.patch.set_facecolor('white')
    for i_row, panels in enumerate(rows):
        for i_col in range(n_cols):
            ax = axes[i_row, i_col]
            ax.axis('off')
            if i_col >= len(panels):
                continue
            p = panels[i_col]
            ax.imshow(p['image'])
            for idx, color in zip(region_idx, region_color):
                mask = np.isin(p['label'], idx)
                if mask.any():
                    ax.contour(p['label_x'], p['label_y'], mask, levels=[0.5], colors=[color], linewidths=1.5)
            ax.set_xlim(0, p['image'].shape[1])
            ax.set_ylim(p['image'].shape[0], 0)
            prefix = 'ARA level: ' if i_col == 0 else ''
            ax.set_title(f'{prefix}{p["ap_um"] / 100:.0f}', fontsize=12)
            if i_col == 0:
                ax.text(-0.05, 0.5, p['gene'], transform=ax.transAxes, fontweight='bold',
                        fontsize=16, ha='right', va='center', rotation=90)
                bar_um = 500 if p['image'].shape[1] * p['um_per_pixel'] < 4000 else 1000
                bar = bar_um / p['um_per_pixel']
                x0, y0 = p['image'].shape[1] * 0.05, p['image'].shape[0] * 0.95
                bar_color = 'white' if view == 'expression' else 'black'   # the mask has a black background
                ax.plot([x0, x0 + bar], [y0, y0], color=bar_color, linewidth=2.5)
                ax.text(x0 + bar / 2, y0 - p['image'].shape[0] * 0.02, f'{bar_um / 1000:g} mm',
                        ha='center', va='bottom', fontsize=10, color=bar_color)
    for k, (region, color) in enumerate(zip(regions, region_color)):
        fig.text(0.99, 0.02 + 0.05 * (len(regions) - 1 - k), region, color=color,
                 fontweight='bold', fontsize=14, ha='right', va='bottom')
    plt.tight_layout()
    plt.show(block=False)
    for panels in rows:
        for p in panels:
            del p['label'], p['label_x'], p['label_y']
    return rows


def _experiment_for_gene(expr, gene):
    """The experiment shown for a gene: a coronal one when there is one."""
    candidates = [e for e in expr.experiments if e['gene'] == gene]
    return next((e for e in candidates if e['plane'] == 'coronal'), candidates[0])


def _smooth_outlines(label):
    """Atlas labels with rounded borders, and an anti-aliased drawing (0 to 1) of those borders.

    Atlas voxels give staircase borders once drawn larger than they are. The
    labels are put on a grid twice as fine and each point takes the most
    common label around it, which rounds the steps; the borders are then
    drawn on the fine grid and averaged back down, which softens the lines.
    """
    from scipy.ndimage import median_filter, gaussian_filter
    h, w = label.shape
    fine = np.repeat(np.repeat(label, 2, axis=0), 2, axis=1)
    fine = median_filter(fine, size=5)      # with two labels across a border, the median is the commoner one
    edge = np.zeros(fine.shape, dtype=bool)
    edge[:, 1:] |= fine[:, 1:] != fine[:, :-1]
    edge[1:, :] |= fine[1:, :] != fine[:-1, :]
    line = gaussian_filter(edge.astype(float), 0.8).reshape(h, 2, w, 2).mean(axis=(1, 3))
    return fine[::2, ::2], np.clip(2.2 * line, 0, 1)


def plot_expression_interactive(expr, regions=None, resolution=16, view='signal', align=True, boundaries=True,
                                static_ap=None, save_path=None, save_gif=None, gif_step=1, gif_fps=4,
                                gif_width=900, warp=True):
    """Scroll through the ISH sections of one or more genes, with the atlas drawn on them.

    See :meth:`bsv.Expression.plot_interactive`.
    """
    import matplotlib.pyplot as plt
    from scipy.ndimage import gaussian_filter
    from .atlas_utils import load_atlas, find_structure_indices, get_structure_color

    if view not in VIEWS + ('signal',):
        raise ValueError(f"view must be one of {VIEWS + ('signal',)}, got {view!r}")
    signal_view = view == 'signal'       # detected expression only, one colour per gene, on the atlas drawing
    if signal_view:
        warp = True                      # genes can only share one drawing in the atlas frame
    regions = [] if regions is None else [regions] if isinstance(regions, str) else list(regions)
    av, st = load_atlas(expr.atlas_path, expr.atlas_type, expr.atlas_resolution)
    res = expr.atlas_resolution
    region_idx, region_color = [], []
    for region in regions:
        idx = find_structure_indices(st, region)
        if not idx:
            raise ValueError(f'No atlas structure found for region {region!r}')
        region_idx.append(np.asarray(idx))
        region_color.append(get_structure_color(st, idx[0]))
    if any(np.abs(a - b).max() < 0.15 for i, a in enumerate(region_color) for b in region_color[i + 1:]):
        palette = [(0.84, 0.15, 0.16), (0.12, 0.47, 0.71), (0.17, 0.63, 0.17), (1.0, 0.5, 0.05)]
        region_color = [palette[k % len(palette)] for k in range(len(regions))]

    # the sections of each gene, front to back
    series_of = []
    for gene in expr.genes:
        experiment = _experiment_for_gene(expr, gene)
        meta = fetch_section_metadata(experiment['id'], expr.cache_path)
        series = None
        if align:
            try:
                series = {'series': align_series(meta, expr.cache_path, expr.atlas_path)}
            except ImportError as err:
                warnings.warn(f'{err} Drawing the atlas with the Allen alignment.')
                align = False
        level = []
        for image in meta['images']:
            centre = image_to_reference(meta, image, np.array([image['width'] / 2]),
                                        np.array([image['height'] / 2]), series)
            level.append(float(centre[0, 0]))
        order = np.argsort(level)
        series_of.append({'gene': gene, 'experiment': experiment, 'meta': meta,
                          'images': [meta['images'][k] for k in order], 'ap': np.array(level)[order]})
    ap_axis = series_of[0]['ap']          # the slider follows the sections of the first gene

    panels = {}
    background = 255 if view == 'ish' else 0              # the expression mask has a black background
    # the atlas frame the sections are warped into: the box around the brain, seen from the front
    brain = np.any(av > 1, axis=0)
    rows, cols = np.nonzero(brain.any(axis=1))[0], np.nonzero(brain.any(axis=0))[0]
    pad = 300.0
    frame = (max(rows[0] * res - pad, 0), min((rows[-1] + 1) * res + pad, av.shape[1] * res),
             max(cols[0] * res - pad, 0), min((cols[-1] + 1) * res + pad, av.shape[2] * res))   # DV, ML in um

    def _warped(picture, meta, image, alignment, scale):
        """The section resampled into the atlas frame, and the atlas label of each of its pixels."""
        from scipy.interpolate import LinearNDInterpolator
        from scipy.ndimage import map_coordinates
        pixel = image['resolution'] * scale
        step = 4 * scale                                 # where each point of the section falls in the atlas
        gx, gy = np.meshgrid(np.arange(step / 2, image['width'], step), np.arange(step / 2, image['height'], step))
        ref = image_to_reference(meta, image, gx, gy, alignment)
        # ... inverted: for each point of the atlas frame, where it is in the section (and at which level)
        inverse = LinearNDInterpolator(ref[..., 1:].reshape(-1, 2),
                                       np.stack([gx.ravel(), gy.ravel(), ref[..., 0].ravel()], axis=1))
        dv, ml = np.meshgrid(np.arange(frame[0] + pixel / 2, frame[1], pixel),
                             np.arange(frame[2] + pixel / 2, frame[3], pixel), indexing='ij')
        found = inverse(dv, ml)
        covered = ~np.isnan(found[..., 0])
        at = [np.where(covered, found[..., 1] / scale - 0.5, -10), np.where(covered, found[..., 0] / scale - 0.5, -10)]
        picture = picture[..., :3] if picture.ndim == 3 else np.repeat(picture[..., None], 3, axis=2)
        # outside the section, continue with the colour of the empty slide around the tissue
        rim = np.concatenate([picture[0], picture[-1], picture[:, 0], picture[:, -1]]).astype(float)
        fill = np.median(rim, axis=0) if view == 'ish' else np.full(3, float(background))
        out = np.stack([map_coordinates(picture[..., c].astype(float), at, order=1, mode='constant', cval=fill[c])
                        for c in range(3)], axis=-1)
        out = np.clip(out, 0, 255).astype(np.uint8)
        vox = np.floor(np.stack([np.where(covered, found[..., 2], 0), dv, ml], axis=-1) / res).astype(int)
        inside = covered & np.all((vox >= 0) & (vox < np.array(av.shape)), axis=-1)
        label = np.ones(dv.shape, dtype=av.dtype)        # 1: outside the brain
        label[inside] = av[vox[inside, 0], vox[inside, 1], vox[inside, 2]]
        level = float(np.median(found[..., 2][inside])) if inside.any() else float(ref[..., 0].mean())
        return out, label, level

    def _panel(i_gene, i_section):
        key = (i_gene, i_section)
        if key in panels:
            return panels[key]
        entry = series_of[i_gene]
        meta, image = entry['meta'], entry['images'][i_section]
        px = image['resolution']
        downsample = int(max(0, np.floor(np.log2(max(resolution / px, 1)) + 0.5)))
        scale = 2 ** downsample
        save_dir = os.path.join(expr.cache_path, 'expression', str(meta['experiment_id']), 'sections')
        picture = fetch_section_image(image['id'], save_dir, downsample,
                                      view='expression' if signal_view else view)
        alignment = align_section(meta, image, expr.cache_path, expr.atlas_path) if align else None
        if warp:                                         # every section in the same atlas frame
            picture, label, level = _warped(picture, meta, image, alignment, scale)
            x, y = np.arange(label.shape[1]) + 0.5, np.arange(label.shape[0]) + 0.5
        else:                                            # the section as it was imaged
            step = scale                                 # atlas label of every pixel shown, for the outlines
            gx, gy = np.meshgrid(np.arange(step / 2, image['width'], step),
                                 np.arange(step / 2, image['height'], step))
            ref = image_to_reference(meta, image, gx, gy, alignment)
            vox = np.floor(ref / res).astype(int)
            inside = np.all((vox >= 0) & (vox < np.array(av.shape)), axis=-1)
            label = np.ones(gx.shape, dtype=av.dtype)    # 1: outside the brain
            label[inside] = av[vox[inside, 0], vox[inside, 1], vox[inside, 2]]
            x, y, level = gx[0] / scale, gy[:, 0] / scale, float(ref[..., 0].mean())
        label, edge = _smooth_outlines(label)            # borders between atlas structures, as smooth lines
        panels[key] = {'image': picture, 'label': label, 'edge': edge, 'x': x, 'y': y,
                       'ap_um': level, 'um_per_pixel': px * scale,
                       'image_id': image['id'], 'section_number': image['section_number']}
        if signal_view:                                  # how strongly expression was detected, 0 to 1
            panels[key]['signal'] = np.clip((picture.max(axis=2).astype(float) - 40) / 160, 0, 1)
        return panels[key]

    line = (1.0, 1.0, 1.0) if view == 'expression' else (0.1, 0.2, 0.45)   # the mask has a black background

    gene_color = [(0.12, 0.47, 0.71), (1.0, 0.5, 0.05), (0.17, 0.63, 0.17), (0.84, 0.15, 0.16),
                  (0.58, 0.4, 0.74), (0.55, 0.34, 0.29)]

    def _draw_signal(i_section):
        """All genes in one panel: detected expression in the colour of the gene, on the atlas drawing."""
        from matplotlib.patches import Patch
        shown = [_panel(i_gene, int(np.argmin(np.abs(entry['ap'] - ap_axis[i_section]))))
                 for i_gene, entry in enumerate(series_of)]
        first = shown[0]                                 # the atlas is drawn on the plane of the first gene
        fig, ax = plt.subplots(figsize=(9, 5.6))
        fig.patch.set_facecolor('white')
        ax.axis('off')
        drawing = np.ones(first['label'].shape + (3,))
        for idx in region_idx:
            drawing[np.isin(first['label'], idx)] = 0.87             # the regions asked for, in light grey
        ax.imshow(drawing, interpolation='nearest')
        for i_gene, p in enumerate(shown):
            layer = np.zeros(p['signal'].shape + (4,))
            layer[..., :3] = gene_color[i_gene % len(gene_color)]
            layer[..., 3] = p['signal']
            ax.imshow(layer, interpolation='nearest', extent=(0, drawing.shape[1], drawing.shape[0], 0))
        if boundaries:
            overlay = np.zeros(first['edge'].shape + (4,))
            overlay[..., 3] = 0.75 * first['edge']
            ax.imshow(overlay, interpolation='nearest')
        for idx, color in zip(region_idx, region_color):
            mask = np.isin(first['label'], idx)
            if mask.any():
                ax.contour(first['x'], first['y'], gaussian_filter(mask.astype(float), 1.0), levels=[0.5],
                           colors='black', linewidths=1.2)
        ax.set_xlim(0, drawing.shape[1])
        ax.set_ylim(drawing.shape[0], 0)
        bar = 1000 / first['um_per_pixel']
        x0, y0 = drawing.shape[1] * 0.03, drawing.shape[0] * 0.97
        ax.plot([x0, x0 + bar], [y0, y0], color='black', linewidth=2.5)
        ax.text(x0 + bar / 2, y0 - drawing.shape[0] * 0.015, '1 mm', ha='center', va='bottom', fontsize=9)
        handles = [Patch(facecolor=gene_color[k % len(gene_color)], label=entry['gene'])
                   for k, entry in enumerate(series_of)]
        ax.legend(handles=handles, loc='upper right', title='Genes', framealpha=0.6, fontsize=9)
        shaded = f'      shaded: {", ".join(regions)}' if regions else ''
        ax.set_title(f'ISH expression      ARA level {first["ap_um"] / 100:.0f}{shaded}', fontsize=11, pad=6)
        plt.tight_layout()
        return fig

    def _draw(i_section):
        if signal_view:
            return _draw_signal(i_section)
        n = len(series_of)
        fig, axes = plt.subplots(1, n, figsize=(5.2 * n, 4.4), squeeze=False)
        fig.patch.set_facecolor('white')
        for i_gene, entry in enumerate(series_of):
            ax = axes[0, i_gene]
            ax.axis('off')
            nearest = int(np.argmin(np.abs(entry['ap'] - ap_axis[i_section])))
            p = _panel(i_gene, nearest)
            ax.imshow(p['image'])
            extent = (p['x'][0], p['x'][-1], p['y'][-1], p['y'][0])
            if boundaries:
                overlay = np.zeros(p['edge'].shape + (4,))
                overlay[..., :3] = line
                overlay[..., 3] = 0.4 * p['edge']
                ax.imshow(overlay, extent=extent, interpolation='nearest')
            for idx, color in zip(region_idx, region_color):
                mask = np.isin(p['label'], idx)
                if mask.any():
                    ax.contour(p['x'], p['y'], gaussian_filter(mask.astype(float), 1.0), levels=[0.5],
                               colors=[color], linewidths=1.6)
            ax.set_xlim(0, p['image'].shape[1])
            ax.set_ylim(p['image'].shape[0], 0)
            ax.set_title(f'{entry["gene"]}      ARA level {p["ap_um"] / 100:.0f}', fontsize=12)
            if i_gene == 0:
                bar = 1000 / p['um_per_pixel']
                x0, y0 = p['image'].shape[1] * 0.04, p['image'].shape[0] * 0.96
                bar_color = 'white' if view == 'expression' else 'black'
                ax.plot([x0, x0 + bar], [y0, y0], color=bar_color, linewidth=2.5)
                ax.text(x0 + bar / 2, y0 - p['image'].shape[0] * 0.015, '1 mm', ha='center', va='bottom',
                        fontsize=9, color=bar_color)
        for k, (region, color) in enumerate(zip(regions, region_color)):
            fig.text(0.995, 0.02 + 0.06 * (len(regions) - 1 - k), region, color=color, fontweight='bold',
                     fontsize=12, ha='right', va='bottom')
        plt.tight_layout()
        return fig

    # ------------------------------------- animated GIF (scroll through the brain)
    if save_gif is not None:
        try:
            from PIL import Image
        except ImportError as exc:
            raise ImportError('Saving a GIF requires Pillow (pip install pillow).') from exc
        frames = []
        for i_section in range(0, len(ap_axis), max(1, int(gif_step))):
            fig = _draw(i_section)
            fig.canvas.draw()
            w, h = fig.canvas.get_width_height()
            rgba = np.frombuffer(fig.canvas.buffer_rgba(), dtype=np.uint8).reshape(h, w, 4)
            img = Image.fromarray(rgba[:, :, :3].copy())
            if gif_width and img.width > gif_width:
                img = img.resize((int(gif_width), round(img.height * gif_width / img.width)))
            frames.append(img)
            plt.close(fig)
        if frames:
            # one palette for the whole animation, so that colours do not change between frames
            sample = frames[::max(1, len(frames) // 8)]
            strip = Image.new('RGB', (sample[0].width * len(sample), sample[0].height), 'white')
            for k, img in enumerate(sample):
                strip.paste(img.resize(sample[0].size), (k * sample[0].width, 0))
            for k, color in enumerate(gene_color + list(region_color)):     # the colours of the legend, exactly
                strip.paste(tuple(int(round(255 * c)) for c in color[:3]), (40 * k, 0, 40 * k + 40, 40))
            palette = strip.quantize(colors=255)
            frames = [img.quantize(palette=palette, dither=Image.Dither.NONE) for img in frames]
            frames[0].save(save_gif, save_all=True, append_images=frames[1:],
                           duration=int(1000 / max(gif_fps, 1)), loop=0, optimize=True)
            print(f'Saved GIF: {save_gif} ({len(frames)} frames)')
        return

    # ------------------------------------- static render (docs / headless use)
    if static_ap is not None:
        fig = _draw(int(np.argmin(np.abs(ap_axis - static_ap * 100.0))))
        if save_path:
            fig.savefig(save_path, facecolor='white', bbox_inches='tight', dpi=150)
            print(f'Saved: {save_path}')
        plt.show(block=False)
        return

    # --------------------------------------------------------- widget assembly
    import ipywidgets as widgets
    from IPython.display import display, clear_output

    out = widgets.Output()
    slider = widgets.IntSlider(min=0, max=len(ap_axis) - 1, value=len(ap_axis) // 2,
                               description='Section (front to back)', continuous_update=False,
                               style={'description_width': 'initial'}, layout=widgets.Layout(width='520px'))

    def _show(_change=None):
        with out:
            clear_output(wait=True)
            _draw(slider.value)
            plt.show()

    slider.observe(_show, names='value')
    display(widgets.VBox([slider, out]))
    _show()
