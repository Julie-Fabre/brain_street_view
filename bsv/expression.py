"""Gene expression from the Allen Mouse Brain Atlas in situ hybridization (ISH) data.

    >>> import bsv
    >>> bsv.set_paths(atlas='/path/to/allenCCF', cache='/path/to/cache')
    >>> expr = bsv.load_expression(['Drd1', 'Drd2'])
    >>> expr.plot('CP')          # one row per gene, same slices as proj.plot('CP')

The ISH expression grids (Lein et al., Nature, 2007) are 200 um volumes in the
same reference frame as the 100 um projection grids. They are upsampled here
to the projection grid, so ``expr.data`` has the same shape and orientation as
``proj.data`` and the two can be compared voxel by voxel.

Note that the ISH data were registered to the original Nissl-based Allen
Reference Atlas, not to the CCFv3 the atlas outlines come from, so expect an
offset of up to a few hundred micrometres at region borders.
"""
import os
import time
import zipfile
import warnings

import numpy as np
import requests

from .config import resolve_atlas_path, resolve_cache_path
from .fetch_connectivity_images import PROJECTION_GRID_SIZE
from .plot_connectivity import plot_connectivity

EXPRESSION_GRID_SIZE = (67, 41, 58)   # AP x DV x ML, 200 um voxels
EXPRESSION_METRICS = ('energy', 'density', 'intensity')
_MOUSE_BRAIN_ISH_PRODUCT = 1          # Allen "Mouse Brain" ISH product id
_API = 'http://api.brain-map.org'


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    return list(value)


def find_expression_experiments(genes, plane=None):
    """Query the Allen API for ISH experiments by gene.

    Parameters
    ----------
    genes : str or list of str
        Gene acronym(s), e.g. ``['Drd1', 'Drd2']`` (case-sensitive, as on
        mouse.brain-map.org).
    plane : str, optional
        ``'coronal'`` or ``'sagittal'`` to keep only experiments cut in that
        plane. Default: both. Coronal experiments cover both hemispheres but
        exist for ~4000 genes only; sagittal experiments exist for ~20000
        genes and cover one hemisphere.

    Returns
    -------
    list of dict
        One entry per experiment, with keys ``'id'``, ``'gene'`` and
        ``'plane'``, ordered like *genes*.
    """
    genes = _as_list(genes)
    if plane not in (None, '', 'coronal', 'sagittal'):
        raise ValueError(f"plane must be 'coronal', 'sagittal' or None, got {plane!r}")
    if not genes:
        return []

    gene_list = ','.join(f"'{g}'" for g in genes)
    criteria = ('model::SectionDataSet,rma::criteria,[failed$eqfalse],'
                f'products[id$eq{_MOUSE_BRAIN_ISH_PRODUCT}],'
                f'genes[acronym$in{gene_list}]')
    if plane:
        criteria += f",plane_of_section[name$eq'{plane}']"
    criteria += ',rma::include,genes,plane_of_section,rma::options[num_rows$eqall]'

    result = None
    for attempt in range(3):
        try:
            resp = requests.get(f'{_API}/api/v2/data/query.json', params={'criteria': criteria})
            result = resp.json()
            if result.get('success'):
                break
        except Exception:
            pass
        if attempt < 2:
            time.sleep(1)
    if result is None or not result.get('success'):
        raise RuntimeError('Allen API query for ISH experiments failed')

    experiments = []
    for entry in result.get('msg', []):
        acronyms = [g['acronym'] for g in entry.get('genes', [])]
        gene = next((a for a in acronyms if a in genes), acronyms[0] if acronyms else '')
        experiments.append({'id': entry['id'], 'gene': gene,
                            'plane': entry.get('plane_of_section', {}).get('name', '')})
    experiments.sort(key=lambda e: (genes.index(e['gene']) if e['gene'] in genes else len(genes),
                                    e['plane'], e['id']))

    for gene in genes:
        n = sum(e['gene'] == gene for e in experiments)
        print(f'Found {n} ISH experiment(s) for {gene}')
    return experiments


def fetch_expression_images(experiment_id, save_file_path, metric='energy'):
    """Download the 200 um expression grid for a single ISH experiment.

    Saves ``<metric>.raw`` into *save_file_path*; skipped if already there.

    Returns
    -------
    bool
        True on success, False on failure.
    """
    if metric not in EXPRESSION_METRICS:
        raise ValueError(f'metric must be one of {EXPRESSION_METRICS}, got {metric!r}')
    os.makedirs(save_file_path, exist_ok=True)
    raw_path = os.path.join(save_file_path, f'{metric}.raw')
    if os.path.exists(raw_path):
        return True

    url = f'{_API}/grid_data/download/{experiment_id}?include={metric}'
    zip_path = os.path.join(save_file_path, f'temp_{metric}.zip')
    try:
        resp = requests.get(url, stream=True)
        resp.raise_for_status()
        with open(zip_path, 'wb') as f:
            for chunk in resp.iter_content(chunk_size=8192):
                f.write(chunk)
        with zipfile.ZipFile(zip_path, 'r') as z:
            z.extract(f'{metric}.raw', save_file_path)
    except Exception as e:
        print(f'Warning: Failed to download expression data for experiment {experiment_id}: {e}')
        return False
    finally:
        if os.path.exists(zip_path):
            os.remove(zip_path)
    return os.path.exists(raw_path)


def _read_expression_grid(raw_path):
    """Read a 200 um grid, mark missing voxels NaN, upsample to the 100 um projection grid."""
    grid = np.fromfile(raw_path, dtype='<f4').reshape(EXPRESSION_GRID_SIZE, order='F')
    grid = grid.astype(float)
    grid[grid < 0] = np.nan   # -1 marks voxels with no data (e.g. outside a sagittal series)
    for axis in range(3):
        grid = np.repeat(grid, 2, axis=axis)
    n_ap, n_dv, n_ml = PROJECTION_GRID_SIZE
    return grid[:n_ap, :n_dv, :n_ml]


def fetch_expression_data(experiments, save_location, metric='energy', reload=False):
    """Download ISH expression grids and average them per gene.

    Parameters
    ----------
    experiments : list of dict
        As returned by :func:`find_expression_experiments`.
    save_location : str
        Cache directory; grids go to ``<save_location>/expression/<id>/``.
    metric : str
        ``'energy'`` (default; expressing-pixel intensity summed per voxel
        area, the Allen standard), ``'density'`` (fraction of expressing
        pixels) or ``'intensity'`` (mean intensity of expressing pixels).
    reload : bool
        Re-download even if cached.

    Returns
    -------
    data : numpy.ndarray
        Mean expression per gene on the projection grid
        (AP x DV x ML x genes, 132 x 80 x 114 x n). NaN where no experiment
        has data.
    genes : list of str
        Gene of each slice along the last axis.
    experiments : list of dict
        The experiments that were actually loaded.
    """
    genes = list(dict.fromkeys(e['gene'] for e in experiments))
    sums = np.zeros((*PROJECTION_GRID_SIZE, len(genes)))
    counts = np.zeros_like(sums)
    loaded = []

    print(f'Loading {len(experiments)} ISH experiments...')
    for exp in experiments:
        save_dir = os.path.join(save_location, 'expression', str(exp['id']))
        raw_path = os.path.join(save_dir, f'{metric}.raw')
        if reload and os.path.exists(raw_path):
            os.remove(raw_path)
        if not fetch_expression_images(exp['id'], save_dir, metric):
            continue
        grid = _read_expression_grid(raw_path)
        valid = np.isfinite(grid)
        g = genes.index(exp['gene'])
        sums[..., g] += np.where(valid, grid, 0)
        counts[..., g] += valid
        loaded.append(exp)

    data = np.full(sums.shape, np.nan)
    np.divide(sums, counts, out=data, where=counts > 0)

    keep = [g for g, gene in enumerate(genes) if any(e['gene'] == gene for e in loaded)]
    if len(keep) < len(genes):
        missing = [gene for g, gene in enumerate(genes) if g not in keep]
        print(f'Warning: no expression data could be loaded for {missing}')
    return data[..., keep], [genes[g] for g in keep], loaded


class Expression:
    """ISH gene expression volumes, one per gene, with plotting methods.

    Create one with :func:`load_expression`.

    Attributes
    ----------
    data : numpy.ndarray
        Mean expression per gene (AP x DV x ML x genes), on the same grid as
        :attr:`Projections.data`. NaN where there is no data.
    genes : list of str
        Gene of each volume along the last axis of *data*.
    experiments : list of dict
        ISH experiments averaged (``'id'``, ``'gene'``, ``'plane'``).
    metric : str
        ``'energy'``, ``'density'`` or ``'intensity'``.
    """

    def __init__(self, data, genes, experiments, metric, atlas_path,
                 atlas_type='allen', atlas_resolution=10, cache_path=None):
        self.data = data
        self.genes = list(genes)
        self.experiments = list(experiments)
        self.metric = metric
        self.atlas_path = atlas_path
        self.atlas_type = atlas_type
        self.atlas_resolution = atlas_resolution
        self.cache_path = cache_path

    @property
    def experiment_ids(self):
        return [e['id'] for e in self.experiments]

    def __repr__(self):
        return (f'<bsv.Expression: {", ".join(self.genes)}; '
                f'{len(self.experiments)} ISH experiments; metric={self.metric!r}>')

    def plot(self, target, slices=10, pixels=15, plane='coronal', smoothing=2,
             custom_slices=None, slice_averaging=0, normalize_by_gene=True):
        """Plot 2D expression slices through a target region, one row per gene.

        Takes the same arguments as :meth:`Projections.plot`, so the slices
        line up with a projection plot of the same region.

        Parameters
        ----------
        normalize_by_gene : bool, optional
            Scale each gene (row) to its own maximum (default), since
            expression levels are not comparable across ISH probes.

        Returns
        -------
        expr_array, expr_coords
            As returned by :func:`plot_connectivity`.
        """
        if not isinstance(target, str):
            arrays, coords = {}, {}
            for region in target:
                arrays[region], coords[region] = self.plot(
                    region, slices, pixels, plane, smoothing,
                    custom_slices, slice_averaging, normalize_by_gene)
            return arrays, coords

        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)   # all-NaN bins outside the data
            return plot_connectivity(
                self.data, self.atlas_path, target,
                number_of_chunks=slices, number_of_pixels=pixels, plane=plane,
                smoothing=smoothing, normalization_info=f'ISH {self.metric}',
                input_regions=self.genes, region_groups=list(range(1, len(self.genes) + 1)),
                normalize_by_group=normalize_by_gene,
                custom_slices=custom_slices, slice_averaging=slice_averaging,
                hemisphere_collapse='mean',
                atlas_type=self.atlas_type, atlas_resolution=self.atlas_resolution)


def load_expression(genes, plane=None, metric='energy', reload=False,
                    atlas=None, cache=None, atlas_type='allen', atlas_resolution=10):
    """Find ISH experiments for some genes and load their expression in one step.

    Parameters
    ----------
    genes : str or list of str
        Gene acronym(s), e.g. ``['Drd1', 'Drd2']``.
    plane : str, optional
        Only use ``'coronal'`` or ``'sagittal'`` ISH experiments (default: all).
    metric : str, optional
        ``'energy'`` (default), ``'density'`` or ``'intensity'``.
    reload : bool, optional
        Re-download even if cached.
    atlas, cache : str, optional
        Override the folders set with :func:`set_paths`.

    Returns
    -------
    Expression
    """
    if metric not in EXPRESSION_METRICS:
        raise ValueError(f'metric must be one of {EXPRESSION_METRICS}, got {metric!r}')
    atlas_path = resolve_atlas_path(atlas)
    cache_path = resolve_cache_path(cache)

    experiments = find_expression_experiments(genes, plane=plane)
    if not experiments:
        raise ValueError(f'No ISH experiments found for {_as_list(genes)}')
    data, loaded_genes, loaded = fetch_expression_data(experiments, cache_path, metric, reload)
    if not loaded:
        raise RuntimeError('No ISH expression data could be downloaded')
    return Expression(data, loaded_genes, loaded, metric, atlas_path,
                      atlas_type, atlas_resolution, cache_path)
