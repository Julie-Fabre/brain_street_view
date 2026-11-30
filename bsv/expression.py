"""Gene expression from the Allen Mouse Brain Atlas in situ hybridization (ISH) data.

    >>> import bsv
    >>> bsv.set_paths(atlas='/path/to/allenCCF', cache='/path/to/cache')
    >>> expr = bsv.load_expression(['Drd1', 'Drd2'])
    >>> expr.plot('CP')          # one row per gene, same slices as proj.plot('CP')

The Allen Institute provides, for each ISH experiment (Lein et al., Nature,
2007), a 3D grid of expression with 200 um voxels. These grids are in the same
reference frame as the 100 um projection grids. They are put on the projection
grid here (each voxel repeated, no interpolation), so ``expr.data`` has the same
shape and orientation as ``proj.data`` and the two can be compared voxel by
voxel.

One thing to keep in mind: the ISH data are not registered to CCFv3, the atlas
the projection data use. They share its coordinate frame, but were aligned to
the earlier 2011 Allen Reference Atlas. Expression plots therefore take their
region outlines from the 2011 atlas by default
(``load_expression(..., outlines='2011')``), so that outlines match the data.
Between the two atlases there is no overall shift, but region borders differ by
100-300 um, and by more where regions were redrawn in CCFv3 (primary motor and
somatosensory cortex, for example).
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
# atlas (type, resolution in um) the region outlines of expression plots come from
ATLAS_FOR_OUTLINES = {'2011': ('allen2011', 25), 'ccfv3': ('allen', 10)}


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    return list(value)


def find_expression_experiments(genes, plane=None):
    """Find the ISH experiments available for one or more genes.

    Parameters
    ----------
    genes : str or list of str
        Gene symbol(s), e.g. ``['Drd1', 'Drd2']``. Write them as on
        mouse.brain-map.org; capitalisation matters.
    plane : str, optional
        ``'coronal'`` or ``'sagittal'`` to keep only experiments cut in that
        plane. Default: both. Sagittal experiments exist for about 20000
        genes and cover one hemisphere; coronal ones cover both hemispheres
        but exist for only about 4000 genes.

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
    # Expression voxel i is centred on 200*i um (it spans 200*i +/- 100 um), so
    # it maps to 100 um voxels 2i-1 and 2i: drop the first upsampled voxel.
    # Checked against CCFv3 two ways (the Allen 200 um grid annotation, and how
    # well CCFv3 regions explain expression in 73 coronal experiments): without
    # this, expression sits ~100 um too ventral and too far right.
    n_ap, n_dv, n_ml = PROJECTION_GRID_SIZE
    return grid[1:n_ap + 1, 1:n_dv + 1, 1:n_ml + 1]


def fetch_expression_data(experiments, save_location, metric='energy', reload=False):
    """Download ISH expression grids and average them per gene.

    Parameters
    ----------
    experiments : list of dict
        As returned by :func:`find_expression_experiments`.
    save_location : str
        Cache directory; grids go to ``<save_location>/expression/<id>/``.
    metric : str
        Which Allen measure of expression to load. ``'energy'`` (default,
        and the one Allen recommends) combines how many pixels express the
        gene and how strongly; ``'density'`` is the fraction of pixels that
        express it; ``'intensity'`` is how strongly those pixels are
        labelled, on average.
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
    """The expression of one or more genes, with methods to plot it.

    You get one from :func:`load_expression`.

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
        """Plot expression on slices through a target region, one row per gene.

        Takes the same arguments as :meth:`Projections.plot`, so the slices
        line up with a projection plot of the same region.

        Parameters
        ----------
        normalize_by_gene : bool, optional
            Scale each gene (row) to its own maximum (default). Expression
            levels cannot be compared between genes, because each probe
            labels with a different efficiency.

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

    def plot_slices(self, regions, slices=8, smoothing=0, normalize_by_gene=True, margin=None):
        """Plot whole coronal slices of the expression grid, with regions outlined.

        Unlike :meth:`plot`, nothing is masked: you see everything around the
        regions too. The slices run from the front of the most anterior
        region to the back of the most posterior one. For example
        ``bsv.load_expression('Th').plot_slices(['SNc', 'VTA'], margin=1000)``
        shows the midbrain dopamine nuclei.

        Parameters
        ----------
        regions : str or list of str
            Region acronym(s) to span and outline, e.g. ``['CP', 'SNc']``.
        slices : int
            Number of evenly spaced coronal slices.
        smoothing : float
            Gaussian smoothing sigma in 100 um voxels (0 for none, the default).
        normalize_by_gene : bool
            Scale each gene (row) to its own maximum (default).
        margin : float, optional
            Zoom in on the regions, keeping this margin (um) around them.
            Default: show the whole hemisphere.

        Returns
        -------
        expr_array : numpy.ndarray
            Expression in each slice, hemispheres averaged
            (DV x ML x genes x slices, 100 um voxels, NaN outside the brain).
        slice_ap : numpy.ndarray
            AP position of each slice, in um.
        """
        import matplotlib.pyplot as plt
        from scipy.ndimage import gaussian_filter
        from .atlas_utils import load_atlas, find_structure_indices, get_structure_color

        regions = _as_list(regions)
        av, st = load_atlas(self.atlas_path, self.atlas_type, self.atlas_resolution)
        per_grid = int(round(100 / self.atlas_resolution))   # atlas voxels per 100 um voxel
        half_ml = av.shape[2] // 2
        n_dv, n_half = self.data.shape[1], self.data.shape[2] // 2

        region_idx, region_color, ap_extent = [], [], []
        coarse = av[::per_grid, ::per_grid, :half_ml:per_grid]
        for region in regions:
            idx = find_structure_indices(st, region)
            if not idx:
                raise ValueError(f'No atlas structure found for region {region!r}')
            in_region = np.isin(coarse, idx)
            ap = np.where(in_region.any(axis=(1, 2)))[0]
            if ap.size == 0:
                raise ValueError(f'Region {region!r} has no voxels in the atlas')
            region_idx.append(idx)
            region_color.append(get_structure_color(st, idx[0]))
            ap_extent.append((ap.min(), ap.max()))
            dv, ml = np.where(in_region.any(axis=0))
            box = (dv.min(), dv.max() + 1, ml.min(), ml.max() + 1)   # 100 um voxels
            bounds = box if len(region_idx) == 1 else (
                min(bounds[0], box[0]), max(bounds[1], box[1]), min(bounds[2], box[2]), max(bounds[3], box[3]))
        # regions that share (nearly) the same atlas colour get distinct ones
        if any(np.abs(a - b).max() < 0.15 for i, a in enumerate(region_color) for b in region_color[i + 1:]):
            palette = [(0.84, 0.15, 0.16), (0.12, 0.47, 0.71), (0.17, 0.63, 0.17), (1.0, 0.5, 0.05)]
            region_color = [palette[k % len(palette)] for k in range(len(regions))]
        edges = np.linspace(min(e[0] for e in ap_extent), max(e[1] for e in ap_extent) + 1, slices + 1)
        slice_grid = np.clip(np.floor((edges[:-1] + edges[1:]) / 2 + 0.5).astype(int), 0, self.data.shape[0] - 1)

        # hemisphere-averaged expression, left hemisphere
        left, right = self.data[:, :, :n_half], self.data[:, :, ::-1][:, :, :n_half]
        n_valid = np.isfinite(left).astype(int) + np.isfinite(right)
        both = np.full(left.shape, np.nan)
        np.divide(np.nan_to_num(left) + np.nan_to_num(right), n_valid, out=both, where=n_valid > 0)

        n_genes = len(self.genes)
        expr_array = np.full((n_dv, n_half, n_genes, slices), np.nan)
        atlas_slices = []
        for i_slice, ap in enumerate(slice_grid):
            atlas_slice = np.asarray(av[min(ap * per_grid + per_grid // 2, av.shape[0] - 1), :, :half_ml])
            atlas_slices.append(atlas_slice)
            in_brain = atlas_slice[per_grid // 2::per_grid, per_grid // 2::per_grid][:n_dv, :n_half] > 1
            for g in range(n_genes):
                plane = both[ap, :, :, g].copy()
                if smoothing and smoothing > 0:
                    plane = gaussian_filter(np.nan_to_num(plane), sigma=smoothing)
                plane[~in_brain] = np.nan
                expr_array[:in_brain.shape[0], :in_brain.shape[1], g, i_slice] = plane
        if normalize_by_gene:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                gene_max = np.nanmax(expr_array, axis=(0, 1, 3), keepdims=True)
            expr_array = expr_array / np.where(gene_max > 0, gene_max, 1)
        vmax = np.nanmax(expr_array) if np.isfinite(expr_array).any() else 1

        fig, axes = plt.subplots(n_genes, slices, figsize=(2.4 * slices, 2.6 * n_genes), squeeze=False)
        fig.patch.set_facecolor('white')
        extent = [0, n_half * per_grid, n_dv * per_grid, 0]
        if margin is None:
            x_lim, y_lim = (0, extent[1]), (extent[2], 0)
        else:
            pad = margin / self.atlas_resolution
            x_lim = (max(bounds[2] * per_grid - pad, 0), min(bounds[3] * per_grid + pad, extent[1]))
            y_lim = (min(bounds[1] * per_grid + pad, extent[2]), max(bounds[0] * per_grid - pad, 0))
        for i_slice, atlas_slice in enumerate(atlas_slices):
            for g in range(n_genes):
                ax = axes[g, i_slice]
                image = expr_array[:, :, g, i_slice]
                ax.imshow(image, cmap='gray_r', vmin=0, vmax=vmax,
                          extent=extent, aspect='equal', interpolation='nearest')
                ax.contour(atlas_slice > 1, levels=[0.5], colors=[(0.6, 0.6, 0.6)], linewidths=1)
                for idx, color in zip(region_idx, region_color):
                    mask = np.isin(atlas_slice, idx)
                    if mask.any():
                        ax.contour(mask, levels=[0.5], colors=[color], linewidths=2)
                ax.set_xlim(x_lim)
                ax.set_ylim(y_lim)
                ax.axis('off')
                if g == 0:
                    prefix = 'ARA level (cor.): ' if i_slice == 0 else ''
                    ax.set_title(f'{prefix}{slice_grid[i_slice]}', fontsize=14)
                if i_slice == 0:
                    ax.text(-0.05, 0.5, self.genes[g], transform=ax.transAxes, fontweight='bold',
                            fontsize=16, ha='right', va='center', rotation=90)
        for k, (region, color) in enumerate(zip(regions, region_color)):
            fig.text(0.99, 0.02 + 0.045 * (len(regions) - 1 - k), region, color=color,
                     fontweight='bold', fontsize=14, ha='right', va='bottom')
        bar = 1000 / self.atlas_resolution
        if x_lim[1] - x_lim[0] < 3 * bar:
            bar, bar_label = bar / 2, '0.5 mm'
        else:
            bar_label = '1 mm'
        x0 = x_lim[0] + (x_lim[1] - x_lim[0]) * 0.05
        y0 = y_lim[1] + (y_lim[0] - y_lim[1]) * 0.97
        axes[-1, 0].plot([x0, x0 + bar], [y0, y0], color='black', linewidth=2.5)
        axes[-1, 0].text(x0 + bar / 2, y_lim[1] + (y_lim[0] - y_lim[1]) * 0.95, bar_label,
                         ha='center', va='bottom', fontsize=11)
        plt.tight_layout()
        plt.show(block=False)
        return expr_array, slice_grid * 100.0

    def plot_sections(self, regions, slices=6, margin=500, resolution=4, view='ish', align=True):
        """Show the ISH tissue sections through one or more regions.

        The expression grid (:attr:`data`, :meth:`plot`, :meth:`plot_slices`)
        is coarse: 200 um voxels. This shows the tissue sections it was
        computed from, where you can see individual cells. They were imaged at
        about 1 um per pixel, one section every 200 um. The regions are
        outlined on each section. One experiment is shown per gene, a coronal
        one when there is one.

        Parameters
        ----------
        regions : str or list of str
            Region acronym(s) to show and outline, e.g. ``'DG'``.
        slices : int
            Maximum number of sections, evenly spread over those crossing the regions.
        margin : float
            Tissue shown around the regions, in um.
        resolution : float
            Target pixel size in um. Images are available at about 1, 2, 4,
            8, ... um per pixel; the closest is used.
        view : str
            ``'ish'`` (default) for the stained tissue, or ``'expression'``
            for the Allen expression mask (detected expression, colour-coded).
        align : bool
            Line the outlines up with the tissue before drawing them
            (default). The Allen Institute's own alignment is typically
            100-200 um off, and sometimes much more. This corrects it by
            matching the tissue to the atlas, first for the whole series of
            sections in 3D, then for each section; see
            :func:`bsv.expression_sections.align_section`. Expect outlines
            accurate to roughly 50-100 um afterwards, not to the cell.

            This needs the optional package ``itk-elastix``. Without it you
            get a warning and the Allen alignment is used, as with
            ``align=False``. The atlas volume it matches against is
            downloaded to the atlas folder the first time (136 MB).

        Returns
        -------
        list of list of dict
            One list per gene, one dict per section shown: ``'image'`` (RGB
            array), ``'image_id'``, ``'section_number'``, ``'experiment_id'``,
            ``'gene'``, ``'ap_um'``, ``'um_per_pixel'``, ``'left'``, ``'top'``
            (position of the image in the full-resolution section, in pixels).
        """
        from .expression_sections import plot_expression_sections
        return plot_expression_sections(self, regions, slices, margin, resolution, view, align)


    def plot_interactive(self, regions=None, resolution=16, view='signal', align=True, boundaries=True,
                         static_ap=None, save_path=None, save_gif=None, gif_step=1, gif_fps=4, gif_width=900,
                         warp=True):
        """Scroll through the brain and see where each gene is expressed.

        Opens a slider in Jupyter that takes you from the front of the brain
        to the back, one ISH tissue section at a time (sections are 200 um
        apart). Each gene comes from one experiment, a coronal one when there
        is one. The slider follows the sections of the first gene; the other
        genes show their nearest section. Every section is reshaped to fit
        the atlas, so sections and genes line up and the view stays still as
        you scroll.

        This is for browsing rather than measuring: where the fit to the
        atlas is off, the signal is off by the same amount.

        Parameters
        ----------
        regions : str or list of str, optional
            Region acronym(s) to mark: shaded in grey and outlined in the
            ``'signal'`` view, outlined in colour in the other views.
        resolution : float
            Target pixel size in um (16 by default: a whole section is then
            about 700 pixels wide).
        view : str
            ``'signal'`` (default): the expression detected by the Allen
            Institute in each section, drawn in one colour per gene on the
            atlas drawing, all genes in one panel (the atlas is drawn on the
            plane of the first gene's section). ``'ish'``: the stained tissue
            itself, one panel per gene, with the atlas drawn on it.
            ``'expression'``: the Allen expression mask, one panel per gene.
        align : bool
            Line the sections up with the atlas first, as in
            :meth:`plot_sections`. This needs the optional package
            ``itk-elastix``. A section takes a few seconds the first time
            you see it, and is cached after that.
        boundaries : bool
            Draw the boundaries of all atlas structures as thin lines.
        warp : bool
            Reshape every section to fit the atlas (default), so that all
            sections and genes line up and the view does not jump from one
            section to the next. ``False`` shows each section as it was
            imaged, with the atlas drawn on it (``'ish'`` and
            ``'expression'`` views only).
        static_ap : float, optional
            Instead of the slider, draw the single section nearest this ARA
            level (100 um units), and save it to *save_path* if given.
        save_gif : str, optional
            Instead of the slider, save an animation through all sections
            (every *gif_step*-th one, at *gif_fps* frames per second,
            *gif_width* pixels wide).
        """
        from .expression_sections import plot_expression_interactive
        return plot_expression_interactive(self, regions, resolution, view, align, boundaries,
                                           static_ap, save_path, save_gif, gif_step, gif_fps, gif_width, warp)

def load_expression(genes, plane=None, metric='energy', reload=False,
                    atlas=None, cache=None, outlines='2011'):
    """Load the expression of one or more genes.

    Finds the ISH experiments for each gene, downloads their expression grids
    (once; they are cached), and averages them per gene.

    Parameters
    ----------
    genes : str or list of str
        Gene symbol(s), e.g. ``['Drd1', 'Drd2']``, written as on
        mouse.brain-map.org.
    plane : str, optional
        Only use ``'coronal'`` or ``'sagittal'`` ISH experiments (default: all).
    metric : str, optional
        ``'energy'`` (default), ``'density'`` or ``'intensity'``.
    reload : bool, optional
        Re-download even if cached.
    atlas, cache : str, optional
        Override the folders set with :func:`set_paths`.
    outlines : str, optional
        Which atlas to take region outlines from. ``'2011'`` (default) is the
        2011 Allen Reference Atlas, the one the ISH data were aligned to, so
        the outlines match the expression. It is downloaded to the atlas
        folder the first time (5 MB). ``'ccfv3'`` uses the same outlines as
        the projection plots instead; region borders then sit 100-300 um
        from where the expression data put them.

    Returns
    -------
    Expression
    """
    if outlines not in ATLAS_FOR_OUTLINES:
        raise ValueError(f'outlines must be one of {tuple(ATLAS_FOR_OUTLINES)}, got {outlines!r}')
    atlas_type, atlas_resolution = ATLAS_FOR_OUTLINES[outlines]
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
