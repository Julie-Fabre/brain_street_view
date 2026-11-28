"""High-level interface: load projection data once, then plot from the result.

    >>> import bsv
    >>> bsv.set_paths(atlas='/path/to/allenCCF', cache='/path/to/cache')
    >>> proj = bsv.load(source=['VISp', 'VISl'])
    >>> proj.plot('CP')
    >>> proj.plot_3d('CP')
    >>> proj.threshold('CP', 90)
    >>> proj.plot_interactive('CP')   # slider through the brain, in Jupyter

The object returned by :func:`load` remembers the atlas, the normalization and
the source-region grouping, so none of these has to be passed again. The
lower-level functions (:func:`fetch_connectivity_data`,
:func:`plot_connectivity`, ...) remain available and unchanged.
"""
import numpy as np

from .config import resolve_atlas_path, resolve_cache_path
from .find_connectivity_experiments import find_connectivity_experiments
from .fetch_connectivity_data import fetch_connectivity_data
from .plot_connectivity import plot_connectivity
from .plot_connectivity_3d import plot_connectivity_3d
from .plot_injections_combined import plot_injections_combined
from .plot_upstream_projectome import plot_upstream_projectome
from .threshold_connectivity import threshold_connectivity


def _as_list(value):
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    return list(value)


class Projections:
    """Projection data for a set of experiments, with plotting methods.

    Create one with :func:`load`.

    Attributes
    ----------
    data : numpy.ndarray
        Averaged projection density (AP x DV x ML x groups).
    injection_summary : dict
        Injection metadata across experiments.
    individual : numpy.ndarray or None
        Per-experiment volumes (only when loaded with ``load_all=True``).
    region_info : dict
        Per-experiment region and group metadata.
    experiment_ids : list of int
    source : list of str
        Injection (source) region acronyms that were searched for.
    groups : list of int or None
        Group number of each source region; one plot row per group.
    normalization : str
        Normalization applied when the data were loaded.
    atlas_path, atlas_type, atlas_resolution
        Atlas used for plotting.
    cache_path : str
        Folder the experiments were cached in.
    """

    def __init__(self, data, injection_summary, individual, region_info,
                 experiment_ids, source, groups, normalization,
                 atlas_path, atlas_type='allen', atlas_resolution=10, cache_path=None):
        self.data = data
        self.injection_summary = injection_summary
        self.individual = individual
        self.region_info = region_info
        self.experiment_ids = list(experiment_ids)
        self.source = list(source)
        self.groups = list(groups) if groups is not None else None
        self.normalization = normalization
        self.atlas_path = atlas_path
        self.atlas_type = atlas_type
        self.atlas_resolution = atlas_resolution
        self.cache_path = cache_path

    # -- behave like the 4-tuple returned by fetch_connectivity_data ---------
    def _as_tuple(self):
        return (self.data, self.injection_summary, self.individual, self.region_info)

    def __iter__(self):
        return iter(self._as_tuple())

    def __getitem__(self, index):
        return self._as_tuple()[index]

    def __len__(self):
        return 4

    def __repr__(self):
        source = ', '.join(self.source) if self.source else 'custom experiment list'
        n_groups = self.data.shape[3] if self.data.ndim == 4 else 1
        return (f'<bsv.Projections: {len(self.experiment_ids)} experiments from {source}; '
                f'{n_groups} group(s); normalization={self.normalization!r}>')

    # -- helpers --------------------------------------------------------------
    def _atlas_kwargs(self):
        return dict(atlas_type=self.atlas_type, atlas_resolution=self.atlas_resolution)

    def _grouping(self):
        """Source regions / groups to label rows with (only when data are grouped)."""
        if self.groups is None:
            return None, None
        return self.source, self.groups

    # -- plots ----------------------------------------------------------------
    def plot(self, target, slices=10, pixels=15, plane='coronal', smoothing=2,
             custom_slices=None, slice_averaging=0, normalize_by_group=False):
        """Plot 2D projection density slices through a target region.

        Parameters
        ----------
        target : str or list of str
            Target region acronym (e.g. ``'CP'``). A list makes one figure per
            region and returns dictionaries keyed by region.
        slices : int
            Number of evenly spaced slices.
        pixels : int
            Number of bins per axis in each slice.
        plane : str
            ``'coronal'`` or ``'sagittal'``.
        smoothing : float
            Gaussian smoothing sigma in pixels (0 for none).
        custom_slices : list of int, optional
            Specific ARA slice levels instead of evenly spaced ones.
        slice_averaging : int, optional
            Number of adjacent slices averaged around each custom slice.
        normalize_by_group : bool, optional
            Scale each group (row) to its own maximum.

        Returns
        -------
        proj_array, proj_coords
            As returned by :func:`plot_connectivity`.
        """
        if not isinstance(target, str):
            arrays, coords = {}, {}
            for region in target:
                arrays[region], coords[region] = self.plot(
                    region, slices, pixels, plane, smoothing,
                    custom_slices, slice_averaging, normalize_by_group)
            return arrays, coords

        input_regions, region_groups = self._grouping()
        return plot_connectivity(
            self.data, self.atlas_path, target,
            number_of_chunks=slices, number_of_pixels=pixels, plane=plane,
            smoothing=smoothing, normalization_info=self.normalization,
            input_regions=input_regions, region_groups=region_groups,
            experiment_region_info=self.region_info,
            normalize_by_group=normalize_by_group,
            custom_slices=custom_slices, slice_averaging=slice_averaging,
            **self._atlas_kwargs())

    def plot_3d(self, target, animate=True):
        """Show the injection sites and a target region in 3D.

        See :func:`plot_connectivity_3d`.
        """
        return plot_connectivity_3d(self.injection_summary, self.atlas_path, target,
                                    animate=animate, **self._atlas_kwargs())

    def threshold(self, target, threshold, method='percentile', slices=10, pixels=15,
                  plane='coronal', smoothing=2, normalization='none'):
        """Threshold the projection density in a target region and plot it.

        Parameters
        ----------
        target : str
            Target region acronym.
        threshold : float
            Threshold value, interpreted according to *method*.
        method : str
            ``'percentile'`` (default; *threshold* in 0-100), ``'absolute'``,
            ``'zscore'`` or ``'relative'``.
        normalization : str
            Extra normalization before thresholding: ``'none'``, ``'region'``,
            ``'zscore'`` or ``'robust'``.

        Returns
        -------
        proj_array, proj_coords
            As returned by :func:`threshold_connectivity`.
        """
        return threshold_connectivity(
            self.data, self.atlas_path, target,
            number_of_chunks=slices, number_of_pixels=pixels, plane=plane,
            smoothing=smoothing, threshold=threshold, threshold_method=method,
            normalization_method=normalization,
            data_fetch_normalization=self.normalization,
            **self._atlas_kwargs())

    def plot_interactive(self, target, **kwargs):
        """Scroll through coronal slices of the projections into a target region.

        Each source region is drawn in its own colour, with its injection
        sites. Opens a slider widget in Jupyter; pass ``static_ap=...`` (and
        optionally ``save_path=...``) for a single static slice, or
        ``save_gif=...`` for an animation. Other keyword arguments are passed
        to :func:`plot_upstream_projectome`.
        """
        if not self.source:
            raise ValueError('The interactive viewer needs source regions; load with source=[...]')
        return plot_upstream_projectome(
            self.experiment_ids, self.source, target, self.cache_path, self.atlas_path,
            atlas_resolution=self.atlas_resolution, atlas_type=self.atlas_type, **kwargs)

    def plot_injections(self, regions=None, slices=10, pixels=15):
        """Plot the signal inside the injected regions (one row per region).

        Parameters
        ----------
        regions : list of str, optional
            Regions to show. Defaults to the source regions.
        """
        regions = _as_list(regions) or self.source
        if not regions:
            raise ValueError('No source regions known for these data; pass regions=[...]')
        data = self.data.mean(axis=3) if self.data.ndim == 4 else self.data
        return plot_injections_combined(
            data, self.atlas_path, regions,
            number_of_slices=slices, number_of_pixels=pixels,
            normalization_method=self.normalization,
            experiment_region_info=self.region_info, **self._atlas_kwargs())


def load(source=None, target=None, experiment_ids=None, groups=None, separate=False,
         group_by='', group_bins=5, normalization='injectionVolume',
         subtract_other_hemisphere=False, mouse_line='', primary_injection=True,
         load_all=False, reload=False, atlas=None, cache=None,
         atlas_type='allen', atlas_resolution=10):
    """Find experiments and load their projection data in one step.

    Parameters
    ----------
    source : str or list of str, optional
        Injection (source) region acronym(s), e.g. ``['VISp', 'VISl']``.
    target : str or list of str, optional
        Only keep experiments from regions that project to these target
        region(s). With no *source*, uses every upstream region.
    experiment_ids : list of int, optional
        Use exactly these experiments instead of searching.
    groups : list of int, optional
        Group number for each source region; each group becomes one plot row
        (e.g. ``[1, 1, 2]`` pools the first two regions).
    separate : bool, optional
        Shortcut for one group (row) per source region.
    group_by : str, optional
        Group by injection coordinate instead: ``'AP'``, ``'ML'`` or ``'DV'``,
        split into *group_bins* levels.
    normalization : str, optional
        ``'injectionVolume'`` (default) or ``'none'``.
    subtract_other_hemisphere : bool, optional
        Subtract the contralateral hemisphere signal.
    mouse_line : str, optional
        Restrict the search to one transgenic line (``''`` for all).
    primary_injection : bool, optional
        Only experiments where the region is the primary injection site.
    load_all : bool, optional
        Also keep per-experiment volumes in ``.individual``.
    reload : bool, optional
        Re-download even if cached.
    atlas, cache : str, optional
        Override the folders set with :func:`set_paths`.

    Returns
    -------
    Projections
    """
    source = _as_list(source)
    atlas_path = resolve_atlas_path(atlas)
    cache_path = resolve_cache_path(cache)

    if groups is not None and separate:
        raise ValueError('Pass either groups=... or separate=True, not both')
    if (groups is not None or separate) and not source:
        raise ValueError('Grouping by region needs source=[...]')
    if separate:
        groups = list(range(1, len(source) + 1))
    if groups is not None:
        groups = list(groups)
        if len(groups) != len(source):
            raise ValueError(f'groups has {len(groups)} entries but source has {len(source)}')
        if group_by:
            raise ValueError('Pass either region groups (groups/separate) or group_by, not both')

    if experiment_ids is None:
        if not source and target is None:
            raise ValueError('Pass source=..., target=... or experiment_ids=...')
        experiment_ids = find_connectivity_experiments(
            source, mouse_line=mouse_line, primary_injection=primary_injection,
            target_regions=target)
    experiment_ids = [int(i) for i in np.atleast_1d(experiment_ids)]
    if not experiment_ids:
        raise ValueError('No experiments found for this query')

    data, injection_summary, individual, region_info = fetch_connectivity_data(
        experiment_ids, cache_path, normalization_method=normalization,
        subtract_other_hemisphere=subtract_other_hemisphere,
        grouping_method=group_by, allen_atlas_path=atlas_path, load_all=load_all,
        input_regions=source if groups is not None else None, region_groups=groups,
        reload=reload, atlas_type=atlas_type, atlas_resolution=atlas_resolution,
        grouping_bins=group_bins)

    return Projections(data, injection_summary, individual, region_info,
                       experiment_ids, source, groups, normalization,
                       atlas_path, atlas_type, atlas_resolution, cache_path)
