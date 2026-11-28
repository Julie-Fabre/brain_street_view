from .plot_connectivity import plot_connectivity


def plot_multi_region_injections(experiment_imgs, allen_atlas_path, input_regions,
                                 number_of_slices=10, number_of_pixels=15, plane='coronal',
                                 region_only=True, smoothing=2, color_limits='global', color=None,
                                 normalization_method='unknown', experiment_region_info=None,
                                 atlas_type='allen', atlas_resolution=10):
    """Plot injection sites for each input region separately.

    Calls :func:`plot_connectivity` once per region in *input_regions*.

    Parameters
    ----------
    experiment_imgs : numpy.ndarray
        Projection density array from :func:`fetch_connectivity_data`.
    allen_atlas_path : str
        Path to the Allen CCF atlas directory.
    input_regions : list of str
        Source region acronyms.
    number_of_slices : int
        Number of slices per region.
    number_of_pixels : int
        Number of 2D histogram bins per axis for each slice. The physical bin
        size adapts to the spatial extent of the region (bin_size ≈
        region_extent_voxels / number_of_pixels × atlas_resolution µm).
    plane : str
        ``'coronal'`` or ``'sagittal'``.
    region_only : bool
        Mask to each region boundary.
    smoothing : float
        Gaussian smoothing sigma in pixels.
    color_limits : str or list
        Colour scale specification.
    color : list or None
        RGB colour(s).
    normalization_method : str
        Normalization label.
    experiment_region_info : dict, optional
        Per-experiment metadata.
    atlas_type : str, optional
        Atlas type (default ``'allen'``).
    atlas_resolution : int, optional
        Atlas resolution in micrometres (10 or 20).
    """
    for region in input_regions:
        print(f'Processing injection region: {region}')
        plot_connectivity(experiment_imgs, allen_atlas_path, region,
                          number_of_slices, number_of_pixels, plane,
                          region_only, smoothing, color_limits, color,
                          normalization_method,
                          atlas_type=atlas_type, atlas_resolution=atlas_resolution)
