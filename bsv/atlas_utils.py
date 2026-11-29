import numpy as np
import pandas as pd
import os
import urllib.request

# Auto-download URLs for atlas files.
# The annotation volume (~2.4 GB) is hosted on figshare:
#   https://figshare.com/articles/dataset/Modified_Allen_CCF_2017_for_cortex-lab_allenCCF/25365829
# The structure tree CSV is the small lookup table from cortex-lab/allenCCF.
# These are downloaded automatically the first time load_atlas() is called if the
# files are not already present at allen_atlas_path.
_AUTO_DOWNLOAD_URLS = {
    'annotation_volume_10um_by_index.npy': 'https://ndownloader.figshare.com/files/44925493',
    'structure_tree_safe_2017.csv': (
        'https://raw.githubusercontent.com/cortex-lab/allenCCF/master/structure_tree_safe_2017.csv'
    ),
}


# The 2011 (Nissl-based) Allen Reference Atlas annotation, which the Allen ISH
# gene expression data are registered to. Same coordinate frame as CCFv3.
_ALLEN_2011_URL = ('https://download.alleninstitute.org/informatics-archive/current-release/'
                   'mouse_ccf/annotation/mouse_2011/annotation_{resolution}.nrrd')
ALLEN_2011_RESOLUTIONS = (25, 50, 100)


def _read_nrrd(path):
    """Read a (raw or gzip-encoded) NRRD volume, as distributed by the Allen Institute."""
    import gzip
    with open(path, 'rb') as f:
        content = f.read()
    header, data = content.split(b'\n\n', 1)
    fields = dict(line.split(': ', 1) for line in header.decode('ascii', 'replace').split('\n')
                  if ': ' in line)
    dtype = {'unsigned int': '<u4', 'uint32': '<u4', 'uint32_t': '<u4', 'unsigned short': '<u2',
             'uint16': '<u2', 'uint16_t': '<u2', 'unsigned char': 'u1', 'uint8': 'u1',
             'float': '<f4'}[fields['type']]
    if fields['encoding'] in ('gzip', 'gz'):
        data = gzip.decompress(data)
    sizes = [int(n) for n in fields['sizes'].split()]
    return np.frombuffer(data, dtype=dtype).reshape(sizes, order='F')


def annotation_ids_to_index(annotation, st):
    """Convert a volume of Allen structure ids to 1-based structure tree row numbers.

    This is the ``by_index`` convention of the atlas volumes used here. Ids
    missing from the tree (including 0, outside the brain) map to 1 (root).
    """
    ids = st['id'].values.astype(np.int64)
    order = np.argsort(ids)
    pos = np.clip(np.searchsorted(ids[order], annotation), 0, len(ids) - 1)
    index = np.where(ids[order][pos] == annotation, order[pos] + 1, 1)
    return index.astype(np.uint16)


def ensure_allen_2011_atlas(allen_atlas_path, atlas_resolution=25):
    """Make sure the 2011 Allen Reference Atlas files are in *allen_atlas_path*.

    Downloads the annotation from the Allen Institute on first use (5 MB at
    25 um) and saves it in the format the plotting functions read
    (``allen2011_annotation_<res>um.npy``, indexing ``structure_tree_safe_2017.csv``).
    """
    if atlas_resolution not in ALLEN_2011_RESOLUTIONS:
        raise ValueError(f'The 2011 Allen atlas is available at {ALLEN_2011_RESOLUTIONS} um, '
                         f'got {atlas_resolution}')
    allen_atlas_path = str(allen_atlas_path)
    os.makedirs(allen_atlas_path, exist_ok=True)
    annotation_file, structure_file = get_atlas_files('allen2011', atlas_resolution)
    annotation_path = os.path.join(allen_atlas_path, annotation_file)
    # structure ids are shared with the CCFv3 structure tree
    ccf_tree = os.path.join(allen_atlas_path, structure_file)
    if not os.path.exists(ccf_tree):
        _download_file(_AUTO_DOWNLOAD_URLS[structure_file], ccf_tree, structure_file)
    if os.path.exists(annotation_path):
        return
    st = load_structure_tree(ccf_tree)

    nrrd_path = os.path.join(allen_atlas_path, f'allen2011_annotation_{atlas_resolution}.nrrd')
    _download_file(_ALLEN_2011_URL.format(resolution=atlas_resolution), nrrd_path,
                   f'2011 Allen Reference Atlas annotation ({atlas_resolution} um)')
    try:
        np.save(annotation_path, annotation_ids_to_index(_read_nrrd(nrrd_path), st))
    finally:
        os.remove(nrrd_path)


_ALLEN_NISSL_URL = ('https://download.alleninstitute.org/informatics-archive/current-release/'
                    'mouse_ccf/ara_nissl/ara_nissl_{resolution}.nrrd')


def load_allen_nissl(allen_atlas_path, resolution=25):
    """Load the Nissl volume of the 2011 Allen Reference Atlas (AP x DV x ML).

    This is the volume the Allen ISH data were registered to. It is downloaded
    from the Allen Institute on first use (136 MB at 25 um) and kept in
    *allen_atlas_path* as ``allen2011_nissl_<res>um.npy`` (8-bit).
    """
    if resolution not in ALLEN_2011_RESOLUTIONS:
        raise ValueError(f'The Nissl volume is available at {ALLEN_2011_RESOLUTIONS} um, got {resolution}')
    allen_atlas_path = str(allen_atlas_path)
    os.makedirs(allen_atlas_path, exist_ok=True)
    path = os.path.join(allen_atlas_path, f'allen2011_nissl_{resolution}um.npy')
    if not os.path.exists(path):
        nrrd_path = os.path.join(allen_atlas_path, f'allen2011_nissl_{resolution}.nrrd')
        _download_file(_ALLEN_NISSL_URL.format(resolution=resolution), nrrd_path,
                       f'2011 Allen Reference Atlas Nissl volume ({resolution} um)')
        try:
            volume = _read_nrrd(nrrd_path).astype(np.float32)
            top = np.percentile(volume[::4, ::4, ::4], 99.9)
            np.save(path, np.clip(volume / top * 255, 0, 255).astype(np.uint8))
        finally:
            os.remove(nrrd_path)
    return np.load(path, mmap_mode='r')


def _download_file(url, dest_path, filename):
    """Download a file with a simple progress indicator."""
    print(f"Downloading {filename} ...")

    def _progress(block_num, block_size, total_size):
        if total_size > 0:
            downloaded = min(block_num * block_size, total_size)
            pct = downloaded * 100 // total_size
            mb_done = downloaded / 1e6
            mb_total = total_size / 1e6
            print(f"\r  {pct:3d}%  {mb_done:.0f} / {mb_total:.0f} MB", end='', flush=True)

    urllib.request.urlretrieve(url, dest_path, _progress)
    print(f"\r  Done. Saved to {dest_path}          ")


def get_atlas_files(atlas_type='allen', atlas_resolution=10):
    """Return annotation volume and structure tree filenames for an atlas.

    Parameters
    ----------
    atlas_type : str, optional
        ``'allen'`` or a custom atlas name.
    atlas_resolution : int, optional
        Resolution in micrometres (10 or 20 for Allen).

    Returns
    -------
    tuple of str
        ``(annotation_filename, structure_tree_filename)``.
    """
    if atlas_type.lower() == 'allen':
        if atlas_resolution == 10:
            return 'annotation_volume_10um_by_index.npy', 'structure_tree_safe_2017.csv'
        elif atlas_resolution == 20:
            return 'annotation_volume_v2_20um_by_index.npy', 'UnifiedAtlas_Label_ontology_v2.csv'
        else:
            raise ValueError(f'Unsupported Allen atlas resolution: {atlas_resolution}. Supported: 10, 20 um.')
    elif atlas_type.lower() == 'allen2011':
        # 2011 Allen Reference Atlas: same structure ids as the CCFv3 tree
        return f'allen2011_annotation_{atlas_resolution}um.npy', 'structure_tree_safe_2017.csv'
    else:
        return f'{atlas_type}_annotation_{atlas_resolution}um.npy', f'{atlas_type}_structure_tree.csv'


def load_atlas(allen_atlas_path, atlas_type='allen', atlas_resolution=10):
    """Load the annotation volume and structure tree for an atlas.

    Parameters
    ----------
    allen_atlas_path : str
        Path to the atlas directory.
    atlas_type : str, optional
        ``'allen'`` or a custom atlas name.
    atlas_resolution : int, optional
        Resolution in micrometres (10 or 20 for Allen).

    Returns
    -------
    av : numpy.ndarray
        Annotation volume (AP x DV x ML).
    st : pandas.DataFrame
        Structure tree.
    """
    annotation_file, structure_file = get_atlas_files(atlas_type, atlas_resolution)
    allen_atlas_path = str(allen_atlas_path)
    os.makedirs(allen_atlas_path, exist_ok=True)
    if atlas_type.lower() == 'allen2011':
        ensure_allen_2011_atlas(allen_atlas_path, atlas_resolution)

    for filename in (annotation_file, structure_file):
        filepath = os.path.join(allen_atlas_path, filename)
        if not os.path.exists(filepath):
            if filename in _AUTO_DOWNLOAD_URLS:
                _download_file(_AUTO_DOWNLOAD_URLS[filename], filepath, filename)
            else:
                raise FileNotFoundError(
                    f"Atlas file not found and no auto-download URL is configured: {filepath}\n"
                    "Please download it manually and place it in: {allen_atlas_path}"
                )

    av = np.load(os.path.join(allen_atlas_path, annotation_file))
    st = load_structure_tree(os.path.join(allen_atlas_path, structure_file))
    return av, st


def load_structure_tree(filepath):
    """Load a structure tree CSV as a DataFrame.

    Parameters
    ----------
    filepath : str
        Path to the CSV file.

    Returns
    -------
    pandas.DataFrame
    """
    return pd.read_csv(filepath)


def find_structure_indices(st, region_name):
    """Find structure indices matching a region name (prefix match like MATLAB version).
    Returns 1-based indices matching the annotation volume 'by_index' convention."""
    matches = st.index[st['acronym'].str.contains(region_name, na=False)].tolist()
    # Filter for exact prefix match, return 1-based (MATLAB find() convention)
    keep = []
    for idx in matches:
        acronym = st.loc[idx, 'acronym']
        if acronym[:len(region_name)] == region_name:
            keep.append(idx + 1)  # 1-based for annotation volume
    return keep


def get_structure_color(st, structure_idx):
    """Get RGB color [0-1] from hex triplet in structure tree.
    structure_idx is 1-based (from find_structure_indices), convert to 0-based for pandas."""
    hex_str = str(st.loc[structure_idx - 1, 'color_hex_triplet']).strip()
    # Pad to 6 chars if needed
    hex_str = hex_str.zfill(6)
    r = int(hex_str[0:2], 16) / 255.0
    g = int(hex_str[2:4], 16) / 255.0
    b = int(hex_str[4:6], 16) / 255.0
    return np.array([r, g, b])


def normalize_plane(plane):
    """Validate a plane name and return ``'coronal'`` or ``'sagittal'``.

    The historical misspelling ``'sagital'`` is accepted. Anything else raises
    instead of silently being treated as sagittal.
    """
    name = str(plane).lower()
    if name == 'sagital':
        name = 'sagittal'
    if name not in ('coronal', 'sagittal'):
        raise ValueError(f"plane must be 'coronal' or 'sagittal', got {plane!r}")
    return name


def load_projection_info():
    """Load allenAtlasProjection_info.csv from docs/ relative to this package.
    Normalizes column names from hyphens to underscores (MATLAB VariableNamingRule='modify')."""
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    parent_dir = os.path.dirname(pkg_dir)
    csv_path = os.path.join(parent_dir, 'docs', 'allenAtlasProjection_info.csv')
    df = pd.read_csv(csv_path)
    df.columns = [c.replace('-', '_') for c in df.columns]
    return df
