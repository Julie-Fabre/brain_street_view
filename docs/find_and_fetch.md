# Find and fetch connectivity data

Query the Allen API for anterograde tracing experiments, then download and cache the projection density maps.

**Python:**
```python
import bsv

bsv.set_paths(atlas='/path/to/allenCCF',  # atlas files auto-downloaded here on first use
              cache='/path/to/cache')     # local directory for caching downloaded data

# Find experiments with injections in visual cortex and load their projection data
proj = bsv.load(
    source=['VISp', 'VISl', 'VISal', 'VISam'],  # list of injection region acronyms to search for
    mouse_line='',                    # '' = all lines, '0' = wild-type only
    primary_injection=True,           # only primary injection sites
    normalization='injectionVolume',  # 'none' or 'injectionVolume' (divide by injection volume)
    subtract_other_hemisphere=False)  # subtract contralateral hemisphere signal

proj.data               # ndarray (AP x DV x ML x groups): averaged projection fluorescence volumes
proj.injection_summary  # dict of lists: injection metadata per experiment (coordinates, volumes, etc.)
proj.region_info        # dict: per-experiment region and group metadata
proj.experiment_ids     # the experiments that were found
```

**MATLAB:**
```matlab
bsv.setPaths('Atlas', '/path/to/allenCCF', 'Cache', '/path/to/cache'); % remembered across sessions

proj = bsv.load({'VISp', 'VISl', 'VISal', 'VISam'}, ... % injection region acronyms
    'MouseLine', '', ...                  % '' = all lines, '0' = wild-type only
    'PrimaryInjection', true, ...         % only primary injection sites
    'Normalization', 'injectionVolume', ...% 'none' or 'injectionVolume'
    'SubtractOtherHemisphere', false);    % subtract contralateral hemisphere signal

proj.data              % AP x DV x ML x groups: averaged projection fluorescence volumes
proj.injectionSummary  % struct: injection metadata per experiment (coordinates, volumes, etc.)
proj.regionInfo        % struct: per-experiment region and group metadata
proj.experimentIDs     % the experiments that were found
```

Data is cached locally after the first download, so subsequent calls load from disk.
Pass `reload=True` (`'Reload', true`) to download again.

## Other ways to choose experiments

**Python:**
```python
# Every experiment from a region that projects to the target
proj = bsv.load(target='CP')

# Only the listed source regions, and only if they project to the target
proj = bsv.load(source=['VISam', 'ACA'], target='CP')

# An explicit list of experiment IDs
proj = bsv.load(experiment_ids=[100141219, 112423392])
```

{func}`bsv.fetch_upstream_regions` lists the regions that project to a target, if you
want to pick from them first. In MATLAB, pass `'ExperimentIDs', ids` to `bsv.load`.

## Grouping experiments by injection location

By default all experiments are averaged into a single projection volume. Setting
`group_by` instead splits them into groups by the coordinate of their
**injection site**, so you can see how projection topography varies with injection
location:

- `'AP'` — group by anterior–posterior coordinate
- `'ML'` — group by medial–lateral coordinate
- `'DV'` — group by dorsal–ventral coordinate
- `''` — no grouping (default; average everything together)

The continuous injection coordinate is split into `group_bins` equal-width levels
(default 5), and `proj.data` gains a `groups` axis (AP x DV x ML x **groups**).
`proj.plot` then renders each level as its own row of slices.

**Python:**
```python
proj = bsv.load(
    source=['VISp', 'VISl', 'VISal', 'VISam'],
    group_by='AP',   # 'AP', 'ML', 'DV', or '' for none
    group_bins=3)    # number of equal-width AP levels (rows)

proj.plot('CP')
```

**MATLAB:** pass `'GroupBy', 'AP'` (or `'ML'`/`'DV'`) to `bsv.load`. Note that the
MATLAB version groups by *exact* injection coordinate (one row per distinct value);
equal-width binning is currently Python-only.

To instead group by **source region** (e.g. pooling several visual areas into one
row), pass `groups` — a group number per source region — or `separate=True` for one
row per region; see {doc}`compare_regions`.

## Step by step

`bsv.load` runs two functions that you can also call yourself, for instance to
inspect the experiment list before downloading anything:

```python
experiment_ids = bsv.find_connectivity_experiments(['VISp', 'VISl'])

experiment_imgs, injection_summary, _, region_info = bsv.fetch_connectivity_data(
    experiment_ids, '/path/to/cache', allen_atlas_path='/path/to/allenCCF')
```

```matlab
experimentIDs = bsv.findConnectivityExperiments({'VISp', 'VISl'});

[experimentImgs, injectionSummary, ~, experimentRegionInfo] = bsv.fetchConnectivityData( ...
    experimentIDs, saveLocation, '', 'injectionVolume', false, '', allenAtlasPath);
```
