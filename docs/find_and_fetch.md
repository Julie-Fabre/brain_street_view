# Find and fetch connectivity data

`bsv.load` finds the tracing experiments you ask for in the Allen database, downloads their projection data, and keeps a copy on your disk.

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

Each experiment is downloaded once; later calls read it from your cache folder.
Pass `reload=True` (`'Reload', true`) to download it again.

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

If you want to see which regions project to a target before choosing,
{func}`bsv.fetch_upstream_regions` lists them. In MATLAB, pass
`'ExperimentIDs', ids` to `bsv.load` to use an explicit list.

## Grouping experiments by injection location

By default all experiments are averaged into one projection volume. With
`group_by` they are instead sorted by where the **injection** was, so you can see
how the projection changes with injection position:

- `'AP'`: front to back (anterior–posterior)
- `'ML'`: midline to side (medial–lateral)
- `'DV'`: top to bottom (dorsal–ventral)
- `''`: no grouping, average everything (the default)

The injection positions are divided into `group_bins` equal steps (5 by
default). `proj.data` then has one volume per step (AP x DV x ML x **groups**),
and `proj.plot` draws each one as its own row of slices.

**Python:**
```python
proj = bsv.load(
    source=['VISp', 'VISl', 'VISal', 'VISam'],
    group_by='AP',   # 'AP', 'ML', 'DV', or '' for none
    group_bins=3)    # number of equal-width AP levels (rows)

proj.plot('CP')
```

**MATLAB:** pass `'GroupBy', 'AP'` (or `'ML'`/`'DV'`) to `bsv.load`. One
difference: MATLAB makes one row per distinct injection coordinate, rather than
dividing them into equal steps. That is only available in Python for now.

To group by **source region** instead (for example, several visual areas in one
row), pass `groups`, with one group number per source region, or `separate=True`
for one row per region. See {doc}`compare_regions`.

## Step by step

`bsv.load` calls two functions in turn. You can call them yourself, for example
to look at the list of experiments before downloading anything:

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
