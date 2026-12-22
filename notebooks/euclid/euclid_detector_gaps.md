---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.13
    jupytext_version: 1.19.4
kernelspec:
  display_name: python3
  language: python
  name: python3
authors:
  - name: Shoubaneh Hemmati
---

# Does Your Hα Line Fall in a NISP Detector Gap? Line Positions in Individual Euclid DR1 Exposures

## Overview

- Find the 1D spectrum of an object in each individual exposure in the Euclid DR1 combined-spectra files, read directly from IRSA's cloud copy.
- Tell, for each exposure, whether a line of a given wavelength falls on a detector, in the gap between two NISP detectors, or off the detector, and measure its distance to the nearest detector edge in pixels.
- Measure the gaps between the NISP detectors from the detector WCS, and apply all of this to five example Hα emitters, or to your own object.

## Introduction

The NISP focal plane is a 4 × 4 array of detectors, numbered `DET_ID = 11 … 44` (row, column), separated by gaps.
In slitless spectroscopy each source is dispersed into a trace roughly 500 pixels long. Depending on where the source lands in a given exposure,
its trace may lie on a single detector, run off the edge of its detector, or cross the gap between two detectors.
A line at a given wavelength can therefore be observed in some exposures and fall in a gap in others.
The combined spectrum hides this, but it matters when you interpret a weak or missing line.

The SIR pipeline knows exactly where each trace lies on the detectors, through its location tables, but these tables are not part of DR1.
There is also no public transformation from sky position and wavelength to detector pixels.
This notebook therefore uses an empirical method that needs only public DR1 products.

**Method.** Each DR1 combined-spectra file (`SIR_COMBINED_SPECTRA`) stores, for every object, the combined 1D spectrum and **the 1D spectrum extracted from each individual exposure**
(HDUs `<n>_DITH1D_<PTGID>_SIGNAL`), all on one wavelength grid (11900–19002 Å, 13.4 Å per bin).
The red-grism dispersion is ≈13.4 Å per pixel, so one bin ≈ one pixel along the dispersion.
The header of each exposure's spectrum gives the detector (`DET_ID`) and, if the trace spans two detectors, the second one (`DET_ID_2`),
together with the grism (`GWA_POS`: RGS000 or RGS180) and its tilt (`GWA_TILT`: 0 or ±4°)
([DPDD: SIR combined spectra](http://st-dm.pages.euclid-sgs.uk/data-product-doc/dmdr1/sirdpd/dpcards/sir_combinedspectra.html)).

Wavelengths where no pixel of that exposure contributes have `VAR = 0` and the `NOT_USE` bit (1) set in `MASK`. Detector edges show up as long runs of such bins:
- **Gap between two detectors** (traces with `DET_ID_2`): a no-data run whose length is the gap between the two detectors.
  We measure the gaps in section 4 from the detector WCS: ≈305 pixels (≈4100 Å) between detector rows 2 and 3,
  and ≈350–357 pixels (≈4700–4800 Å) between rows 1 and 2 and between rows 3 and 4.
- **Off detector** (any trace): a no-data run at the blue or red end of the spectrum that reaches well past the grism's bandpass.
  The trace runs off its detector there, either into a gap whose far side lies outside the bandpass or off the edge of the focal plane.

Shorter no-data runs elsewhere are masked pixels (bad pixels, cosmic rays, ...), not detector edges.

**Data used.** The Euclid DR1 SIR combined spectra and science frames, read from IRSA's cloud copy on AWS (`s3://nasa-irsa-euclid-dr1`);
the DR1 MER catalogue and SPE line catalogue, queried with IRSA's TAP service. Nothing needs to be downloaded in advance.

**Workflow.** The notebook has these sections:
1. Inputs: five example Hα emitters.
2. Look up the examples, and see where they fall on the NISP detectors in one exposure.
3. Read their per-exposure spectra.
4. Measure the detector gaps and find the detector edges in a spectrum.
5. Classify the line position in each exposure.
6. Plot the examples, with all of their exposures.
7. Check your own object.

**Runtime.** Two to three minutes, depending on the load on the IRSA servers. The time is spent in the catalogue queries in section 2 and in reading the spectra from the cloud.

## Imports

```{code-cell} ipython3
# Uncomment the next line to install dependencies if needed.
# %pip install numpy==2.4.6 pandas==3.0.3 matplotlib==3.10.9 s3fs==2026.4.0 astropy==7.2.0 astroquery==0.4.11
```

```{code-cell} ipython3
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import s3fs
from astropy.io import fits
from astropy.wcs import WCS
from astroquery.ipac.irsa import Irsa
from concurrent.futures import ThreadPoolExecutor

fs = s3fs.S3FileSystem(anon=True)   # anonymous access to the public IRSA bucket on AWS
```

## 1. Inputs

Five Hα emitters from one DR1 wide-survey tile (102028159) illustrate the different cases. They have a secure SPE redshift and a strong Hα line (S/N > 12),
and were chosen by eye so that the line is visible in the spectra. To look at a different object, go to section 7.

```{code-cell} ipython3
EXAMPLES = {  # MER object_id: what it illustrates
    -432264858417519146: 'H-alpha on a detector in every exposure',
    -433245544416513843: 'trace runs off its detector in one exposure',
    -432639167415754523: 'two detectors: line close to the gap',
    -432363382416243092: 'two detectors: line farther from the gap',
    -432457512416645747: 'line in the gap in one exposure',
}
HALF_WINDOW = 27.0         # half-width of the interval around the line to check [A] (compare LSF_SIG in each exposure's header)
OBSID_SHOW = '2735'        # the observation whose detector footprints are drawn in section 2
```

## 2. The examples and the detector footprints

Three small catalogue queries, each by object ID:
- `euclid.objectid_spectrafile_association_dr1` gives the combined-spectra file (`path`) and the HDU of each object's combined spectrum;
- the MER catalogue gives the coordinates;
- the SPE line catalogue gives the Hα line of the best redshift solution (`spe_rank = 0`): `spe_line_central_wl_gf` is its observed (vacuum) wavelength,
  and `spe_line_n_dith` is the number of exposures contributing to it.

```{code-cell} ipython3
id_list = ','.join(map(str, EXAMPLES))
files = Irsa.query_tap(f'''
    SELECT objectid AS object_id, path, hdu FROM euclid.objectid_spectrafile_association_dr1
    WHERE objectid IN ({id_list})''').to_table().to_pandas()
coords = Irsa.query_tap(f'''
    SELECT object_id, ra, dec FROM euclid_dr1_mer_catalogue_wide_survey
    WHERE object_id IN ({id_list})''').to_table().to_pandas()
lines = Irsa.query_tap(f'''
    SELECT object_id, spe_line_central_wl_gf, spe_line_snr_gf, spe_line_n_dith
    FROM euclid_dr1_spectro_line_features_spe_line_features_wide_survey
    WHERE spe_rank = 0 AND spe_line_name = 'Halpha' AND object_id IN ({id_list})''').to_table().to_pandas()
lines = lines.rename(columns={'spe_line_central_wl_gf': 'halpha_A'})

objects = files.merge(coords, on='object_id').merge(lines, on='object_id').set_index('object_id').loc[list(EXAMPLES)]
objects.insert(0, 'example', range(1, len(objects) + 1))
objects[['example', 'ra', 'dec', 'halpha_A', 'spe_line_snr_gf', 'spe_line_n_dith', 'hdu']]
```

### NISP detector footprints

Where do these objects fall on the detectors? The 2D science frames (`SIR_SCIENCE_FRAME`) have one extension per detector (`DET11.SCI` … `DET44.SCI`),
each with a standard RA/Dec WCS. Reading only the headers, we can draw the outline of every detector.

The observations that cover an object are listed in the primary header of its combined-spectra file (`OBSIDS`).
Each observation has four exposures, one per grism orientation: RGS000 and RGS180, each at a tilt of 0 or ±4°.
Here we read one exposure: observation `OBSID_SHOW`, **RGS000 at tilt 0**.

```{code-cell} ipython3
def primary_header(path):
    # Read only the primary header of a file on S3 (a few kB).
    # latin-1 accepts any byte: the blocks read may extend into binary data after the header, which we cut off at END
    raw = fs.cat_file('nasa-irsa-euclid-dr1/' + path.removeprefix('euclid/'), start=0, end=2880 * 4).decode('latin-1')
    return fits.Header.fromstring(raw[:raw.index('END' + ' ' * 77) + 80])


obsids = sorted({o for p in set(objects['path']) for o in primary_header(p)['OBSIDS'].split(',')})
print('observations covering the examples:', obsids)

footprints, frame_headers = [], {}
frame = [f for f in fs.ls(f'nasa-irsa-euclid-dr1/dr1/SIR_SCIENCE_FRAME/{OBSID_SHOW}/') if '_RGS000_0_' in f][0]
with fs.open(frame, 'rb', block_size=2**18) as f:
    for ext in fits.open(f, lazy_load_hdus=True)[1:]:
        if ext.name.endswith('.SCI'):
            n1, n2 = ext.header['NAXIS1'], ext.header['NAXIS2']
            corners = WCS(ext.header).all_pix2world([[0, 0], [n1, 0], [n1, n2], [0, n2], [0, 0]], 0)
            footprints.append(dict(det=ext.header['DET_ID'], ra=corners[:, 0], dec=corners[:, 1]))
            frame_headers[ext.header['DET_ID']] = ext.header.copy()   # kept for measuring the gaps in section 4
```

The detector outlines, with the five examples numbered as in the table above:

```{code-cell} ipython3
fig, ax = plt.subplots(figsize=(7.5, 7))
for fp in footprints:
    ax.plot(fp['ra'], fp['dec'], color='tab:red', lw=1.3)
    ax.text(fp['ra'][:4].mean(), fp['dec'][:4].mean(), fp['det'], color='tab:red', fontsize=12, weight='bold', ha='center', va='center')
ax.scatter(objects['ra'], objects['dec'], s=25, color='k', zorder=3)
for obj in objects.itertuples():
    ax.annotate(str(obj.example), (obj.ra, obj.dec), xytext=(5, 4), textcoords='offset points', fontsize=11, weight='bold')
ax.invert_xaxis()
ax.set_aspect(1 / np.cos(np.deg2rad(objects['dec'].mean())))
ax.set_xlabel('RA [deg]')
ax.set_ylabel('Dec [deg]')
ax.set_title(f'NISP detectors (labels: DET_ID), observation {OBSID_SHOW}, RGS000 tilt 0', loc='left')
fig.tight_layout()
```

In this exposure the direct images of all five examples fall on detector 34, and example 3 lies close to the gap between detectors 34 and 44.

The WCS gives the position of a source's direct (undispersed) image. Its spectrum is a trace about 500 pixels (≈2.5′) long that starts there
and runs along the dispersion direction (opposite for RGS000 and RGS180). A source inside one detector's outline can therefore still have its trace run into a gap.
In the other exposures the detectors are shifted, so the same sources land elsewhere, with the gaps in different places.

+++

## 3. Read the per-exposure spectra

The per-exposure spectra of an object are the HDUs that follow its combined spectrum and share its `<n>_` prefix.
We read them directly from the public S3 bucket, without downloading whole files.

```{code-cell} ipython3
def read_object(path, hdu):
    # Return the combined spectrum and {PTGID: (header, data)} of one object's per-exposure spectra.
    with fs.open('nasa-irsa-euclid-dr1/' + path.removeprefix('euclid/'), 'rb', block_size=2**20) as f:
        hdul = fits.open(f, lazy_load_hdus=True)
        prefix = hdul[hdu].name.split('_')[0] + '_'
        combined = np.array(hdul[hdu].data)
        exposures = {}
        k = hdu + 1
        while True:
            try:
                ext = hdul[k]
            except IndexError:
                break
            if not ext.name.startswith(prefix):
                break
            if ext.name.endswith('_SIGNAL'):
                exposures[ext.header['PTGID']] = (ext.header.copy(), np.array(ext.data))
            k += 1
    return combined, exposures



with ThreadPoolExecutor(len(objects)) as pool:   # read the objects in parallel
    spectra = dict(zip(objects.index, pool.map(read_object, objects['path'], map(int, objects['hdu']))))
print(f'{sum(len(exposures) for _, exposures in spectra.values())} exposure spectra for {len(spectra)} objects')
```

Each exposure's header records the detector(s) and grism:

```{code-cell} ipython3
header, spec = next(iter(spectra[objects.index[0]][1].values()))
{k: header.get(k) for k in ['EXTNAME', 'PTGID', 'DET_ID', 'DET_ID_2', 'GWA_POS', 'GWA_TILT', 'LSF_SIG', 'EXPTIME']}
```

## 4. Find the detector edges in a spectrum

A **no-data run** is a stretch of contiguous bins with no data from that exposure.

### 4.1 Gap between two detectors, measured from the detector WCS

How many pixels separate two neighbouring detectors? The science-frame headers read in section 2 hold a WCS for each detector,
so we can measure this directly: project the corners of one detector onto the pixel grid of its neighbour, and measure the distance between their edges.
The traces are dispersed along the detector x axis, and the detectors that a trace can cross (`DET_ID` / `DET_ID_2` pairs such as 34/44) are neighbours along x.
So the gap along x, in pixels, is the length of the no-data run we expect in a spectrum crossing it (one 13.4 Å bin ≈ one pixel).

```{code-cell} ipython3
def no_data_runs(spec):
    # Return the no-data mask and (start, stop) bin indices (inclusive) of contiguous no-data runs.
    nodata = ((np.asarray(spec['MASK']) & 1) > 0) | (np.asarray(spec['VAR']) <= 0)
    idx = np.flatnonzero(nodata)
    if idx.size == 0:
        return nodata, []
    groups = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    return nodata, [(int(g[0]), int(g[-1])) for g in groups]


def gap_px(header_a, header_b):
    # Gap along x between detectors a and b, in pixels of detector a.
    wa, wb = WCS(header_a), WCS(header_b)
    n = header_a['NAXIS1']
    edges_b = np.array([[-0.5, -0.5], [n - 0.5, -0.5], [n - 0.5, n - 0.5], [-0.5, n - 0.5]])   # pixel-edge corners
    x = wa.all_world2pix(wb.all_pix2world(edges_b, 0), 0)[:, 0]
    return x.min() - (n - 0.5) if x.min() > n - 0.5 else -0.5 - x.max()


GAP_BINS = {}
for row in (1, 2, 3):
    for col in (1, 2, 3, 4):
        pair = f'{row}{col}/{row + 1}{col}'
        GAP_BINS[pair] = int(round(gap_px(frame_headers[f'{row}{col}'], frame_headers[f'{row + 1}{col}'])))

print(f'gap between detectors along the dispersion, observation {OBSID_SHOW} [pixels ~ bins]:')
for pair, g in GAP_BINS.items():
    print(f'  {pair}: {g:4d} px  ({g * 13.4:5.0f} A)')
```

The gaps between detector rows 1 and 2 and between rows 3 and 4 are ≈350–357 pixels, while the gaps between rows 2 and 3 are ≈305–308 pixels.

**Check against the spectra.** In a spectrum whose trace crosses a gap and has data on both sides, the gap appears as a no-data run fully inside the spectrum.
We compare its length with the gap measured above, for all such spectra among the examples.

```{code-cell} ipython3
check = []
for object_id, (combined, exposures) in spectra.items():
    for ptgid, (header, spec) in exposures.items():
        if header.get('DET_ID_2', -1) is None or header.get('DET_ID_2', -1) < 0:
            continue
        nodata, runs = no_data_runs(spec)
        inner = [b - a + 1 for a, b in runs if a > 0 and b < len(spec) - 1 and b - a + 1 >= 250]
        if inner:
            pair = '/'.join(map(str, sorted([header['DET_ID'], header['DET_ID_2']])))
            check.append(dict(example=objects.loc[object_id, 'example'], PTGID=ptgid, pair=pair,
                              no_data_run_bins=max(inner), gap_from_wcs_px=GAP_BINS[pair]))
check = pd.DataFrame(check, columns=['example', 'PTGID', 'pair', 'no_data_run_bins', 'gap_from_wcs_px'])
check['difference'] = check['no_data_run_bins'] - check['gap_from_wcs_px']
check
```

For examples 3 and 4 the no-data run agrees with the WCS gap to within two bins. Small differences like these come from the trace tilt,
the resampling onto the wavelength grid, and pixels masked at the detector edges. We allow for them with a tolerance `GAP_TOL`.
For example 5 the run is 22 bins longer than the gap: it contains masked or unextracted pixels next to the gap.

### 4.2 Finding the edges

**Gap.** For a trace with `DET_ID_2`, the gap is the longest no-data run at least `G − GAP_TOL` long, where `G` is the gap measured above for that pair:
- **Fully inside the spectrum and up to `G + GAP_TOL` long:** both of its ends are gap edges.
- **Longer than that:** the gap plus masked pixels next to it. Only bins that are in the gap *wherever* a `G`-wide gap sits inside the run are called `in gap`.
  The rest is `indeterminate`.
- **Reaching the end of the spectrum:** only the edge facing the data is measured, and the gap is taken to be the `G` bins next to it.

**Off detector.** A no-data run at either end of the spectrum that extends more than `BAND_MARGIN` bins past the bandpass is where the trace runs off its detector.
The bandpass is where the object's combined spectrum has contributions (`NDITH > 0`).

```{code-cell} ipython3
GAP_TOL = 8        # tolerance between the WCS gap and the no-data run in a spectrum [bins]
BAND_MARGIN = 8    # the bandpass ends vary by up to ~7 bins between exposures (grism tilt)


def gap_length(header):
    # Gap length [bins] for a trace on two detectors, or None for a trace on one detector.
    det2 = header.get('DET_ID_2', -1)
    if det2 is None or det2 < 0:
        return None
    a, b = sorted([header['DET_ID'], det2])
    return GAP_BINS[f'{a}/{b}']


def find_edges(header, spec, band):
    # Return the no-data runs that are detector edges, as dicts with
    # kind ('gap' or 'off'), run (a, b) and certain (c0, c1): the bins certainly in the gap / off the detector.
    nodata, runs = no_data_runs(spec)
    n = len(nodata)
    edges = []
    G = gap_length(header)
    if G is not None:
        long = [r for r in runs if r[1] - r[0] + 1 >= G - GAP_TOL]
        if long:
            a, b = max(long, key=lambda r: r[1] - r[0])
            if not (a == 0 and b == n - 1):
                if a > 0 and b < n - 1:
                    certain = (a, b) if b - a + 1 <= G + GAP_TOL else (b - G + 1, a + G - 1)
                elif a == 0:
                    certain = (max(0, b - G + 1), b)
                else:
                    certain = (a, min(n - 1, a + G - 1))
                edges.append(dict(kind='gap', run=(a, b), certain=certain))
    gap_runs = [e['run'] for e in edges]
    for a, b in runs:
        if (a, b) in gap_runs:
            continue
        if (a == 0 and band[0] + BAND_MARGIN < b < n - 1) or (b == n - 1 and 0 < a < band[1] - BAND_MARGIN):
            edges.append(dict(kind='off', run=(a, b), certain=(a, b)))
    return edges
```

## 5. Classify the line position in each exposure

For a line at `wavelength`, `classify` returns:

| column | meaning |
|---|---|
| `line_status` | `on detector`; `on detector (masked bins)` (a few masked pixels at the line); `masked region` (a long masked stretch, not an edge); `in gap`; `off detector`; `indeterminate`; or `outside bandpass` |
| `dist_to_edge_px` | distance from the line centre to the nearest detector edge, in pixels (≈ 13.4 Å bins); NaN if the spectrum has no edge |
| `dist_blue_edge_px`, `dist_red_edge_px` | distance to the nearest detector edge on the blue and on the red side of the line (NaN if there is none on that side) |
| `window_vs_edge` | line ± `HALF_WINDOW` is `clear` of edges, `inside gap`, `off detector`, `crosses edge`, or `indeterminate` |
| `edge_blue_A`, `edge_red_A` | wavelength of the nearest detector edge on the blue and red side of the line (NaN if none) |
| `edges` | detector edges found in the spectrum: `gap`, `off`, both, or `none` |
| `n_masked_bins` | number of other no-data (masked) bins within the bandpass |
| `n_data_bins` | number of bins with data within the bandpass |

```{code-cell} ipython3
def classify(header, spec, band, wavelength, half_window=HALF_WINDOW):
    wl = np.asarray(spec['WAVELENGTH'], float)
    step, n = wl[1] - wl[0], len(wl)
    p = (wavelength - wl[0]) / step                         # line centre in bin coordinates
    i = int(np.clip(np.rint(p), 0, n - 1))
    lo, hi = p - half_window / step, p + half_window / step
    nodata, runs = no_data_runs(spec)
    out = dict(line_status='', dist_to_edge_px=np.nan, dist_blue_edge_px=np.nan, dist_red_edge_px=np.nan,
               window_vs_edge='', edge_blue_A=np.nan, edge_red_A=np.nan,
               edges='none', n_masked_bins=0, n_data_bins=0, note='')

    if not (wl[band[0]] - step / 2 <= wavelength <= wl[band[1]] + step / 2):
        return dict(out, line_status='outside bandpass', window_vs_edge='n/a')
    if nodata.all():
        return dict(out, line_status='indeterminate', window_vs_edge='indeterminate', note='no data in this exposure')

    edges = find_edges(header, spec, band)
    out['edges'] = '+'.join(sorted({e['kind'] for e in edges})) or 'none'
    in_edge = np.zeros(n, bool)
    for e in edges:
        in_edge[e['run'][0]:e['run'][1] + 1] = True
    out['n_masked_bins'] = int((nodata & ~in_edge)[band[0]:band[1] + 1].sum())
    out['n_data_bins'] = int((~nodata)[band[0]:band[1] + 1].sum())
    bounds = [x for e in edges for x in ([e['run'][0] - 0.5] if e['run'][0] > 0 else [])
                                        + ([e['run'][1] + 0.5] if e['run'][1] < n - 1 else [])]
    if bounds:
        out['dist_to_edge_px'] = round(min(abs(p - x) for x in bounds), 1)
        below, above = [x for x in bounds if x < p], [x for x in bounds if x > p]
        if below:
            out['edge_blue_A'] = round(wl[0] + max(below) * step, 1)
            out['dist_blue_edge_px'] = round(p - max(below), 1)
        if above:
            out['edge_red_A'] = round(wl[0] + min(above) * step, 1)
            out['dist_red_edge_px'] = round(min(above) - p, 1)

    status = None
    for e in edges:
        (a, b), (c0, c1) = e['run'], e['certain']
        if a <= i <= b:
            if c0 <= i <= c1:
                status = 'in gap' if e['kind'] == 'gap' else 'off detector'
            else:
                status = 'indeterminate'
                out['note'] = 'in a no-data run longer than the gap: gap, or masked pixels next to it'
    if status is None:
        run = next((r for r in runs if r[0] <= i <= r[1]), None)
        if run is None:
            status = 'on detector'
        elif run[1] - run[0] + 1 >= 10:
            status = 'masked region'
        else:
            status = 'on detector (masked bins)'

    window = 'clear'
    for e in edges:
        (a, b), (c0, c1) = e['run'], e['certain']
        if hi < a - 0.5 or lo > b + 0.5:
            continue
        if lo >= c0 - 0.5 and hi <= c1 + 0.5:
            window = 'inside gap' if e['kind'] == 'gap' else 'off detector'
        elif any(lo <= x <= hi for x in bounds):
            window = 'crosses edge'
        else:
            window = 'indeterminate'
    return dict(out, line_status=status, window_vs_edge=window)



def classify_object(object_id, wavelength, combined, exposures, half_window=HALF_WINDOW):
    # Return one row per exposure: where `wavelength` falls in that exposure's spectrum.
    band = np.flatnonzero(combined['NDITH'] > 0)[[0, -1]]
    rows = []
    for ptgid, (header, spec) in sorted(exposures.items()):
        rows.append(dict(object_id=object_id, PTGID=ptgid, grism=header['GWA_POS'], tilt=header['GWA_TILT'],
                         DET_ID=header['DET_ID'], DET_ID_2=header.get('DET_ID_2', -1), line_A=round(wavelength, 1),
                         **classify(header, spec, band, wavelength, half_window)))
    return pd.DataFrame(rows)
```

Applied to the Hα line of the five examples, in all of their exposures:

```{code-cell} ipython3
results = pd.concat([classify_object(obj.Index, obj.halpha_A, *spectra[obj.Index]) for obj in objects.itertuples()], ignore_index=True)
results.insert(0, 'example', results['object_id'].map(objects['example']))
pd.set_option('display.max_rows', 40, 'display.width', 250)
results[['example', 'PTGID', 'DET_ID', 'DET_ID_2', 'line_A', 'line_status', 'dist_blue_edge_px', 'dist_red_edge_px', 'window_vs_edge']]
```

## 6. Plot the examples

Each figure shows **all the exposures of one object**. In each panel:
- **blue line:** the object's combined spectrum, where the line is clear;
- **black line:** the spectrum from that exposure;
- **grey shading:** dark for the gap, mid for off the detector, light for other masked bins;
- **red:** the Hα line and ± `HALF_WINDOW`;
- **arrows:** the distance from the line to the nearest detector edge on each side.

Two plotting functions: `plot_exposure` draws one exposure's spectrum with its detector edges, the line and the distances, and `plot_object` draws all the exposures of one object.

```{code-cell} ipython3
def plot_exposure(ax, res, header, spec, combined):
    band = np.flatnonzero(combined['NDITH'] > 0)[[0, -1]]
    wl = np.asarray(spec['WAVELENGTH'], float)
    step = wl[1] - wl[0]
    nodata, runs = no_data_runs(spec)
    edges = find_edges(header, spec, band)
    edge_runs = [e['run'] for e in edges]
    for a, b in runs:
        if (a, b) not in edge_runs:
            ax.axvspan(wl[a] - step / 2, wl[b] + step / 2, color='0.88', lw=0, zorder=0)
    for e in edges:
        (a, b), (c0, c1) = e['run'], e['certain']
        ax.axvspan(wl[a] - step / 2, wl[b] + step / 2, color='0.65', lw=0, zorder=0)
        if e['kind'] == 'gap':
            ax.axvspan(wl[c0] - step / 2, wl[c1] + step / 2, color='0.4', lw=0, zorder=0)
    comb_good = (np.asarray(combined['MASK']) & 1) == 0
    ax.plot(combined['WAVELENGTH'], np.where(comb_good, combined['SIGNAL'], np.nan), drawstyle='steps-mid', lw=0.8,
            color='tab:blue', alpha=0.8, label='combined')
    sig = np.asarray(spec['SIGNAL'], float)
    ax.plot(wl, np.where(nodata, np.nan, sig), drawstyle='steps-mid', lw=0.6, color='k', label='this exposure')
    ax.axvspan(res.line_A - HALF_WINDOW, res.line_A + HALF_WINDOW, color='tab:red', alpha=0.3, lw=0)
    ax.axvline(res.line_A, color='tab:red', lw=1)

    values = np.r_[sig[~nodata], np.asarray(combined['SIGNAL'])[comb_good]]
    lo, hi = np.percentile(values, [1, 99.8])
    ax.set_ylim(lo - 0.15 * (hi - lo), hi + 0.45 * (hi - lo))
    y = ax.get_ylim()[1] - 0.12 * np.ptp(ax.get_ylim())
    box = dict(fc='white', ec='none', alpha=0.85, pad=1)
    for edge, dist in [(res.edge_blue_A, res.dist_blue_edge_px), (res.edge_red_A, res.dist_red_edge_px)]:
        if np.isnan(dist):
            continue
        ax.annotate('', xy=(edge, y), xytext=(res.line_A, y), arrowprops=dict(arrowstyle='<->', color='tab:red', lw=1))
        label = f'{dist:.0f} px'
        if dist >= 40:
            ax.text((edge + res.line_A) / 2, y, label, color='tab:red', fontsize=8, ha='center', va='bottom', bbox=box)
        else:   # short arrow: put the label beside it
            right = edge > res.line_A
            ax.text(edge, y, ' ' + label if right else label + ' ', color='tab:red', fontsize=8,
                    ha='left' if right else 'right', va='center', bbox=box)
    dets = f'{res.DET_ID}' + (f' + {res.DET_ID_2}' if res.DET_ID_2 >= 0 else '')
    ax.set_title(f'PTGID {res.PTGID}, {res.grism} tilt {res.tilt}, DET {dets}: {res.line_status}, window {res.window_vs_edge}',
                 loc='left', fontsize=9)
    ax.set_yticks([])


def plot_object(object_id):
    combined, exposures = spectra[object_id]
    rows = results[results['object_id'] == object_id]
    fig, axes = plt.subplots(len(rows), 1, figsize=(11, 1.9 * len(rows) + 0.6), sharex=True)
    for ax, res in zip(np.atleast_1d(axes), rows.itertuples()):
        plot_exposure(ax, res, *exposures[res.PTGID], combined)
    np.atleast_1d(axes)[0].legend(loc='upper right', fontsize=8)
    np.atleast_1d(axes)[-1].set_xlabel('Wavelength [Å]')
    fig.suptitle(f'Object {object_id} (H-alpha at {objects.loc[object_id, "halpha_A"]:.0f} Å): {EXAMPLES[object_id]}',
                 x=0.01, ha='left', fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
```

### 6.1 Hα on a detector in every exposure

```{code-cell} ipython3
plot_object(-432264858417519146)
```

All four exposures have data at the line. In two of them the trace runs off its detector elsewhere in the spectrum, about 70 px from the line.

+++

### 6.2 The trace runs off its detector in one exposure

```{code-cell} ipython3
plot_object(-433245544416513843)
```

In PTGID 12134 the trace runs off its detector before it reaches the line, so the line is not observed in that exposure. In PTGID 12190 the line is on the detector but falls in a masked stretch (light grey), so it is not used there either. It is observed in the other six exposures.

+++

### 6.3 Two detectors: line close to the gap

```{code-cell} ipython3
plot_object(-432639167415754523)
```

In one exposure (PTGID 12133) the trace spans two detectors, and the line is on a detector only about 25 px from the gap. The other exposures of this object show more of the cases above.

+++

### 6.4 Two detectors: line farther from the gap

```{code-cell} ipython3
plot_object(-432363382416243092)
```

In one exposure (PTGID 12191) the trace spans two detectors, and the line is on a detector about 76 px from the gap.

+++

### 6.5 The line falls in the gap

```{code-cell} ipython3
plot_object(-432457512416645747)
```

In one exposure (PTGID 12135) the line falls in the gap between two detectors, and in another (12134) it is off the detector. In both it is not observed. The combined spectrum gets the line from the other exposures.

+++

The status describes **where the line wavelength falls on the detectors**, not whether the line is detected in that exposure.
SPE measures the line in the combined spectrum. A single exposure has about 1/√N of its S/N, so a fainter line can be lost in the noise of one exposure even when it is `on detector`.

### 6.6 Check against the SPE catalogue

For each example, compare the number of exposures in which we find the line on a detector
with `spe_line_n_dith`, the number of exposures that SPE reports for the line.

```{code-cell} ipython3
per_object = results.groupby('example').agg(
    n_exposures=('PTGID', 'size'),
    n_on_detector=('line_status', lambda s: (s == 'on detector').sum()),
    n_masked=('line_status', lambda s: s.isin(['on detector (masked bins)', 'masked region']).sum()),
    n_gap_or_off=('line_status', lambda s: s.isin(['in gap', 'off detector']).sum()))
per_object['spe_line_n_dith'] = objects.set_index('example')['spe_line_n_dith']
per_object
```

For examples 1 to 4 the two counts agree exactly: the exposures in which the line is off the detector or in a masked region are the ones SPE does not count.
For example 5, SPE counts three exposures: the two with the line on a detector, and the one with a few masked bins at the line.
It counts neither the exposure where we place the line in the gap nor the one where it is off the detector.

Five hand-picked objects illustrate the method; they are not a statistical test of it.

+++

## 7. Check your own object

`line_position` runs all of the above for one object and one wavelength.
The wavelength can be a measured line or a prediction, e.g. `6564.6 * (1 + z)` for Hα (vacuum).
The object ID is the MER `object_id` used in the SPE catalogues and in `euclid.objectid_spectrafile_association_dr1`.

```{code-cell} ipython3
def line_position(object_id, wavelength, half_window=HALF_WINDOW):
    # Return one row per exposure: where `wavelength` falls in that exposure's spectrum of `object_id`.
    rows = Irsa.query_tap(f'''SELECT path, hdu FROM euclid.objectid_spectrafile_association_dr1
                               WHERE objectid = {object_id}''').to_table()
    return pd.concat([classify_object(object_id, wavelength, *read_object(path, int(hdu)), half_window)
                      for path, hdu in zip(rows['path'], rows['hdu'])], ignore_index=True)


# example 5, at the H-alpha wavelength predicted from its SPE redshift (z = 1.0187)
line_position(-432457512416645747, 6564.6 * (1 + 1.0187))
```

## Caveats

- **Empirical edges.** The edges are where usable data stop in the extracted 1D spectrum, not physical detector coordinates.
  They include the detectors' reference pixels and any edge pixels masked by the pipeline, so the physical edge may be a few pixels further out.
- **Pixels.** Distances are in 13.4 Å bins (one bin ≈ one pixel along the dispersion). The trace tilt and the resampling onto the common grid are ignored,
  so distances are good to about ±1–2 px.
- **Gap lengths.** The gaps are measured from the WCS of one exposure (observation 2735, RGS000 tilt 0). They differ from the no-data runs in the spectra by a few bins (section 4.1), which `GAP_TOL` absorbs.
- **Long no-data runs.** Where the no-data run is longer than the gap, the extra bins are masked pixels next to the gap, and their side is not known.
  A line there is `indeterminate`.
- **Off detector.** A 1D spectrum cannot tell whether a trace runs into a gap whose far side lies outside the bandpass, or off the edge of the focal plane.
  Both are reported as `off detector`.
- **Visual check.** The 2D background-subtracted frames of each exposure are public in
  `s3://nasa-irsa-euclid-dr1/dr1/SIR_SCIENCE_FRAME/<observation_id>/` (SCI, VAR and DQ extensions for each of the 16 detectors).

+++

## About This Notebook

**Last updated:** 22 December 2026

This notebook was written and contributed by its authors.
When last checked, it ran without error in an environment set up with the install instructions above.
However, it is not regularly tested or maintained.

To submit a bug report or ask a question, please open an [issue](https://github.com/Caltech-IPAC/irsa-contributed-notebooks/issues).

### Acknowledgements

This notebook grew out of a question to the Euclid NASA Science Center at IPAC (ENSCI) helpdesk.

This tutorial uses Euclid DR1 data products distributed by the NASA/IPAC Infrared Science Archive (IRSA), which is operated by the California Institute of Technology under contract with the National Aeronautics and Space Administration.
Euclid is a European Space Agency mission with contributions from NASA.

This notebook uses the Python packages NumPy, pandas, Matplotlib, Astropy, astroquery and s3fs.

The AI assistant Claude (Anthropic) was used to help write the code and text, and the author reviewed all of it.
