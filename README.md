# XANES Explorer

Interactive explorers for K-edge XANES reference spectra, served with GitHub Pages:

- **Site:** https://joshlemonte.github.io/xanes-explorer/
- **Phosphorus:** https://joshlemonte.github.io/xanes-explorer/phosphorus/
- **Arsenic:** https://joshlemonte.github.io/xanes-explorer/arsenic/

Each explorer has a searchable library, an overlay or stacked plot of up to eight spectra, first and second derivatives, zoom on the energy axis, measured white-line positions, and a quick non-negative linear combination fit for a spectrum you paste in. Nothing you paste leaves your browser.

## Data sources and credit

| Explorer | Source | Spectra | Terms stated by the source |
|---|---|---|---|
| Phosphorus | [ESRF ID21 phosphorus XANES spectra database, inorganic compounds](https://www.esrf.fr/home/UsersAndScience/Experiments/ID21/id21-phosphorus-xanes-spectra-database/database-inorganic-phosphorous-compounds.html) | 25 | © ESRF. No reuse licence is stated. ESRF asks users to cite the database and the paper listed for each spectrum. |
| Arsenic | [Canadian Light Source XAS Database](https://xasdb.lightsource.ca/), version 1.9.3 | 139 spectra of 38 compounds | Every file is marked CC BY 4.0. Authors, affiliation and DOI are shown with each spectrum. |

Both were read on 7 December 2026. The spectra belong to the people who measured them; the per-spectrum references and DOIs are in each explorer and in the `data.json` files.

## Licence

The `LICENSE` file (CC0 1.0) covers the code and text written for this repository. It does not cover the spectra. The arsenic spectra stay under CC BY 4.0 with credit to the authors listed for each one, and the phosphorus spectra stay © ESRF.

## What was done to the data

**Phosphorus.** The ESRF files already hold normalized spectra. Energies are kept as published (0.001 eV). Absorption is rounded to 0.0001. Names, formulas and metadata are shown as ESRF lists them, with notes where the listing looks inconsistent.

**Arsenic.** CLS serves measured transmission spectra. `data-prep/normalize_arsenic.py` normalizes them:

1. E0 is the maximum of the first derivative between 11855 and 11885 eV, after 5-point quadratic smoothing.
2. A straight line fitted from the first point to E0 − 30 eV is subtracted.
3. A quadratic is fitted from E0 + 100 eV to the last point. The edge step is the difference of the two fits at E0.
4. Above E0 the spectrum is flattened with the post-edge curve.

No energy recalibration is applied. E0 for one compound can differ by several eV between beamlines, so check calibration before comparing absolute edge positions or fitting. The measured files, as exported from CLS, are in `data-prep/cls_arsenic_xdi_bundle.json`.

The library groups in both explorers were added for browsing and are not part of either database.

## Layout

```
index.html                 landing page
phosphorus/index.html      phosphorus explorer (single page)
phosphorus/data.json       25 spectra with metadata
arsenic/index.html         arsenic explorer (single page)
arsenic/data.json          139 normalized spectra with metadata
data-prep/                 arsenic XDI export and the normalization script
```

To rebuild the arsenic data file: `python data-prep/normalize_arsenic.py` (needs NumPy).

To run locally: `python -m http.server` in this folder, then open http://localhost:8000/.

## Caveat

The fit in each explorer is a quick look. Use Athena or Larch for fits you report.
