# Analysis protocol (pre-registration)

**Status: DRAFT.** The owner should edit this file, then commit it before any Gaia aggregate is downloaded. That commit's hash and date are the pre-registration. Changes made after data arrives go in the amendment log below, with a reason, and never by rewriting earlier sections.

## 0. Framing (amended 2026-12-03)
The survey is descriptive first. Every quantity in every bin is mapped and decomposed with the same battery
(scalar $C_\ell$ or VSH S/T power, parity sectors, band-pass maps, local-outlier maps, cross-correlation of all
maps per $\ell$ band). No object class is privileged. **What counts as "unexpected" is deliberately left undefined
until the atlas has been produced and looked at.** Section 7 below is a provisional draft, to be revised (and the
revision committed) before DR4 is opened.

## 1. Data
- **Exploration:** Gaia DR3 (`gaiadr3.gaia_source`). Look at everything freely; end with a committed list of specific predictions.
- **Confirmation:** Gaia DR4 (`gaiadr4.gaia_source`). Downloaded at the same time but kept **sealed** in `data/dr4/` until the prediction list is committed; then only those predictions are tested.
- Caveat: DR4 contains DR3's 34 months plus 32 new months, so noise is partly shared; processing and scanning coverage differ.
- External quasar reference set (for example the DR4 equivalent of `agn_cross_id`), kept separate because its selection used astrometry.
- Pixelization: HEALPix nested, level 6 ($N_\text{side}=64$) for the main maps; level 4 for sparse classes.

## 2. Bins
- **Class**: from BP/RP-spectrum-only probabilities (DSC-Specmod or the DR4 equivalent) at $p>0.5$: `star`, `qso`, `gal`, `none`. Classifiers that use astrometry are **not** used to split astrometric statistics, because that would be circular.
- **Magnitude** $G$: $<13$, 13–17, 17–19, $>19$. The break at $G=13$ is an instrument mode change.
- **Colour** $BP-RP$: blue / red, split at a fixed $BP-RP = 1.0$.
- **Parallax shell** (stars): $\varpi>1$, $0.25$–$1$, $<0.25$ mas.
- **Astrometric quality**: RUWE $<1.4$ for any kinematic statistic.

## 3. Per-pixel aggregates (server side)
For each bin: $N$, and $\Sigma x$, $\Sigma x^2$ for $x \in \{G, BP-RP, \varpi, \mu_{\alpha*}, \mu_\delta, \text{RUWE}, \text{excess noise}\}$; cross terms $\Sigma\mu_{\alpha*}\mu_\delta$, $\Sigma\mu\varpi$; inverse-variance sums for the extragalactic classes; $\Sigma x^3$, $\Sigma x^4$ for the proper motions (to track tails); and mean number of observations (the scanning-law template).

## 4. Derived maps
1. Means, dispersions $\sigma^2 = \langle x^2\rangle - \langle x\rangle^2$, and significance $\langle x\rangle/\sigma_{\langle x\rangle}$.
2. Kinematic residual: $\boldsymbol\mu - \boldsymbol\mu_\text{model}(U,V,W,A,B,C,K)$, with the model fitted per shell.
3. Count slope $s = d\log_{10}N/dm$ from adjacent magnitude bins.
4. Jitter: excess noise and RUWE divided by the scanning-law prediction.
5. Difference fields, always formed as tangent vectors:
   - colour: $\langle\boldsymbol\mu\rangle_\text{red} - \langle\boldsymbol\mu\rangle_\text{blue}$
   - depth: $\langle\boldsymbol\mu\rangle_\text{qso} - \langle\boldsymbol\mu\rangle_\text{near stars}$ (after the kinematic model)
   - brightness: $\langle\boldsymbol\mu\rangle_{G<17} - \langle\boldsymbol\mu\rangle_{G>17}$
6. Epoch difference (DR4 − DR3, positions propagated to a common epoch) once both are available.

## 5. Statistics
- Scalars: $C_\ell$ up to $\ell_\text{max}=128$, full sky and with $|b|<20^\circ$ masked (pseudo-$C_\ell$ / $f_\text{sky}$), in Galactic and ecliptic frames.
- Vectors: VSH $P^S_\ell$, $P^T_\ell$ for $\ell \le 20$; rotation and glide vectors.
- Cross-spectra of every map with the scanning-law template.
- Band-pass maps for $\ell$ ranges 1–3, 4–10, 10–50 and 50–128.

## 6. Null tests and noise
- Noise spectra from bootstrap: randomize the sign of each pixel's deviation from its mean, scaled by its uncertainty (200 realizations).
- Pixel-shuffle within iso-$N_\text{obs}$ strata, to estimate how much the scanning law can produce.
- Colour and brightness difference fields are expected to be consistent with noise. Departures are recorded as **systematics**, not physics.

## 7. What counts as a lead
A feature is promoted to a **lead** only if all of the following hold:
1. It exceeds the 99th percentile of the bootstrap noise at its $\ell$ (or locally in a band-pass map).
2. It does not correlate with the scanning-law template ($|r| < 0.1$ in that band).
3. For a lens-type candidate: it appears in the depth difference **and** is consistent with null in the colour and brightness differences. Static-lens candidates must be curl-free (spheroidal).
4. It is present in both DR3 and DR4 (static), or is localized in the DR4 − DR3 difference (time-varying).

Leads are then followed up with DR4 epoch astrometry over the affected region.

## 8. Not done blind
Comparison with known objects (catalogues of clusters, streams, dust maps, lens systems) happens **after** sections 5–7 have been run and their results committed.

## Amendment log
| Date | Commit | Change | Reason |
|---|---|---|---|
| 2026-12-03 | — | Added section 0: descriptive battery first; definition of "unexpected" deferred | Avoid hypothesis-driven drift (e.g. quasar focus) during exploration |
