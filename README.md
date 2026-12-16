# persprot: Perspective Rotation Kinematics

**`persprot`** is a lightweight Python package designed to calculate and apply perspective rotation corrections for Milky Way satellite galaxies and globular clusters. 

Perspective rotation is an apparent radial velocity gradient across a stellar system that arises purely from the object's systemic proper motion and finite angular extent on the sky. This package provides tools to assess the magnitude of this effect and correct measured line-of-sight velocities ($v_{\mathrm{los}}$) for individual stars, directly implementing the framework presented in **Hicks & Geha (2026)**.

The package seamlessly integrates with the [Local Volume Database (LVDB)](https://github.com/apace7/local_volume_database) to automatically fetch systemic proper motions (including proper motion covariances), distances, and centers. By default, `persprot` queries the latest tagged LVDB release dynamically, or you can pin a specific release tag (e.g., `lvdb_version='v1.1.1'`) for reproducibility. All calculations utilize `astropy` native unit equivalencies to ensure strict numerical precision.

![Figure 1 from Hicks & Geha (2026): geometry of the perspective-rotation effect](https://raw.githubusercontent.com/ahicks778/persprot/main/persprot/images/figure1.png)

*Figure 1 from Hicks & Geha (2026). The apparent line-of-sight velocity gradient arises because a system's bulk tangential motion projects differently onto the line of sight across its angular extent.*

![Fornax: raw vs. perspective-corrected line-of-sight velocities](https://raw.githubusercontent.com/ahicks778/persprot/main/persprot/images/Fornax.png)

*Fornax dSph: measured line-of-sight velocities (left) and the same velocities after removing the perspective-rotation term with `persprot` (right). Reproduced from the example notebook.*

---

## Installation

You can install `persprot` directly via PyPI using `pip`:

```bash
pip install persprot
```

To install the most up-to-date development version directly from GitHub:

```bash
pip install "git+https://github.com/ahicks778/persprot.git"
```

> **Note for macOS / zsh users:** Always wrap the git URL in double quotes as shown above to avoid shell syntax errors (`zsh: unknown file attribute`).

---

## Quick start

```python
import astropy.units as u
from persprot import pcorr

ra  = [39.95, 40.10, 39.85] * u.deg          # star positions
dec = [-34.40, -34.52, -34.35] * u.deg
v   = [55.1, 52.3, 57.8] * u.km / u.s        # measured v_los
v_pc, e_v_pc = pcorr(ra, dec, v, system_name="fornax_1")
```

A full worked example, including the Fornax figure above, is in [`examples/persprot_example.ipynb`](https://github.com/ahicks778/persprot/blob/main/examples/persprot_example.ipynb).

## Assumptions

`persprot` uses the small-angle (flat-sky) expansion of the perspective term, $\Delta p \approx D\,(\mu_{\alpha*}\,\Delta\alpha\cos\delta_0 + \mu_\delta\,\Delta\delta)$, which is accurate to well below typical velocity uncertainties for angular offsets of a few degrees from the system centre. Right-ascension offsets are wrapped to $[-180^\circ, 180^\circ)$, so systems straddling $\alpha = 0^\circ$ are handled correctly.

## Citation

If you use `persprot`, please cite Hicks & Geha (2026) [paper link to be added on publication]:

```bibtex
@article{hicks2026persprot,
  author  = {Hicks, Andrew and Geha, Marla},
  title   = {Perspective rotation in Milky Way satellites and globular clusters},
  journal = {in prep.},
  year    = {2026}
}
```

---

## API Reference & Core Functions

### `pcorr`

Applies perspective rotation corrections directly to measured line-of-sight velocities ($v_{\mathrm{los}}$). This is the primary function for reducing kinematic datasets.

> **Important:** You must specify **either** a `system_name` (to automatically fetch parameters from the LVDB) **or** provide the manual systemic parameters (`RA0`, `DEC0`, `pmra`, `pmdec`, `D`).

```python
pcorr(RA, DEC, v_los, e_v_los=None, RA0=None, DEC0=None, system_name=None,
      pmra=None, pmdec=None, D=None, e_pmra=None, e_pmdec=None, e_D=None, 
      pmra_pmdec_corr=None, lvdb_version=None, return_cov=False, verbose=True)
```

#### Parameters
- **`RA`**, **`DEC`** (*astropy.units.Quantity*): Celestial coordinates of target stars.
- **`v_los`** (*astropy.units.Quantity*): Measured line-of-sight velocities (e.g., `u.km/u.s`).
- **`e_v_los`** (*astropy.units.Quantity, optional*): Velocity measurement uncertainties (e.g., `u.km/u.s`).
- **`RA0`**, **`DEC0`** (*astropy.units.Quantity, optional*): System center coordinates. Automatically fetched from LVDB if omitted.
- **`system_name`** (*str, optional*): Target system name for automatic LVDB query.
- **`pmra`**, **`pmdec`**, **`D`** (*astropy.units.Quantity, optional*): Systemic proper motions and distance.
- **`e_pmra`**, **`e_pmdec`**, **`e_D`** (*Quantity, float, or list, optional*): Uncertainties associated with proper motions and distance (supports symmetric or asymmetric `[lower, upper]` inputs).
- **`pmra_pmdec_corr`** (*float, optional*): Dimensionless correlation coefficient $\rho_{\mu_{\alpha *},\mu_\delta} \in [-1, 1]$ between `pmra` and `pmdec` used in uncertainty propagation. Automatically fetched from the LVDB if `system_name` is provided and omitted here; defaults to `0.0` otherwise.
- **`lvdb_version`** (*str, optional*): Specific LVDB GitHub release tag to query (e.g., `'v1.1.1'` or `'1.1.1'`). Defaults to `None`, which dynamically resolves and caches the latest release.
- **`return_cov`** (*bool, optional*): If `True`, returns the full $N \times N$ covariance matrix of the corrected velocities ($\mathrm{diag}(e_{v_{\mathrm{los}}}^2) + \boldsymbol{\Sigma}_{\Delta_p}$) in `km^2/s^2` instead of 1D per-star errors, capturing the star-to-star correlation induced by shared systemic parameters. Defaults to `False`.
- **`verbose`** (*bool, optional*): If `True`, prints confirmation output. Defaults to `True`.

#### Returns
- **`v_pc`** (*astropy.units.Quantity*): Corrected line-of-sight velocities ($v_{\mathrm{los}} - \Delta p$) in `km/s`.
- **`e_v_pc`** (*astropy.units.Quantity*): Total 1D velocity uncertainties added in quadrature ($\sqrt{e_{v_{\mathrm{los}}}^2 + \sigma_{\Delta p}^2}$) in `km/s` when `return_cov=False`, or the full $N \times N$ covariance matrix in `km^2/s^2` when `return_cov=True`.

---

### `pcorr_values`

Computes the perspective rotation velocity bias ($\Delta p$) and associated uncertainty ($\sigma_{\Delta p}$) or full covariance matrix ($\boldsymbol{\Sigma}_{\Delta_p}$) for target stars without modifying velocity arrays.

> **Important:** You must specify **either** a `system_name` (to automatically fetch parameters from the LVDB) **or** provide the manual systemic parameters (`RA0`, `DEC0`, `pmra`, `pmdec`, `D`).

```python
pcorr_values(RA, DEC, RA0=None, DEC0=None, system_name=None, pmra=None, pmdec=None, D=None, 
             e_pmra=None, e_pmdec=None, e_D=None, pmra_pmdec_corr=None, 
             lvdb_version=None, return_cov=False, verbose=True)
```

#### Parameters
- **`RA`**, **`DEC`** (*astropy.units.Quantity*): Right Ascension and Declination of individual stars (e.g., `u.deg`).
- **`RA0`**, **`DEC0`** (*astropy.units.Quantity, optional*): System center coordinates (e.g., `u.deg`). Automatically fetched from LVDB if omitted.
- **`system_name`** (*str, optional*): Target name to query system center, proper motion, covariance, and distance from LVDB.
- **`pmra`**, **`pmdec`** (*astropy.units.Quantity, optional*): Proper motion vector components (e.g., `u.mas/u.yr`).
- **`D`** (*astropy.units.Quantity, optional*): Distance (e.g., `u.kpc`).
- **`e_pmra`**, **`e_pmdec`**, **`e_D`** (*Quantity, float, or list, optional*): Uncertainties associated with proper motions and distance (supports symmetric or asymmetric `[lower, upper]` inputs).
- **`pmra_pmdec_corr`** (*float, optional*): Dimensionless correlation coefficient $\rho_{\mu_{\alpha *},\mu_\delta} \in [-1, 1]$ between `pmra` and `pmdec` used in uncertainty propagation. Automatically fetched from the LVDB if `system_name` is provided and omitted here; defaults to `0.0` otherwise.
- **`lvdb_version`** (*str, optional*): Specific LVDB GitHub release tag to query (e.g., `'v1.1.1'` or `'1.1.1'`). Defaults to `None`, which dynamically resolves and caches the latest release.
- **`return_cov`** (*bool, optional*): If `True`, returns the full $N \times N$ star-to-star covariance matrix $\boldsymbol{\Sigma}_{\Delta_p}$ in `km^2/s^2` induced by the shared systemic parameters instead of the 1D diagonal uncertainties. Defaults to `False`.
- **`verbose`** (*bool, optional*): If `True`, prints calculation details to the console. Defaults to `True`.

#### Returns
- **`delta_p`** (*astropy.units.Quantity*): Perspective velocity correction array for each star in `km/s`.
- **`sigma_dp`** (*astropy.units.Quantity*): Propagated 1D uncertainty array for the velocity corrections in `km/s` when `return_cov=False`, or the full $N \times N$ covariance matrix in `km^2/s^2` when `return_cov=True`.

---

### `pgrad`

Calculates the physical perspective gradient magnitude and Position Angle (PA) across a stellar system.

> **Important:** You must specify **either** a `system_name` (to automatically fetch parameters from the LVDB) **or** provide the manual systemic parameters (`pmra`, `pmdec`, `rh`, `D`).

```python
pgrad(system_name=None, pmra=None, pmdec=None, rh=None, D=None, 
      e_pmra=None, e_pmdec=None, e_rh=None, e_D=None, 
      pmra_pmdec_corr=None, scale_unit='rh', lvdb_version=None, verbose=True)
```

#### Parameters
- **`system_name`** (*str, optional*): Name of the system in the LVDB. If provided, missing systemic parameters will be fetched automatically.
- **`pmra`**, **`pmdec`** (*astropy.units.Quantity, optional*): Systemic proper motions (e.g., `u.mas/u.yr`).
- **`rh`** (*astropy.units.Quantity, optional*): Half-light radius as an angle (e.g., `u.arcmin`) or physical length (e.g., `u.pc`).
- **`D`** (*astropy.units.Quantity, optional*): Distance to the system (e.g., `u.kpc`).
- **`e_pmra`**, **`e_pmdec`**, **`e_rh`**, **`e_D`** (*Quantity, float, or list, optional*): Uncertainties associated with proper motions, half-light radius, and distance (supports symmetric or asymmetric `[lower, upper]` inputs).
- **`pmra_pmdec_corr`** (*float, optional*): Dimensionless correlation coefficient $\rho_{\mu_{\alpha *},\mu_\delta} \in [-1, 1]$ between `pmra` and `pmdec` used in uncertainty propagation for both the gradient magnitude and position angle. Automatically fetched from the LVDB if `system_name` is provided and omitted here; defaults to `0.0` otherwise.
- **`scale_unit`** (*str or astropy.units.Quantity, optional*): Spatial scale over which to calculate the gradient. Defaults to `'rh'`.
- **`lvdb_version`** (*str, optional*): Specific LVDB GitHub release tag to query (e.g., `'v1.1.1'` or `'1.1.1'`). Defaults to `None`, which dynamically resolves and caches the latest release.
- **`verbose`** (*bool, optional*): If `True`, prints calculated values to the console. Defaults to `True`.

#### Returns
- **`gradient`** (*tuple*): `(val, e_val)` where `val` is the gradient magnitude in `km/s` and `e_val` is its uncertainty (or asymmetric uncertainties `(el_val, eu_val)`).
- **`pa`** (*tuple*): `(pa_val, e_pa)` where `pa_val` is the position angle in degrees and `e_pa` is its uncertainty.
