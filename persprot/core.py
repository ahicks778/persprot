import numpy as np
import astropy.units as u
import astropy.table as table
from astropy.utils.data import download_file
from astropy.coordinates import Angle

_LVDB_CACHE = {}

def _get_lvdb(version=None):
    """Downloads and caches the unified Local Volume Database table for a given release tag."""
    if version is None:
        try:
            version_url = 'https://raw.githubusercontent.com/apace7/local_volume_database/main/code/release_version.txt'
            version_num = str(table.Table.read(version_url, format='ascii.fast_no_header')['col1'][0]).strip()
        except Exception as e:
            raise RuntimeError(f"Could not determine latest Local Volume Database version: {e}")
    else:
        version_num = str(version).strip()
        if not version_num.startswith('v'):
            version_num = f"v{version_num}"

    if version_num not in _LVDB_CACHE:
        print(f"Connecting to Local Volume Database (LVDB) release {version_num}...")
        try:
            csv_url = f'https://github.com/apace7/local_volume_database/releases/download/{version_num}/comb_all.csv'
            local_path = download_file(csv_url, cache=True)

            lvdb_table = table.Table.read(local_path, format='csv')
            lvdb_table['key_lower'] = [str(x).strip().lower() for x in lvdb_table['key']]
            _LVDB_CACHE[version_num] = lvdb_table
        except Exception as e:
            raise RuntimeError(f"Could not load Local Volume Database release '{version_num}': {e}")

    return _LVDB_CACHE[version_num]


def _is_missing_db_val(val):
    """Checks for None, masked Astropy Table entries, or NaNs."""
    if val is None or np.ma.is_masked(val):
        return True
    try:
        return bool(np.isnan(float(val)))
    except (TypeError, ValueError):
        return True


def _db_quantity(row, col, unit, system_name, param):
    """Reads a required column from an LVDB row, raising a clear error if it is missing."""
    if col not in row.colnames or _is_missing_db_val(row[col]):
        raise ValueError(
            f"The Local Volume Database has no '{col}' value for '{system_name}'. "
            f"Pass '{param}' explicitly as an astropy Quantity (e.g. {param}=... * u.{unit})."
        )
    return float(row[col]) * unit


def _parse_err(err, default_unit):
    if err is None:
        return (0.0 * default_unit, 0.0 * default_unit, False)
    if isinstance(err, list):
        err = u.Quantity(err)
    try:
        if len(err) == 2:
            return (np.abs(err[0]).to(default_unit), np.abs(err[1]).to(default_unit), True)
    except TypeError:
        pass
    return (np.abs(err).to(default_unit), np.abs(err).to(default_unit), False)


def _safe_db_err(em, ep, unit):
    if _is_missing_db_val(em) or _is_missing_db_val(ep):
        return None
    return [float(em) * unit, float(ep) * unit]


def _get_db_corr(row):
    """Safely extracts pmra_pmdec_corr from an LVDB row, defaulting to 0.0 if missing."""
    if 'pmra_pmdec_corr' in row.colnames and not _is_missing_db_val(row['pmra_pmdec_corr']):
        return float(row['pmra_pmdec_corr'])
    return 0.0


def _validate_corr(corr):
    if corr is None:
        return 0.0
    if isinstance(corr, u.Quantity):
        corr = corr.to_value(u.dimensionless_unscaled)
    corr_arr = np.asarray(corr, dtype=float)
    if np.any((corr_arr < -1.0) | (corr_arr > 1.0)):
        raise ValueError("'pmra_pmdec_corr' must lie within [-1, 1].")
    return corr_arr if corr_arr.ndim > 0 else float(corr_arr)


def _ensure_quantity(val, expected_physical_types, name):
    if not isinstance(val, u.Quantity):
        raise TypeError(f"'{name}' must be an astropy Quantity (e.g., {val} * u.mas/u.yr).")
    if val.unit.physical_type not in expected_physical_types:
        raise u.UnitsError(f"'{name}' has physical type '{val.unit.physical_type}', expected {expected_physical_types}.")
    return val


def pgrad(system_name=None, pmra=None, pmdec=None, rh=None, D=None,
          e_pmra=None, e_pmdec=None, e_rh=None, e_D=None,
          pmra_pmdec_corr=None, scale_unit='rh', lvdb_version=None, verbose=True):
    """Calculates physical perspective gradient magnitude and Position Angle."""

    if system_name is None:
        if any(param is None for param in (pmra, pmdec, rh, D)):
            raise ValueError(
                "You must provide a 'system_name' to fetch missing parameters from the database, "
                "or provide all parameters (pmra, pmdec, rh, D) manually."
            )
        system_name_label = "Custom System"
    else:
        system_name_label = system_name

    sources = {"pmra": "User Input", "pmdec": "User Input", "rh": "User Input", "D": "User Input"}

    ## Database Lookup
    if system_name is not None and any(param is None for param in (pmra, pmdec, rh, D, pmra_pmdec_corr)):
        lvdb = _get_lvdb(version=lvdb_version)
        match_idx = np.where(lvdb['key_lower'] == system_name.strip().lower())[0]
        if len(match_idx) == 0:
            raise ValueError(f"System '{system_name}' not found in the Local Volume Database.")
        row = lvdb[match_idx[0]]

        if pmra is None:
            pmra = _db_quantity(row, 'pmra', u.mas / u.yr, system_name, 'pmra')
            e_pmra = _safe_db_err(row['pmra_em'], row['pmra_ep'], u.mas/u.yr)
            sources["pmra"] = "LVDB"

        if pmdec is None:
            pmdec = _db_quantity(row, 'pmdec', u.mas / u.yr, system_name, 'pmdec')
            e_pmdec = _safe_db_err(row['pmdec_em'], row['pmdec_ep'], u.mas/u.yr)
            sources["pmdec"] = "LVDB"

        if pmra_pmdec_corr is None:
            pmra_pmdec_corr = _get_db_corr(row)

        if rh is None:
            if not _is_missing_db_val(row['rhalf']):
                rh = float(row['rhalf']) * u.arcmin
                e_rh = _safe_db_err(row['rhalf_em'], row['rhalf_ep'], u.arcmin)
                sources["rh"] = "LVDB (Angular)"
            elif 'rhalf_physical' in row.colnames and not _is_missing_db_val(row['rhalf_physical']):
                rh = float(row['rhalf_physical']) * u.pc
                e_rh = _safe_db_err(row['rhalf_physical_em'], row['rhalf_physical_ep'], u.pc)
                sources["rh"] = "LVDB (Physical)"
            else:
                raise ValueError(
                    f"The Local Volume Database has no 'rhalf' or 'rhalf_physical' value for '{system_name}'. "
                    "Pass 'rh' explicitly as an astropy Quantity (e.g. rh=... * u.arcmin)."
                )

        if D is None:
            D = _db_quantity(row, 'distance', u.kpc, system_name, 'D')
            e_D = _safe_db_err(row['distance_em'], row['distance_ep'], u.kpc)
            sources["D"] = "LVDB"

    rho_pm = _validate_corr(pmra_pmdec_corr)
    pmra = _ensure_quantity(pmra, ['angular speed'], 'pmra').to(u.mas/u.yr)
    pmdec = _ensure_quantity(pmdec, ['angular speed'], 'pmdec').to(u.mas/u.yr)
    rh = _ensure_quantity(rh, ['length', 'angle'], 'rh')
    D = _ensure_quantity(D, ['length'], 'D').to(u.kpc)
    b_line = rh if scale_unit == 'rh' else _ensure_quantity(scale_unit, ['length', 'angle'], 'scale_unit')

    ## Perspective Gradient Calculation (Equation 11)
    b_is_length = (b_line.unit.physical_type == 'length')
    pmt = np.hypot(pmra, pmdec)
    raw_result = (b_line * pmt) if b_is_length else (b_line * D * pmt)
    val = raw_result.to(u.km / u.s, equivalencies=u.dimensionless_angles())
    pa = (0.0 * u.deg) if pmt.value == 0 else (np.arctan2(pmra, pmdec).to(u.deg)) % (360.0 * u.deg)

    el_pmra, eu_pmra, asym_pmra = _parse_err(e_pmra, pmra.unit)
    el_pmdec, eu_pmdec, asym_pmdec = _parse_err(e_pmdec, pmdec.unit)
    el_rh, eu_rh, asym_rh = _parse_err(e_rh, rh.unit)
    el_D, eu_D, asym_D = _parse_err(e_D, D.unit)

    el_b = el_rh if scale_unit == 'rh' else 0.0 * b_line.unit
    eu_b = eu_rh if scale_unit == 'rh' else 0.0 * b_line.unit

    if pmt.value != 0:
        var_el_pmt = np.maximum(
            (pmra * el_pmra)**2 + (pmdec * el_pmdec)**2 + 2.0 * rho_pm * pmra * pmdec * el_pmra * el_pmdec,
            0.0 * pmra.unit**4
        )
        var_eu_pmt = np.maximum(
            (pmra * eu_pmra)**2 + (pmdec * eu_pmdec)**2 + 2.0 * rho_pm * pmra * pmdec * eu_pmra * eu_pmdec,
            0.0 * pmra.unit**4
        )
        el_pmt = np.sqrt(var_el_pmt) / pmt
        eu_pmt = np.sqrt(var_eu_pmt) / pmt

        var_el_pa = np.maximum(
            (pmdec * el_pmra)**2 + (pmra * el_pmdec)**2 - 2.0 * rho_pm * pmra * pmdec * el_pmra * el_pmdec,
            0.0 * pmra.unit**4
        )
        var_eu_pa = np.maximum(
            (pmdec * eu_pmra)**2 + (pmra * eu_pmdec)**2 - 2.0 * rho_pm * pmra * pmdec * eu_pmra * eu_pmdec,
            0.0 * pmra.unit**4
        )
        el_pa = (np.sqrt(var_el_pa) / (pmt**2) * u.rad).to(u.deg)
        eu_pa = (np.sqrt(var_eu_pa) / (pmt**2) * u.rad).to(u.deg)
    else:
        el_pmt, eu_pmt, el_pa, eu_pa = 0*pmra.unit, 0*pmra.unit, 0*u.deg, 0*u.deg

    if b_is_length:
        el_val = val * np.sqrt((el_b/b_line)**2 + (el_pmt/pmt)**2)
        eu_val = val * np.sqrt((eu_b/b_line)**2 + (eu_pmt/pmt)**2)
    else:
        el_val = val * np.sqrt((el_b/b_line)**2 + (el_D/D)**2 + (el_pmt/pmt)**2)
        eu_val = val * np.sqrt((eu_b/b_line)**2 + (eu_D/D)**2 + (eu_pmt/pmt)**2)

    has_asym = any([asym_pmra, asym_pmdec, asym_rh if scale_unit=='rh' else False, asym_D if not b_is_length else False])

    if verbose:
        print(f"\n=== Gradient Results for {system_name_label} ===")
        print(f"Gradient: {val.value:.3f} km/s. Position Angle: {pa.value:.1f} deg")

    return ((val, (el_val, eu_val)), (pa, (el_pa, eu_pa))) if has_asym else ((val, eu_val), (pa, eu_pa))


def pcorr_values(RA, DEC, RA0=None, DEC0=None, system_name=None, pmra=None, pmdec=None, D=None,
                 e_pmra=None, e_pmdec=None, e_D=None, pmra_pmdec_corr=None,
                 lvdb_version=None, return_cov=False, verbose=True):
    """
    Calculates perspective rotation bias (delta_p) and error for specific stars.
    If return_cov=True, returns the full N x N star-to-star covariance matrix (in km^2/s^2)
    induced by the shared systemic parameters instead of the 1D diagonal uncertainties.
    """

    ## Database Lookup
    if system_name is not None and any(p is None for p in (RA0, DEC0, pmra, pmdec, D, pmra_pmdec_corr)):
        lvdb = _get_lvdb(version=lvdb_version)
        idx = np.where(lvdb['key_lower'] == system_name.strip().lower())[0]
        if len(idx) == 0:
            raise ValueError(f"System '{system_name}' not found.")
        row = lvdb[idx[0]]

        if RA0 is None:
            RA0 = _db_quantity(row, 'ra', u.deg, system_name, 'RA0')
        if DEC0 is None:
            DEC0 = _db_quantity(row, 'dec', u.deg, system_name, 'DEC0')

        # Database uncertainties are only attached to values that also came from the database,
        # so a user-supplied pmra/pmdec/D without an error is treated as exact (matches pgrad).
        if pmra is None:
            pmra = _db_quantity(row, 'pmra', u.mas / u.yr, system_name, 'pmra')
            if e_pmra is None:
                e_pmra = _safe_db_err(row['pmra_em'], row['pmra_ep'], u.mas / u.yr)
        if pmdec is None:
            pmdec = _db_quantity(row, 'pmdec', u.mas / u.yr, system_name, 'pmdec')
            if e_pmdec is None:
                e_pmdec = _safe_db_err(row['pmdec_em'], row['pmdec_ep'], u.mas / u.yr)
        if D is None:
            D = _db_quantity(row, 'distance', u.kpc, system_name, 'D')
            if e_D is None:
                e_D = _safe_db_err(row['distance_em'], row['distance_ep'], u.kpc)
        if pmra_pmdec_corr is None:
            pmra_pmdec_corr = _get_db_corr(row)

    rho_pm = _validate_corr(pmra_pmdec_corr)
    RA = _ensure_quantity(RA, ['angle'], 'RA').to(u.deg)
    DEC = _ensure_quantity(DEC, ['angle'], 'DEC').to(u.deg)
    RA0 = _ensure_quantity(RA0, ['angle'], 'RA0').to(u.deg)
    DEC0 = _ensure_quantity(DEC0, ['angle'], 'DEC0').to(u.deg)
    pmra = _ensure_quantity(pmra, ['angular speed'], 'pmra').to(u.mas/u.yr)
    pmdec = _ensure_quantity(pmdec, ['angular speed'], 'pmdec').to(u.mas/u.yr)
    D = _ensure_quantity(D, ['length'], 'D').to(u.kpc)

    ## BIAS CALCULATION (Equations 8 & 9)
    # Wrap the RA offset into [-180, 180) deg so systems near RA = 0 are handled correctly
    delta_alpha = u.Quantity(Angle(RA - RA0).wrap_at(180 * u.deg)).to(u.deg)
    delta_delta = DEC - DEC0
    delta_alpha_star = delta_alpha * np.cos(DEC0.to(u.rad))

    # Kinematic term has units of [angular velocity * angle]
    kinematic_term = (pmra * delta_alpha_star) + (pmdec * delta_delta)
    raw_delta_p = D * kinematic_term

    # Convert exactly using astropy's dimensionless angles equivalency
    delta_p = raw_delta_p.to(u.km / u.s, equivalencies=u.dimensionless_angles())

    has_errors = any(e is not None for e in (e_pmra, e_pmdec, e_D))

    if has_errors:
        el_p, eu_p, _ = _parse_err(e_pmra, pmra.unit)
        el_d, eu_d, _ = _parse_err(e_pmdec, pmdec.unit)
        el_D, eu_D, _ = _parse_err(e_D, D.unit)

        sigma_pmra = 0.5 * (el_p + eu_p)
        sigma_pmdec = 0.5 * (el_d + eu_d)
        sigma_D = 0.5 * (el_D + eu_D)

        if return_cov:
            k_1d = np.atleast_1d(kinematic_term)
            da_1d = np.atleast_1d(delta_alpha_star)
            dd_1d = np.atleast_1d(delta_delta)

            cov_raw = (
                (sigma_D**2) * np.outer(k_1d, k_1d)
                + (D**2) * (sigma_pmra**2) * np.outer(da_1d, da_1d)
                + (D**2) * (sigma_pmdec**2) * np.outer(dd_1d, dd_1d)
                + rho_pm * (D**2) * sigma_pmra * sigma_pmdec * (
                    np.outer(da_1d, dd_1d) + np.outer(dd_1d, da_1d)
                )
            )
            cov_dp = cov_raw.to((u.km / u.s)**2, equivalencies=u.dimensionless_angles())
        else:
            term1 = (sigma_D**2) * (kinematic_term**2)
            term2 = (D**2) * (delta_alpha_star**2) * (sigma_pmra**2)
            term3 = (D**2) * (delta_delta**2) * (sigma_pmdec**2)
            term4 = 2.0 * rho_pm * (D**2) * delta_alpha_star * delta_delta * sigma_pmra * sigma_pmdec

            var_dp = np.maximum(term1 + term2 + term3 + term4, 0.0 * raw_delta_p.unit**2)
            sigma_dp = np.sqrt(var_dp).to(u.km / u.s, equivalencies=u.dimensionless_angles())
    else:
        n_targets = len(np.atleast_1d(RA))
        if return_cov:
            cov_dp = np.zeros((n_targets, n_targets)) * ((u.km / u.s)**2)
        else:
            sigma_dp = np.zeros_like(delta_p.value) * (u.km / u.s)

    if verbose:
        print(f"Computed {len(np.atleast_1d(RA))} targets. Max correction: {np.max(np.abs(delta_p)):.3f}")

    return (delta_p, cov_dp) if return_cov else (delta_p, sigma_dp)


def pcorr(RA, DEC, v_los, e_v_los=None, RA0=None, DEC0=None, system_name=None,
          pmra=None, pmdec=None, D=None, e_pmra=None, e_pmdec=None, e_D=None,
          pmra_pmdec_corr=None, lvdb_version=None, return_cov=False, verbose=True):
    """
    Corrects radial velocities for perspective rotation.
    If return_cov=True, returns (v_pc, cov_v_pc) where cov_v_pc is the full N x N
    velocity covariance matrix in km^2/s^2.
    """

    v_los = _ensure_quantity(v_los, ['speed'], 'v_los').to(u.km / u.s)

    # Calculate the raw bias array (and 1D error or N x N covariance matrix)
    delta_p, err_or_cov_dp = pcorr_values(
        RA, DEC, RA0, DEC0, system_name, pmra, pmdec,
        D, e_pmra, e_pmdec, e_D,
        pmra_pmdec_corr=pmra_pmdec_corr, lvdb_version=lvdb_version,
        return_cov=return_cov, verbose=False
    )

    # Equation 7: Correcting the LOS velocity
    v_pc = v_los - delta_p

    if return_cov:
        cov_v_pc = err_or_cov_dp.copy()
        if e_v_los is not None:
            e_v_los = _ensure_quantity(e_v_los, ['speed'], 'e_v_los').to(u.km / u.s)
            diag_var = np.broadcast_to(np.atleast_1d(e_v_los)**2, (cov_v_pc.shape[0],))
            cov_v_pc[np.diag_indices_from(cov_v_pc)] += diag_var
        err_out = cov_v_pc
    else:
        if e_v_los is not None:
            e_v_los = _ensure_quantity(e_v_los, ['speed'], 'e_v_los').to(u.km / u.s)
            # Quadrature addition of uncertainties
            err_out = np.sqrt(e_v_los**2 + err_or_cov_dp**2)
        else:
            err_out = err_or_cov_dp

    if verbose:
        print(f"\n=== Perspective Correction Applied for {system_name or 'Custom'} ===")
        print(f"Corrected {len(np.atleast_1d(v_pc))} velocities.")

    return v_pc, err_out