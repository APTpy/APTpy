"""Fixed-origin simplification of APAV's power-law family; doi:10.21105/joss.04862."""
import hashlib
import json
import math
import numpy as np
from scipy.optimize import minimize, minimize_scalar

REFERENCE = 'https://doi.org/10.21105/joss.04862'

def load_project(path):
    raw = path.read_bytes()
    project = json.loads(raw)
    spectrum = project.get('spectrum_cache') or {}
    x = np.asarray(spectrum.get('mass', []), dtype=float)
    y = np.asarray(spectrum.get('counts', []), dtype=float)
    if x.ndim != 1 or y.ndim != 1 or len(x) < 10 or x.shape != y.shape:
        raise ValueError('Load a project JSON containing matching spectrum_cache.mass and counts arrays.')
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)) or np.any(y < 0):
        raise ValueError('Masses and counts must be finite, and counts cannot be negative.')
    steps = np.diff(x)
    if np.any(steps <= 0) or not np.allclose(steps, np.median(steps), rtol=1e-4, atol=1e-9):
        raise ValueError('This module requires increasing, equally spaced mass bins.')
    if not np.allclose(y, np.round(y), atol=1e-6):
        raise ValueError('Poisson fitting requires original integer histogram counts.')
    ranges = (project.get('range_editor') or {}).get('ranges')
    if not isinstance(ranges, list) or not ranges:
        raise ValueError('Load an APTpy project containing range_editor.ranges and a cached spectrum.')
    for r in ranges:
        lo, hi = float(r.get('lower_mz', float('nan'))), float(r.get('upper_mz', float('nan')))
        if not math.isfinite(lo) or not math.isfinite(hi) or lo < 0 or hi <= lo:
            raise ValueError('The project contains invalid peak-range boundaries. Review it in Range File Maker.')
    return project, x, y, hashlib.sha256(raw).hexdigest()

def fit_background(x, y, windows, peak_ranges=(), model_key='power_law'):
    model_names = {
        'power_law': 'Power law',
        'exponential': 'Exponential decay',
        'constant': 'Constant level',
    }
    if model_key not in model_names:
        raise ValueError('Choose Power law, Exponential decay, or Constant level for the general background.')
    if not isinstance(windows, list) or not windows:
        raise ValueError('Add at least two quiet background regions separated in mass.')
    intervals = []
    for pair in windows:
        if not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValueError('Each region needs lower and upper mass boundaries.')
        lo, hi = map(float, pair)
        if not math.isfinite(lo) or not math.isfinite(hi) or lo <= 0 or hi <= lo:
            raise ValueError('Background boundaries must be finite, positive and increasing.')
        if lo < x[0] or hi > x[-1]:
            raise ValueError('Keep background regions within the measured mass range.')
        intervals.append([lo, hi])
    merged = []
    for lo, hi in sorted(intervals):
        if merged and lo <= merged[-1][1]: merged[-1][1] = max(hi, merged[-1][1])
        else: merged.append([lo, hi])
    if len(merged) < 2:
        raise ValueError('Use at least two separate quiet regions to estimate the decay.')
    eligible = x > 0
    for r in peak_ranges:
        eligible &= ~((x >= float(r['lower_mz'])) & (x <= float(r['upper_mz'])))
    mask = np.zeros(len(x), dtype=bool)
    for lo, hi in merged: mask |= (x >= lo) & (x < hi)
    excluded = int(np.sum(mask & ~eligible))
    mask &= eligible
    if mask.sum() < 30 or np.sum(y[mask]) <= 0:
        raise ValueError('Select at least 30 bins containing some counts.')
    for lo, hi in merged:
        if np.sum((x >= lo) & (x < hi) & eligible) < 5:
            raise ValueError('Each background region must contain at least five bins outside existing peak ranges.')
    xf, yf = x[mask], y[mask]
    total = float(yf.sum())
    pivot = float(np.exp(np.mean(np.log(xf))))
    if model_key == 'power_law':
        log_shape_fit = lambda p: -p * np.log(xf / pivot)
        bounds = (0., 5.)
        parameter_name = 'p'
    elif model_key == 'exponential':
        span = max(float(xf.max() - xf.min()), float(np.median(np.diff(x))))
        log_shape_fit = lambda rate: -rate * (xf - pivot)
        bounds = (0., 30. / span)
        parameter_name = 'decay_rate_per_Da'
    else:
        log_shape_fit = None
        bounds = None
        parameter_name = None

    def expected_from_log_shape(log_shape):
        log_shape = np.asarray(log_shape, dtype=float)
        log_shape -= np.max(log_shape)
        q = np.exp(log_shape)
        return total * q / q.sum()

    if model_key == 'constant':
        fitted_value = total / int(mask.sum())
        bg = np.full_like(x, fitted_value, dtype=float)
        parameters = {'counts_per_bin': float(fitted_value)}
        equation = 'B(x) = c'
        dof = int(mask.sum()) - 1
    else:
        def profile(value):
            mu = expected_from_log_shape(log_shape_fit(value))
            return float(np.sum(mu - yf * np.log(mu)))
        opt = minimize_scalar(profile, bounds=bounds, method='bounded', options={'xatol':1e-9})
        if not opt.success:
            raise ValueError('The selected background model did not converge. Review the fitting regions.')
        fitted_value = float(opt.x)
        mu_fit = expected_from_log_shape(log_shape_fit(fitted_value))
        if model_key == 'power_law':
            log_shape_all = np.full_like(x, -745., dtype=float)
            positive = x > 0
            log_shape_all[positive] = -fitted_value * np.log(x[positive] / pivot)
            log_shape_fit_max = float(np.max(log_shape_fit(fitted_value)))
            bg = total * np.exp(np.clip(log_shape_all - log_shape_fit_max, -745, 700)) / np.exp(log_shape_fit(fitted_value) - log_shape_fit_max).sum()
            level = float(total / np.exp(log_shape_fit(fitted_value)).sum())
            coefficient = float(level * pivot**fitted_value)
            parameters = {'A': coefficient, 'p': fitted_value, 'x0': 0., 'pivot_mz': pivot, 'counts_at_pivot': level}
            equation = 'B(x) = A × x^(−p)'
        else:
            log_fit = log_shape_fit(fitted_value)
            log_fit_max = float(np.max(log_fit))
            log_all = -fitted_value * (x - pivot)
            norm = float(np.exp(log_fit - log_fit_max).sum())
            bg = total * np.exp(np.clip(log_all - log_fit_max, -745, 700)) / norm
            counts_at_pivot = float(total * math.exp(-log_fit_max) / norm) if log_fit_max < 700 else 0.
            parameters = {'decay_rate_per_Da': fitted_value, 'pivot_mz': pivot, 'counts_at_pivot': counts_at_pivot}
            equation = 'B(x) = C × exp[−k(x − pivot)]'
        dof = int(mask.sum()) - 2
    if not np.all(np.isfinite(bg)) or np.any(bg <= 0):
        raise ValueError('The selected model produced invalid background values. Try another model or adjust the fitting regions.')
    mu = bg[mask]
    dof = max(1, dof)
    reduced = float(np.sum((yf - mu)**2 / mu)) / dof
    terms = np.array(mu - yf)
    nz = yf > 0
    terms[nz] += yf[nz] * np.log(yf[nz] / mu[nz])
    warnings = []
    if model_key == 'power_law' and (fitted_value < .01 or fitted_value > 4.99):
        warnings.append('Decay exponent is near its allowed boundary (0–5). The selected regions may not support a decreasing power law.')
    if model_key == 'exponential' and fitted_value > .98 * bounds[1]:
        warnings.append('The exponential decay rate is near its allowed boundary. Review the selected background regions and compare another model.')
    if reduced > 1.5:
        warnings.append(f'Selected regions show more variation than this Poisson {model_names[model_key].lower()} model predicts. Check for peaks, tails or changes in background shape.')
    window_results = []
    for lo, hi in merged:
        m = (x >= lo) & (x < hi) & eligible
        observed, expected = float(y[m].sum()), float(bg[m].sum())
        window_results.append({'lower_mz':lo,'upper_mz':hi,'bins':int(m.sum()),'mean_counts':float(y[m].mean()),'observed_counts':observed,'expected_counts':expected,'standardized_total_residual':(observed - expected) / math.sqrt(expected) if expected > 0 else 0.})
    if any(abs(w['standardized_total_residual']) > 3 for w in window_results):
        warnings.append('At least one background region differs from its predicted total by more than three Poisson standard deviations. Review the regions and model.')
    method = {'power_law':'power_law_fixed_origin','exponential':'exponential_decay_poisson','constant':'constant_poisson'}[model_key]
    return {'method':method,'model_key':model_key,'model_label':model_names[model_key], 'equation':equation+' (counts per mass bin)',
        'reference':REFERENCE if model_key == 'power_law' else None,'parameters':parameters,
        'bin_width_mz':float(np.median(np.diff(x))),'fit_domain':[float(xf.min()),float(xf.max())],
        'windows':window_results,'fit_bins':int(mask.sum()),'pearson_per_dof':reduced,
        'excluded_peak_bins':excluded,'peak_range_count':len(peak_ranges),
        'poisson_deviance':float(2*terms.sum()),'degrees_of_freedom':dof,
        'warnings':warnings,'status':'review_required' if warnings else 'no_flag_in_selected_windows',
        'background_counts':bg.tolist(),
        'limitations':['This fitted global background describes the selected model and fitting regions; it does not separately model thermal tails, overlapping peaks or unresolved species.',
            'Extrapolation outside selected regions may be unreliable; fit quality within selected regions does not establish the background beneath peaks.',
            'No background subtraction or isotope-composition changes are applied.']}
