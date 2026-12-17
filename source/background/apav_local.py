"""Adapter to the installed APAV Background API; no local fitting model lives here.

APAV 1.4.0 writes apav.log beside its installed package on import. That
directory may be read-only, so only its logger import is redirected to the
ordinary Python logger. APAV's Background and PowerLawShiftModel are unchanged.
"""
import logging
import sys
import types

import numpy as np

if 'apav.utils.logging' not in sys.modules:
    logging_module = types.ModuleType('apav.utils.logging')
    logging_module.log = logging.getLogger('apav')
    sys.modules['apav.utils.logging'] = logging_module

from apav.analysis import Background
from apav.analysis.models import PowerLawShiftModel
from lmfit.models import ConstantModel, ExponentialModel, LinearModel


LOCAL_MODELS = {
    'shifted_power_law': ('Shifted power law', PowerLawShiftModel),
    'exponential': ('Exponential decay', ExponentialModel),
    'constant': ('Constant level', ConstantModel),
    'linear': ('Linear baseline', LinearModel),
    'manual_constant': ('Manual total level', None),
}

def fit_apav_local(x, counts, general, ranges, fit_window, target_indices, model_key='shifted_power_law', manual_value=None):
    if model_key not in LOCAL_MODELS:
        raise ValueError('Choose Shifted power law, Exponential decay, Constant level, Linear baseline, or Manual total level for the local background.')
    if model_key == 'manual_constant':
        lo = hi = None
        try: manual_value = float(manual_value)
        except (TypeError, ValueError): raise ValueError('Enter the manual total background level in counts per bin.')
        if not np.isfinite(manual_value) or manual_value < 0:
            raise ValueError('The manual total background level must be finite and at least zero counts per bin.')
    else:
        if not isinstance(fit_window, list) or len(fit_window) != 2:
            raise ValueError('Drag a local fitting region on the spectrum.')
        lo, hi = map(float, fit_window)
        if not np.isfinite([lo, hi]).all() or not (0 < lo < hi <= x[-1]):
            raise ValueError('Select a finite fitting region inside the measured spectrum.')
    if not isinstance(target_indices, list) or not target_indices or any(
        type(i) is not int or i < 0 or i >= len(ranges) for i in target_indices
    ) or len(set(target_indices)) != len(target_indices):
        raise ValueError('Choose a valid target peak range.')
    if model_key != 'manual_constant' and (lo < x[0] or any(float(ranges[i]['lower_mz']) < hi for i in target_indices)):
        raise ValueError('The fitting region must end before the target range starts.')
    general = np.asarray(general, dtype=float)
    if general.shape != x.shape:
        raise ValueError('Fit general background before fitting a local background.')
    corrected = np.asarray(counts, dtype=float) - general
    # APAV first noise-corrects the spectrum, then fits Background objects to
    # that corrected histogram. The current general fit supplies that baseline.
    model_label, model_factory = LOCAL_MODELS[model_key]
    fitted = None
    background = None
    if model_key != 'manual_constant':
        background = Background((lo, hi), model=model_factory())
        try:
            background.fit(np.asarray(x, dtype=float), corrected)
        except Exception as exc:
            raise ValueError(f'APAV could not fit this region: {exc}') from exc
        fitted = background.fit_results
        if not fitted.success:
            raise ValueError('APAV reported that the local background fit did not converge.')

    curve = np.zeros_like(x, dtype=float)
    inside = ((x >= lo) & (x < hi)) if lo is not None else np.zeros_like(x, dtype=bool)
    targets = []
    extra = np.zeros_like(x, dtype=float)
    if background is not None:
        curve[inside] = background.eval(x[inside].copy())
    for i in target_indices:
        r = ranges[i]
        mask = (x >= float(r['lower_mz'])) & (x < float(r['upper_mz']))
        if not mask.any():
            raise ValueError('The target range contains no spectrum bins.')
        if model_key == 'manual_constant':
            tail = np.full(int(mask.sum()), manual_value, dtype=float)
            adjustment = tail - general[mask]
        else:
            tail = np.asarray(background.eval(x[mask].copy()), dtype=float)
            if not np.isfinite(tail).all() or np.any(tail < 0):
                raise ValueError('APAV produced an invalid extrapolation for the target range.')
            adjustment = tail
        curve[mask] = adjustment
        extra[mask] = adjustment
        observed = float(np.sum(counts[mask]))
        base = float(np.sum(general[mask]))
        additional = float(np.sum(adjustment))
        targets.append({'range_index':i, 'range_id':r.get('id'),
                        'lower_mz':float(r['lower_mz']), 'upper_mz':float(r['upper_mz']),
                        'manual_total_level_counts_per_bin':manual_value if model_key == 'manual_constant' else None,
                        'observed_counts':observed, 'general_counts':base,
                        'additional_local_counts':additional,
                        'net_estimated_counts':observed-base-additional})

    values = ({'manual_total_level_counts_per_bin':float(manual_value)} if model_key == 'manual_constant'
              else {k:float(v) for k,v in fitted.best_values.items()})
    warnings = []
    if any(t['net_estimated_counts'] < 0 for t in targets):
        warnings.append('The estimated background exceeds observed counts in a target range; review the fit.')
    return {'method':('Manual_Total_Level' if model_key == 'manual_constant' else 'APAV_Background_'+model_factory.__name__), 'model_key':model_key, 'model_label':model_label, 'apav_version':'1.4.0' if fitted is not None else None,
            'fit_window':[lo, hi] if lo is not None else None, 'manual_value':float(manual_value) if model_key == 'manual_constant' else None,
            'parameters':values, 'fit_bins':int(inside.sum()),
            'reduced_chi_square':float(fitted.redchi) if fitted is not None else None, 'target_indices':target_indices,
            'targets':targets, 'warnings':warnings,
            'fit_curve_counts':curve.tolist(), 'local_background_counts':extra.tolist()}
