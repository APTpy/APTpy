"""Conservative, user-reviewed mass-axis check for APTpy EPOS data.

This changes only the m/q float in a NEW EPOS copy; all spatial/event metadata
remain byte-identical. This is post-export alignment, not a TOF/bowl correction.
"""
import os
from pathlib import Path

import numpy as np


RECORD_SIZE = 44


def reference_lines(source):
    """One line per isolated peak: label, expected m/z, search half-width."""
    result = []
    for line in source.splitlines():
        if not line.strip():
            continue
        parts = [p.strip() for p in line.split(',')]
        if len(parts) != 3 or not parts[0]:
            raise ValueError('Enter one reference per line: label, expected m/z, search half-width.')
        expected, width = map(float, parts[1:])
        if not np.isfinite([expected, width]).all() or expected <= 0 or not 0.005 <= width <= 0.25:
            raise ValueError('Expected m/z must be positive; search half-width must be 0.005–0.25 Da.')
        result.append((parts[0], expected, width))
    if len(result) < 2 or len({r[1] for r in result}) != len(result):
        raise ValueError('Select at least two distinct, isolated reference peaks.')
    if max(r[1] for r in result) - min(r[1] for r in result) < 5:
        raise ValueError('Reference peaks must span at least 5 Da to fit an axis correction.')
    return result


def inspect_peaks(mass, counts, references):
    x, y = np.asarray(mass, float), np.asarray(counts, float)
    if x.ndim != 1 or len(x) < 3 or len(x) != len(y) or np.any(np.diff(x) <= 0):
        raise ValueError('Load a valid mass histogram before checking calibration.')
    rows = []
    for label, expected, width in references:
        mask = (x >= expected - width) & (x <= expected + width)
        local_x, local_y = x[mask], y[mask]
        if len(local_x) < 5:
            raise ValueError(f'{label}: increase the plot span or decrease its bin width.')
        base = float(np.percentile(local_y, 20))
        height = float(local_y.max() - base)
        if height < 8 or local_y.sum() < 30:
            raise ValueError(f'{label}: too few counts above background for a reliable centre.')
        core = np.clip(local_y - base, 0, None)
        core[core < 0.65 * height] = 0
        centre = float(np.average(local_x, weights=core))
        rows.append({'label': label, 'expected': expected, 'observed': centre,
                     'delta': expected - centre, 'height': height, 'search_width': width})
    return rows, fit_peak_rows(rows)


def inspect_clicked_peaks(mass, counts, selections):
    """Measure only the small neighbourhood of each explicitly clicked peak."""
    x, y = np.asarray(mass, float), np.asarray(counts, float)
    if x.ndim != 1 or len(x) < 3 or len(x) != len(y) or np.any(np.diff(x) <= 0):
        raise ValueError('Load a valid mass histogram before checking calibration.')
    if len(selections) < 2:
        raise ValueError('Click and confirm at least two isolated reference peaks.')
    rows = []
    bin_width = float(np.median(np.diff(x)))
    for selected in selections:
        clicked, expected = float(selected['clicked']), float(selected['expected'])
        if abs(clicked - expected) > .25:
            raise ValueError('Clicked peak is too far from its proposed ion identity.')
        width = max(.025, min(.06, 3 * bin_width))
        mask = (x >= clicked - width) & (x <= clicked + width)
        local_x, local_y = x[mask], y[mask]
        if len(local_x) < 5:
            raise ValueError('Decrease the spectrum bin width to resolve the clicked reference.')
        baseline = float(np.percentile(local_y, 20))
        height = float(local_y.max() - baseline)
        if height < 8 or local_y.sum() < 30:
            raise ValueError(f"{selected['label']}: too few counts for an isolated reference peak.")
        core = np.clip(local_y - baseline, 0, None)
        core[core < .65 * height] = 0
        centre = float(np.average(local_x, weights=core))
        if abs(centre - clicked) > max(.015, 2 * bin_width):
            raise ValueError(f"{selected['label']}: the clicked point is not near the peak top.")
        rows.append({'label': selected['label'], 'expected': expected,
                     'observed': centre, 'delta': expected - centre,
                     'height': height, 'clicked': clicked})
    return rows, fit_peak_rows(rows)


def fit_peak_rows(rows):
    if len(rows) < 2 or len({r['expected'] for r in rows}) != len(rows):
        raise ValueError('Select at least two distinct reference peaks.')
    if max(r['expected'] for r in rows) - min(r['expected'] for r in rows) < 5:
        raise ValueError('Reference peaks must span at least 5 Da to fit an axis correction.')
    obs = np.array([r['observed'] for r in rows])
    true = np.array([r['expected'] for r in rows])
    # A two-parameter correction is intentionally not fitted to one reference.
    slope, intercept = np.polyfit(obs, true, 1)
    residual = true - (slope * obs + intercept)
    if slope <= 0 or np.max(np.abs(residual)) > 0.035:
        raise ValueError('Reference shifts disagree (>0.035 Da). Check peak identity and calibration first.')
    if not 0.999 <= slope <= 1.001 or abs(intercept) > 0.2:
        raise ValueError('Correction is too large for this small post-export alignment.')
    return {'slope': float(slope), 'intercept': float(intercept),
            'max_residual': float(max(abs(residual)))}


def calibrated_copy(epos_path, destination, fit, *, chunk_records=500_000):
    original, target = Path(epos_path).resolve(), Path(destination).absolute()
    if original == target or target.exists():
        raise FileExistsError('Choose a new EPOS output path; the original is never overwritten.')
    if not original.is_file() or original.stat().st_size % RECORD_SIZE:
        raise ValueError('Source is not a standard 44-byte-record EPOS file.')
    if not target.parent.is_dir():
        raise FileNotFoundError('Output folder does not exist.')
    slope, intercept = float(fit['slope']), float(fit['intercept'])
    if not (0.999 <= slope <= 1.001 and abs(intercept) <= 0.2):
        raise ValueError('Calibration parameters outside safety limits.')
    temporary = target.with_name(target.name + '.partial')
    try:
        with original.open('rb') as source, temporary.open('xb') as output:
            while block := source.read(chunk_records * RECORD_SIZE):
                data = bytearray(block)
                masses = np.ndarray((len(data) // RECORD_SIZE,), dtype='>f4',
                                    buffer=data, offset=12, strides=(RECORD_SIZE,))
                if not np.isfinite(masses).all() or np.any(masses <= 0):
                    raise ValueError('EPOS contains invalid mass values.')
                corrected = slope * masses.astype('f8') + intercept
                if not np.isfinite(corrected).all() or np.any(corrected <= 0):
                    raise ValueError('Calibration produces invalid mass values.')
                masses[:] = corrected
                output.write(data)
            output.flush()
            os.fsync(output.fileno())
        # Atomic no-clobber publication in the same directory.
        os.link(temporary, target)
    finally:
        if temporary.exists():
            temporary.unlink()
    return target
