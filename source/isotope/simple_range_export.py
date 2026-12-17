"""Explicit, single-ion RRNG for visualization; isotope fit stays untouched."""
import copy
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'ranges'))
from range_formats import selected_ions, write_export


def key(ion):
    return (tuple(sorted(ion['formula'].items())), ion['charge'])


def choices(range_row):
    # Match the half-open integration windows used by the deconvolution module.
    return [ion for ion in selected_ions(range_row)
            if range_row['lower_mz'] <= ion.get('exact_mz', -1) < range_row['upper_mz']]


def valid_selection(project, range_id, assignment):
    if not isinstance(assignment, dict):
        raise ValueError('Choose an ion for the range.')
    rows = [r for r in project['range_editor']['ranges'] if r.get('id') == range_id]
    if len(rows) != 1:
        raise ValueError('The selected range changed. Rerun deconvolution.')
    options = choices(rows[0])
    if len(options) < 2 or not any(key(c) == key(assignment) for c in options):
        raise ValueError('This ion is not a checked candidate for this shared range.')
    return True


def export(project_path, project):
    analysis = project.get('isotope_deconvolution') or {}
    if not analysis or analysis.get('stale'):
        raise ValueError('Rerun deconvolution after editing ranges before exporting.')
    saved = project.get('simple_range_choices') or {}
    rows = copy.deepcopy(project['range_editor']['ranges'])
    for number, row in enumerate(sorted(rows, key=lambda r: r['lower_mz']), 1):
        options = choices(row)
        if not options:
            raise ValueError(f'Range {number} has no selected ion. Assign one before exporting a simple .rrng.')
        if len(options) > 1:
            chosen = saved.get(row.get('id'))
            if chosen is None:
                raise ValueError(f'Choose one ion for shared Range {number} before exporting.')
            valid_selection(project, row.get('id'), chosen)
            options = [c for c in options if key(c) == key(chosen)]
            if len(options) != 1:
                raise ValueError(f'Range {number} does not resolve to exactly one ion.')
        # The range writer uses explicit checked states; change only the export copy.
        if isinstance(row.get('ion_candidates'), list):
            selected = key(options[0])
            for candidate in row['ion_candidates']:
                candidate['selected'] = (candidate.get('selected') is True
                                         and key(candidate) == selected
                                         and row['lower_mz'] <= candidate.get('exact_mz', -1) < row['upper_mz'])
        row['ions'] = options
    result = write_export(project_path, rows, 'rrng')
    if result['unresolved_range_count']:
        Path(result['path']).unlink(missing_ok=True)
        raise ValueError('An unresolved range remains; no simple .rrng was saved.')
    return result
