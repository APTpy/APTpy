"""Run EPOS isotope-overlap analysis and report ion, atom, at.% and wt.% totals.

The input project JSON is never modified.  Results are written to a new folder.
"""
from pathlib import Path
import argparse, json
import pandas as pd
from apt_isotope_overlap import build_model, background_for_ranges, analyse, save_tables, formula_text

try:
    import periodictable as pt
except ImportError:
    pt = None

FALLBACK_MASS = {'H': 1.008, 'C': 12.011, 'O': 15.999, 'Al': 26.9815385,
                 'Si': 28.085, 'Mn': 54.938044, 'Fe': 55.845, 'Cr': 51.9961,
                 'Ni': 58.6934, 'Mo': 95.95, 'N': 14.007, 'Ti': 47.867}

def atomic_mass(symbol):
    if pt is not None:
        return float(getattr(pt, symbol).mass)
    if symbol not in FALLBACK_MASS:
        raise KeyError(f'Add an atomic mass for {symbol!r} or install periodictable.')
    return FALLBACK_MASS[symbol]

def composition_tables(result):
    """Return ion totals, elemental atom totals, atomic percent and weight percent."""
    ions = result['species_fit'].copy()
    ions['ion_count'] = ions['fitted_full_pattern_ions'].clip(lower=0)
    atom_rows = []
    for _, row in ions.iterrows():
        ion = result['model']['species'][int(row.name)] if int(row.name) < len(result['model']['species']) else None
        # Match by label/charge because DataFrame indexes are not guaranteed after filtering.
        if ion is None or ion.get('ion_label') != row['ion']:
            ion = next(x for x in result['model']['species']
                       if x['ion_label'] == row['ion'] and int(x['charge']) == int(row['charge']))
        for element, number in ion['formula'].items():
            atom_rows.append({'element': element, 'atom_count': row['ion_count'] * number})
    atoms = pd.DataFrame(atom_rows).groupby('element', as_index=False)['atom_count'].sum()
    atoms['at_percent'] = 100 * atoms['atom_count'] / atoms['atom_count'].sum()
    atoms['mass_contribution'] = atoms.apply(lambda r: r['atom_count'] * atomic_mass(r['element']), axis=1)
    atoms['wt_percent'] = 100 * atoms['mass_contribution'] / atoms['mass_contribution'].sum()
    samples = result.get('bootstrap_species_samples')
    if samples is not None and len(samples):
        import numpy as np
        samples = np.asarray(samples, dtype=float)
        species = result['model']['species']
        if samples.shape[1] != len(species):
            raise ValueError('Bootstrap species columns do not match isotope model.')
        for ix, row in ions.iterrows():
            matching = [j for j, ion in enumerate(species) if ion['ion_label'] == row['ion']
                        and int(ion['charge']) == int(row['charge'])]
            if len(matching) != 1:
                raise ValueError('Cannot match fitted ion to bootstrap species.')
            draws = samples[:, matching[0]]
            good = draws[np.isfinite(draws)]
            if len(good):
                ions.loc[ix, ['ion_count_low95', 'ion_count_high95']] = np.percentile(good, [2.5, 97.5])
        elements = atoms['element'].tolist()
        stoich = np.array([[ion['formula'].get(e, 0) for e in elements] for ion in species], float)
        atom_draws = samples @ stoich
        valid = np.all(np.isfinite(atom_draws), axis=1) & (atom_draws.sum(axis=1) > 0)
        if np.any(valid):
            atom_draws = atom_draws[valid]
            mass = np.array([atomic_mass(e) for e in elements])
            at_draws = 100 * atom_draws / atom_draws.sum(axis=1)[:, None]
            weight_draws = atom_draws * mass
            wt_draws = 100 * weight_draws / weight_draws.sum(axis=1)[:, None]
            for name, draws in [('atom_count', atom_draws), ('at_percent', at_draws),
                                ('wt_percent', wt_draws)]:
                bounds = np.percentile(draws, [2.5, 97.5], axis=0)
                atoms[name+'_low95'] = bounds[0]
                atoms[name+'_high95'] = bounds[1]
    return ions, atoms

def composition_report(result):
    """Report resolved quantities and honest bounds for an underdetermined overlap.

    A one-window, two-candidate group with both ions made of the same element
    permits a finite composition envelope. Its endpoints are different physical
    assignments, so the envelope must never be shown as a point estimate or
    described as a conventional 95% confidence interval.
    """
    import numpy as np
    species=result['model']['species']
    fitted=result['species_fit']
    totals=np.full(len(species),np.nan)
    for _,row in fitted.iterrows():
        for j,ion in enumerate(species):
            if ion['ion_label']==row['ion'] and int(ion['charge'])==int(row['charge']):
                totals[j]=float(row['fitted_full_pattern_ions']);break
    missing=np.flatnonzero(~np.isfinite(totals))
    if not len(missing):
        ions,atoms=composition_tables(result)
        return ions,atoms,'All candidate groups have identifiable fitted totals.',True
    subset=result.copy()
    subset['species_fit']=fitted[np.isfinite(fitted['fitted_full_pattern_ions'])].copy()
    samples=np.asarray(result.get('bootstrap_species_samples'),float)
    subset_samples=samples.copy()
    subset_samples[:,missing]=0.
    subset['bootstrap_species_samples']=subset_samples
    if len(subset['species_fit']):
        ions,atoms=composition_tables(subset)
    else:
        ions=pd.DataFrame()
        atoms=pd.DataFrame()
    ion_rows=ions.to_dict('records')
    for j in missing:
        ion=species[j]
        ion_rows.append({'ion':ion['ion_label'],'formula':formula_text(ion['formula']),
                         'charge':ion['charge'],'ion_count':None,'status':'not_identifiable'})
    all_elements=sorted({element for ion in species for element in ion['formula']})
    elements={row['element']:row for row in atoms.to_dict('records')}
    affected={element for j in missing for element in species[j]['formula']}
    atom_rows=[]
    for element in all_elements:
        row=elements.get(element,{'element':element})
        row['at_percent']=row['wt_percent']=None
        for key in ('at_percent_low95','at_percent_high95','wt_percent_low95','wt_percent_high95'):
            row.pop(key,None)
        if element in affected:
            row['atom_count']=None
            row.pop('atom_count_low95',None);row.pop('atom_count_high95',None)
        atom_rows.append(row)
    note='At least one ion group cannot be separated. Unique whole-sample point estimates are unavailable; resolved ion counts remain visible.'
    # A two-ion overlap in a single window can be bracketed by assigning all
    # net signal first to one candidate, then all to the other.
    from apt_isotope_overlap import components
    bad=[]
    for rr,cc in components(result['model']['A']):
        if any(j in missing for j in cc):bad.append((rr,cc))
    if (len(bad)==1 and len(bad[0][0])==1 and len(bad[0][1])==2 and
        set(bad[0][1])==set(missing) and
        len({e for j in missing for e in species[j]['formula']})==1):
        rr,cc=bad[0];k=int(rr[0]);A=result['model']['A']
        range_row=result['range_fit'].iloc[k]
        observed=float(range_row['observed_ions']);background=float(range_row['fixed_background_ions'])
        # A display-only estimate needs an explicit convention. Divide the
        # background-subtracted signal equally among these indistinguishable
        # candidates, while retaining the full allocation envelope below.
        signal_point=max(observed-background,0.)
        stoich_point=np.array([[ion['formula'].get(e,0) for e in all_elements] for ion in species],float)
        point_counts=np.nan_to_num(totals,nan=0.)@stoich_point
        for j in cc:
            assigned=signal_point/(len(cc)*A[k,j])
            point_counts+=assigned*stoich_point[j]
            ion_rows[next(i for i,row in enumerate(ion_rows) if row['ion']==species[j]['ion_label']
                          and row['charge']==species[j]['charge'])]['ion_count']=float(assigned)
        point_weights=point_counts*np.array([atomic_mass(e) for e in all_elements])
        for i,row in enumerate(atom_rows):
            row['atom_count']=float(point_counts[i])
            row['at_percent']=float(100*point_counts[i]/point_counts.sum()) if point_counts.sum()>0 else None
            row['wt_percent']=float(100*point_weights[i]/point_weights.sum()) if point_weights.sum()>0 else None
        note=f'Range {k+1} is unresolved; displayed point values assume a 50/50 split of its net signal between candidate ions.'
        good=np.all(np.isfinite(samples[:,np.isfinite(totals)]),axis=1)
        if good.sum()>=20 and all(A[k,j]>0 for j in cc):
            cleaned=np.where(np.isfinite(samples[good]),samples[good],0.)
            count_draws=np.random.default_rng(942+int(k)).poisson(observed,size=len(cleaned))
            signal=np.maximum(count_draws-background,0.)
            stoich=np.array([[ion['formula'].get(e,0) for e in all_elements] for ion in species],float)
            base=cleaned@stoich
            masses=np.array([atomic_mass(e) for e in all_elements])
            corners=[]
            for j in cc:
                atom_draws=base+signal[:,None]*stoich[j][None,:]/A[k,j]
                at=100*atom_draws/np.maximum(atom_draws.sum(axis=1)[:,None],1e-300)
                weighted=atom_draws*masses
                wt=100*weighted/np.maximum(weighted.sum(axis=1)[:,None],1e-300)
                corners.append((atom_draws,at,wt))
                ion_rows[next(i for i,row in enumerate(ion_rows) if row['ion']==species[j]['ion_label']
                              and row['charge']==species[j]['charge'])].update({
                              'ion_count_min95':0.,
                              'ion_count_max95':float(np.percentile(signal/A[k,j],97.5))})
            for i,row in enumerate(atom_rows):
                for key,ix in (('atom_count',0),('at_percent',1),('wt_percent',2)):
                    lower=min(float(np.percentile(corner[ix][:,i],2.5)) for corner in corners)
                    upper=max(float(np.percentile(corner[ix][:,i],97.5)) for corner in corners)
                    row[key+'_min95']=lower;row[key+'_max95']=upper
            candidates=' / '.join(species[j]['ion_label'] for j in cc)
            note=(f'Range {k+1} ({candidates}): point values use a 50/50 signal split for display. '
                  'The envelope covers counting variation and every possible split.')
    return pd.DataFrame(ion_rows),pd.DataFrame(atom_rows),note,False

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('project_json', type=Path)
    ap.add_argument('-o', '--output', type=Path, default=None)
    ap.add_argument('--isotope-source', choices=('apav', 'project'), default='apav')
    ap.add_argument('--epos', type=Path, help='EPOS used for this project (required if not stored in the JSON)')
    ap.add_argument('--bootstrap', type=int, default=200)
    args = ap.parse_args()
    project = json.loads(args.project_json.read_text(encoding='utf-8'))
    source = args.epos or project.get('epos_file')
    if not source:
        ap.error('Provide the matching EPOS with --epos or save its path in the project.')
    epos = Path(source).expanduser()
    if not epos.is_absolute():
        epos = args.project_json.resolve().parent / epos
    model = build_model(project, isotope_source=args.isotope_source)
    background, _ = background_for_ranges(project, model)
    result = analyse(project, isotope_source=args.isotope_source, epos_path=epos,
                     background_counts=background, bootstrap=args.bootstrap, model=model)
    out = args.output or args.project_json.with_name(args.project_json.stem + '_isotope-analysis')
    out.mkdir(parents=True, exist_ok=False)
    for name in ('shares', 'range_fit', 'species_fit', 'group_diagnostics'):
        result[name].to_csv(out / (name + '.csv'), index=False)
    ions, atoms = composition_tables(result)
    ions.to_csv(out / 'ion_totals.csv', index=False)
    atoms.to_csv(out / 'element_composition.csv', index=False)
    (out / 'analysis_notes.txt').write_text('\n'.join(result['warnings']) + '\n', encoding='utf-8')
    print(f'Wrote analysis to {out}')
    print(atoms[['element', 'atom_count', 'at_percent', 'wt_percent']].to_string(index=False))

if __name__ == '__main__':
    main()
