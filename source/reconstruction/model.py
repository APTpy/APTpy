"""Read reconstructed EPOS coordinates and classify them by RRNG or APTpy ranges."""
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter


def open_epos(path):
    path = Path(path).expanduser().resolve()
    if path.suffix.lower() != '.epos' or not path.is_file() or path.stat().st_size % 44:
        raise ValueError('Choose a complete .epos file (44 bytes per event).')
    # EPOS: big-endian float32 x, y, z, m/q followed by seven other 4-byte fields.
    records = np.memmap(path, dtype='>f4', mode='r').reshape(-1, 11)
    return records


def _validate_ranges(rows):
    rows.sort(key=lambda r:r['lower'])
    for i, row in enumerate(rows):
        if not (math.isfinite(row['lower']) and math.isfinite(row['upper']) and 0 <= row['lower'] < row['upper']):
            raise ValueError('A mass range has invalid boundaries.')
        if i and row['lower'] < rows[i-1]['upper']:
            raise ValueError('Mass ranges overlap. Resolve the overlap before 3D plotting.')
    return rows


def read_rrng(path):
    path = Path(path).expanduser().resolve()
    if path.suffix.lower() != '.rrng' or not path.is_file():
        raise ValueError('Choose a .rrng file.')
    rows=[]
    for line in path.read_text(encoding='utf-8-sig').splitlines():
        match = re.match(r'^Range\d+\s*=\s*(\S+)\s+(\S+)\s+(.*)$',line.strip(),re.I)
        if not match: continue
        rest=match[3].split('Color:',1)[0]
        if re.search(r'\bName\s*:',rest,re.I): continue
        formula={}
        for el,count in re.findall(r'\b([A-Z][a-z]?)\s*:\s*(\d+)\b',rest):
            if el not in ('Vol','Color','Name'):formula[el]=formula.get(el,0)+int(count)
        if formula:
            rows.append({'lower':float(match[1]),'upper':float(match[2]),'formula':formula})
    if not rows: raise ValueError('No element-assigned ranges found in the RRNG.')
    return _validate_ranges(rows), {'source':str(path),'unresolved':0}


def _selected(row):
    candidates=row.get('ion_candidates')
    if isinstance(candidates,list):
        return [c for c in candidates if c.get('selected') is True
                and row['lower_mz'] <= c.get('exact_mz',-1) < row['upper_mz']]
    return [c for c in row.get('ions',[]) if c.get('selected') is not False]


def read_project(path):
    path=Path(path).expanduser().resolve()
    project=json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(project.get('range_editor'),dict):
        raise ValueError('This JSON does not contain APTpy ranges.')
    choices=project.get('simple_range_choices') or {}
    rows=[];skipped=0
    for row in project['range_editor'].get('ranges',[]):
        candidates=_selected(row)
        identities={(tuple(sorted(c['formula'].items())),int(c['charge'])) for c in candidates}
        if len(identities)>1:
            chosen=choices.get(row.get('id'))
            if not isinstance(chosen,dict) or not isinstance(chosen.get('formula'),dict):
                skipped+=1;continue
            ident=(tuple(sorted(chosen['formula'].items())),int(chosen['charge']))
            candidates=[c for c in candidates if (tuple(sorted(c['formula'].items())),int(c['charge']))==ident]
        if not candidates:
            skipped+=1;continue
        rows.append({'lower':float(row['lower_mz']),'upper':float(row['upper_mz']),
                     'formula':dict(candidates[0]['formula'])})
    if not rows:raise ValueError('The project has no single-ion ranges. Choose ions in Module 4 or load an RRNG.')
    epos=project.get('epos_file') or ''
    if epos:
        candidate=Path(epos).expanduser()
        if not candidate.is_absolute():candidate=path.parent/candidate
        epos=str(candidate.resolve()) if candidate.is_file() else ''
    return _validate_ranges(rows),{'source':str(path),'unresolved':skipped,'epos':epos}


def available_methods(path):
    project=json.loads(Path(path).read_text(encoding='utf-8'))
    fit=project.get('isotope_deconvolution') or {}
    if fit.get('stale'):
        return []
    return [{'id':key,'title':value.get('title',key)} for key,value in (fit.get('method_runs') or {}).items()]


def read_probabilistic_project(path, method):
    """Use fitted signal shares as per-event probabilities for shared mass windows.

    This is a visualization assignment, not a measured identity for each event.
    Reject stale or incomplete results instead of silently assigning a wrong ion.
    """
    path=Path(path).expanduser().resolve()
    project=json.loads(path.read_text(encoding='utf-8'))
    editor=project.get('range_editor') or {}
    fit=project.get('isotope_deconvolution') or {}
    if fit.get('stale'):
        raise ValueError('Saved deconvolution is outdated. Rerun it before probabilistic assignment.')
    run=(fit.get('method_runs') or {}).get(method)
    if not isinstance(run,dict):
        raise ValueError('Choose a saved deconvolution method in the project JSON.')
    by_number={int(r['range_number']):r for r in fit.get('range_fit',[])}
    shares={}
    for share in run.get('shares',[]):
        shares.setdefault(int(share['range_number']),[]).append(share)
    rows=[];skipped=0;warnings=[]
    for row in editor.get('ranges',[]):
        candidates=_selected(row)
        identities={(tuple(sorted(c['formula'].items())),int(c['charge'])) for c in candidates}
        if not identities:
            skipped+=1;continue
        alternatives=[]
        if len(identities)==1:
            alternatives=[{'formula':dict(candidates[0]['formula']),'probability':1.0}]
        else:
            match=next((number for number,r in by_number.items()
                        if r.get('range_id')==row.get('id') and
                        abs(float(r['lower_mz'])-float(row['lower_mz']))<1e-8 and
                        abs(float(r['upper_mz'])-float(row['upper_mz']))<1e-8),None)
            if match is None:
                skipped+=1;warnings.append('A shared range changed after the saved fit.');continue
            weights={}
            for share in shares.get(match,[]):
                formula=share.get('ion_formula')
                try:
                    key=(tuple(sorted(formula.items())),int(share['charge']))
                    weight=float(share['signal_share_percent'])
                except (AttributeError,KeyError,TypeError,ValueError):
                    continue
                if key in identities and math.isfinite(weight) and weight>=0:
                    weights[key]=weights.get(key,0)+weight
            if set(weights)!=identities or not sum(weights.values())>0:
                skipped+=1;warnings.append('A shared range has incomplete fitted shares.');continue
            total=sum(weights.values())
            alternatives=[{'formula':dict(key[0]),'probability':weight/total}
                          for key,weight in sorted(weights.items())]
            if any(s.get('status') in ('model_misfit','not_identifiable')
                   for s in shares[match]):
                warnings.append('Some fitted shares have model-misfit or unresolved diagnostics.')
        rows.append({'lower':float(row['lower_mz']),'upper':float(row['upper_mz']),
                     'formula':alternatives[0]['formula'],'alternatives':alternatives})
    if not rows:
        raise ValueError('No valid ranges for probabilistic assignment.')
    epos=project.get('epos_file') or ''
    if epos:
        candidate=Path(epos).expanduser()
        if not candidate.is_absolute():candidate=path.parent/candidate
        epos=str(candidate.resolve()) if candidate.is_file() else ''
    return _validate_ranges(rows),{'source':str(path),'unresolved':skipped,'epos':epos,
                                   'warnings':sorted(set(warnings))}


def _assigned(records,rows,start,seed=42):
    """Return range and alternative indices, stable across chunks and panels."""
    block=records
    mass=np.asarray(block[:,3],dtype=np.float64)
    xyz=np.asarray(block[:,:3],dtype=np.float32)
    lo=np.array([r['lower'] for r in rows]);hi=np.array([r['upper'] for r in rows])
    ix=np.searchsorted(lo,mass,side='right')-1
    valid=(ix>=0)&np.isfinite(mass)&np.isfinite(xyz).all(axis=1)
    ids=np.flatnonzero(valid)
    ids=ids[mass[ids]<hi[ix[ids]]]
    chosen=np.zeros(len(ids),dtype=np.int16)
    local_labels=rows[0].get('_event_labels')
    if local_labels is not None:
        chosen=np.asarray(local_labels[start+ids],dtype=np.int16)
        keep=chosen>=0
        return ids[keep],ix[ids][keep],chosen[keep],xyz[ids][keep]
    for ri in np.unique(ix[ids]):
        alternatives=rows[int(ri)].get('alternatives') or [{'formula':rows[int(ri)]['formula'],'probability':1.0}]
        if len(alternatives)<2:continue
        mask=np.flatnonzero(ix[ids]==ri)
        # SplitMix64 of the absolute EPOS event index: replotting and chunk size
        # cannot change an event's assignment, even when two panels are displayed.
        with np.errstate(over='ignore'):
            u=np.asarray(ids[mask],dtype=np.uint64)+np.uint64(start)+np.uint64(seed)+np.uint64(ri)*np.uint64(0x9E3779B97F4A7C15)
            u=(u+np.uint64(0x9E3779B97F4A7C15)) & np.uint64(0xffffffffffffffff)
            u=(u^(u>>np.uint64(30)))*np.uint64(0xBF58476D1CE4E5B9)
            u=(u^(u>>np.uint64(27)))*np.uint64(0x94D049BB133111EB)
            u=u^(u>>np.uint64(31))
        uniform=(u>>np.uint64(11)).astype(np.float64)*(1.0/9007199254740992.0)
        cumulative=np.cumsum([a['probability'] for a in alternatives]);cumulative[-1]=1.0
        chosen[mask]=np.searchsorted(cumulative,uniform,side='right')
    return ids,ix[ids],chosen,xyz[ids]


def elements(rows):
    return sorted({el for r in rows for alternative in (r.get('alternatives') or [{'formula':r['formula']}])
                   for el in alternative['formula']})


def ranged_bounds(records,rows,chunk_size=500000):
    """The same physical X/Y/Z limits for both comparison panels."""
    lo=np.array([r['lower'] for r in rows]);hi=np.array([r['upper'] for r in rows])
    mins=np.full(3,np.inf);maxs=np.full(3,-np.inf)
    for start in range(0,len(records),chunk_size):
        block=records[start:start+chunk_size]
        mass=np.asarray(block[:,3],dtype=np.float64)
        xyz=np.asarray(block[:,:3],dtype=np.float32)
        ix=np.searchsorted(lo,mass,side='right')-1
        valid=(ix>=0)&np.isfinite(mass)&np.isfinite(xyz).all(axis=1)
        ids=np.flatnonzero(valid)
        ids=ids[mass[ids]<hi[ix[ids]]]
        if len(ids):
            mins=np.minimum(mins,xyz[ids].min(axis=0));maxs=np.maximum(maxs,xyz[ids].max(axis=0))
    if not np.isfinite(mins).all():raise ValueError('No ranged ions with finite XYZ coordinates.')
    padding=np.maximum((maxs-mins)*.01,.01)
    return [(float(mins[i]-padding[i]),float(maxs[i]+padding[i])) for i in range(3)]


def sample_element(records,rows,element,limit=100000,seed=42,chunk_size=500000):
    """Uniform event sample without holding every matching index in memory."""
    if element not in elements(rows):raise ValueError('Choose an element present in the ranges.')
    probabilistic=any('alternatives' in r for r in rows)
    if probabilistic:
        if not 100 <= limit <= 500000:raise ValueError('Display limit must be from 100 to 500,000.')
        def matching(start,end):
            ids,ri,ai,xyz=_assigned(records[start:end],rows,start)
            keep=np.fromiter((element in (rows[int(r)].get('alternatives') or [{'formula':rows[int(r)]['formula']}])[int(a)]['formula']
                              for r,a in zip(ri,ai)),dtype=bool,count=len(ids))
            return xyz[keep]
        counts=[len(matching(start,min(start+chunk_size,len(records))))
                for start in range(0,len(records),chunk_size)]
        total=sum(counts)
        if not total:raise ValueError('No assigned ions of this element were found.')
        picks=np.sort(np.random.default_rng(seed).choice(total,size=min(total,limit),replace=False))
        parts=[];offset=0
        for chunk,count in enumerate(counts):
            left=np.searchsorted(picks,offset);right=np.searchsorted(picks,offset+count)
            if right>left:
                start=chunk*chunk_size
                parts.append(matching(start,min(start+chunk_size,len(records)))[picks[left:right]-offset])
            offset+=count
        return np.concatenate(parts),total
    lo=np.array([r['lower'] for r in rows if element in r['formula']])
    hi=np.array([r['upper'] for r in rows if element in r['formula']])
    if not 100 <= limit <= 500000:raise ValueError('Display limit must be from 100 to 500,000.')
    counts=[]
    def matching(start,end):
        mass=np.asarray(records[start:end,3],dtype=np.float64)
        ix=np.searchsorted(lo,mass,side='right')-1
        valid=(ix>=0)&np.isfinite(mass)
        idx=np.flatnonzero(valid)
        return idx[mass[idx] < hi[ix[idx]]]
    for start in range(0,len(records),chunk_size):
        counts.append(len(matching(start,min(start+chunk_size,len(records)))))
    total=sum(counts)
    if not total:raise ValueError('No ions of this element were found in the selected mass ranges.')
    picks=np.sort(np.random.default_rng(seed).choice(total,size=min(total,limit),replace=False))
    parts=[];offset=0
    for chunk,count in enumerate(counts):
        left=np.searchsorted(picks,offset);right=np.searchsorted(picks,offset+count)
        if right>left:
            start=chunk*chunk_size
            local=matching(start,min(start+chunk_size,len(records)))
            absolute=start+local[picks[left:right]-offset]
            parts.append(np.asarray(records[absolute,:3],dtype=np.float32))
        offset+=count
    xyz=np.concatenate(parts)
    xyz=xyz[np.isfinite(xyz).all(axis=1)]
    return xyz,total


def concentration_grids(records,rows,selected_elements,voxel_nm,sigma_nm,chunk_size=500000):
    """Smooth full-data atom counts, then divide; never smooth sampled display dots."""
    if not .2 <= voxel_nm <= 10 or not .2 <= sigma_nm <= 20:
        raise ValueError('Voxel size must be 0.2–10 nm and Gaussian σ 0.2–20 nm.')
    if any('alternatives' in r for r in rows):
        return _probabilistic_grids(records,rows,selected_elements,voxel_nm,sigma_nm,chunk_size)
    lo=np.array([r['lower'] for r in rows]);hi=np.array([r['upper'] for r in rows])
    weights=np.array([sum(r['formula'].values()) for r in rows])
    selected_elements=set(selected_elements)
    element_weights={el:np.array([r['formula'].get(el,0) for r in rows]) for el in selected_elements}
    def classified(start,end):
        block=records[start:end]
        mass=np.asarray(block[:,3],dtype=np.float64)
        xyz=np.asarray(block[:,:3],dtype=np.float32)
        ix=np.searchsorted(lo,mass,side='right')-1
        valid=(ix>=0)&np.isfinite(mass)&np.isfinite(xyz).all(axis=1)
        ids=np.flatnonzero(valid)
        ids=ids[mass[ids]<hi[ix[ids]]]
        return xyz[ids],ix[ids]
    mins=np.full(3,np.inf);maxs=np.full(3,-np.inf);ranged=0
    for start in range(0,len(records),chunk_size):
        xyz,_=classified(start,min(start+chunk_size,len(records)))
        if len(xyz):
            mins=np.minimum(mins,xyz.min(axis=0));maxs=np.maximum(maxs,xyz.max(axis=0));ranged+=len(xyz)
    if ranged==0:raise ValueError('No ranged ions with finite XYZ coordinates.')
    shape=np.maximum(2,np.ceil((maxs-mins)/voxel_nm).astype(int)+1)
    if np.prod(shape)>900000 or max(shape)>160:
        raise ValueError('This voxel size makes too many grid cells. Increase voxel size or use a smaller reconstruction.')
    edges=[mins[i]-voxel_nm/2+np.arange(shape[i]+1)*voxel_nm for i in range(3)]
    denominator=np.zeros(tuple(shape),dtype=np.float64)
    numerator={el:np.zeros(tuple(shape),dtype=np.float64) for el in selected_elements}
    for start in range(0,len(records),chunk_size):
        xyz,indices=classified(start,min(start+chunk_size,len(records)))
        if not len(indices):continue
        denominator+=np.histogramdd(xyz,bins=edges,weights=weights[indices])[0]
        for el in selected_elements:
            numerator[el]+=np.histogramdd(xyz,bins=edges,weights=element_weights[el][indices])[0]
    width=sigma_nm/voxel_nm
    den=gaussian_filter(denominator,width,mode='constant',cval=0)
    grids={el:np.divide(100*gaussian_filter(numerator[el],width,mode='constant',cval=0),den,
                        out=np.zeros_like(den),where=den>=2) for el in selected_elements}
    centres=[(edge[:-1]+edge[1:])/2 for edge in edges]
    return centres,grids,ranged


def _probabilistic_grids(records,rows,selected_elements,voxel_nm,sigma_nm,chunk_size):
    selected_elements=set(selected_elements)
    mins=np.full(3,np.inf);maxs=np.full(3,-np.inf);ranged=0
    for start in range(0,len(records),chunk_size):
        _,_,_,xyz=_assigned(records[start:start+chunk_size],rows,start)
        if len(xyz):
            mins=np.minimum(mins,xyz.min(axis=0));maxs=np.maximum(maxs,xyz.max(axis=0));ranged+=len(xyz)
    if ranged==0:raise ValueError('No ranged ions with finite XYZ coordinates.')
    shape=np.maximum(2,np.ceil((maxs-mins)/voxel_nm).astype(int)+1)
    if np.prod(shape)>900000 or max(shape)>160:
        raise ValueError('This voxel size makes too many grid cells. Increase voxel size or use a smaller reconstruction.')
    edges=[mins[i]-voxel_nm/2+np.arange(shape[i]+1)*voxel_nm for i in range(3)]
    denominator=np.zeros(tuple(shape),dtype=np.float64)
    numerator={el:np.zeros(tuple(shape),dtype=np.float64) for el in selected_elements}
    for start in range(0,len(records),chunk_size):
        _,ri,ai,xyz=_assigned(records[start:start+chunk_size],rows,start)
        if not len(ri):continue
        formulas=[(r.get('alternatives') or [{'formula':r['formula']}]) for r in rows]
        counts=np.empty(len(ri),dtype=np.float64)
        element_counts={el:np.empty(len(ri),dtype=np.float64) for el in selected_elements}
        for r in np.unique(ri):
            mask=ri==r
            for a in np.unique(ai[mask]):
                local=mask & (ai==a)
                formula=formulas[int(r)][int(a)]['formula']
                counts[local]=sum(formula.values())
                for el in selected_elements:element_counts[el][local]=formula.get(el,0)
        denominator+=np.histogramdd(xyz,bins=edges,weights=counts)[0]
        for el in selected_elements:
            numerator[el]+=np.histogramdd(xyz,bins=edges,weights=element_counts[el])[0]
    width=sigma_nm/voxel_nm
    den=gaussian_filter(denominator,width,mode='constant',cval=0)
    grids={el:np.divide(100*gaussian_filter(numerator[el],width,mode='constant',cval=0),den,
                        out=np.zeros_like(den),where=den>=2) for el in selected_elements}
    centres=[(edge[:-1]+edge[1:])/2 for edge in edges]
    return centres,grids,ranged
