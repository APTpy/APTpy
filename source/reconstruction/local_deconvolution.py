"""Exploratory spatial MLE assignment for overlapping APT mass ranges.

Each shared event is fitted from neighboring range counts in its connected isotope
component, excluding the target event. Atomic coordinates and original EPOS are
never changed. No local background correction is claimed.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'isotope'))
from apt_isotope_overlap import build_model, components, identity, checked_ions
from model import _validate_ranges


def _random_for_ids(indices,seed=42):
    with np.errstate(over='ignore'):
        u=np.asarray(indices,dtype=np.uint64)+np.uint64(seed)+np.uint64(0x9E3779B97F4A7C15)
        u=(u^(u>>np.uint64(30)))*np.uint64(0xBF58476D1CE4E5B9)
        u=(u^(u>>np.uint64(27)))*np.uint64(0x94D049BB133111EB)
        u=u^(u>>np.uint64(31))
    return (u>>np.uint64(11)).astype(np.float64)*(1.0/9007199254740992.0)


def _fit_local(counts,A,iterations=250):
    """Batched Poisson MLE using nonnegative multiplicative EM updates."""
    coverage=A.sum(axis=0)
    totals=np.maximum(counts @ A,1e-8)/np.maximum(coverage,1e-12)
    for iteration in range(iterations):
        expected=np.maximum(totals @ A.T,1e-12)
        updated=totals*((counts/expected) @ A)/np.maximum(coverage,1e-12)
        if iteration%20==19 and np.max(np.abs(updated-totals)/np.maximum(1,totals))<1e-5:
            totals=updated;break
        totals=updated
    return totals


def _range_indices(records,ranges,chunk_size=1_000_000):
    lo=np.asarray([r['lower_mz'] for r in ranges]);hi=np.asarray([r['upper_mz'] for r in ranges])
    result=np.full(len(records),-1,dtype=np.int32)
    for start in range(0,len(records),chunk_size):
        masses=np.asarray(records[start:start+chunk_size,3],dtype=np.float64)
        ix=np.searchsorted(lo,masses,side='right')-1
        valid=(ix>=0)&np.isfinite(masses)
        loc=np.flatnonzero(valid)
        loc=loc[masses[loc]<hi[ix[loc]]]
        result[start+loc]=ix[loc]
    return result


def local_assignments(project_path,records,kind='knn',neighbors=100,radius=2.0):
    if kind not in ('knn','sphere'):raise ValueError('Choose k nearest neighbors or a sphere.')
    if kind=='knn' and not 20<=int(neighbors)<=2000:raise ValueError('Use 20–2,000 neighbors.')
    if kind=='sphere' and (not math.isfinite(float(radius)) or not .2<=float(radius)<=20):
        raise ValueError('Use a sphere radius of 0.2–20 nm.')
    path=Path(project_path).expanduser().resolve()
    project=json.loads(path.read_text(encoding='utf-8'))
    model=build_model(project,isotope_source='apav')
    ranges=model['ranges'];A=model['A'];species=model['species']
    rows=[]
    for k,r in enumerate(ranges):
        selected={identity(c) for c in checked_ions(r)}
        alternatives=[{'formula':dict(s['formula']),'probability':0.0,'charge':int(s['charge']),'species_index':j}
                      for j,s in enumerate(species) if identity(s) in selected and A[k,j]>0]
        if not alternatives:continue
        rows.append({'lower':float(r['lower_mz']),'upper':float(r['upper_mz']),
                     'formula':dict(alternatives[0]['formula']),'alternatives':alternatives,
                     '_range_number':k})
    if not rows:raise ValueError('No valid isotope windows in the project.')
    rows=_validate_ranges(rows)
    range_ids=_range_indices(records,ranges)
    labels=np.zeros(len(records),dtype=np.int16)
    shared={r['_range_number']:r for r in rows if len(r['alternatives'])>1}
    # Range rows with a single detectable candidate remain deterministically assigned.
    unresolved=0;assigned=0;rank_failed=0;small_neighborhood=0
    for rr,cc in components(A):
        targets=[r for r in rr if r in shared]
        if not targets:continue
        target_ids=np.flatnonzero(np.isin(range_ids,targets))
        if not len(target_ids):continue
        if np.linalg.matrix_rank(A[np.ix_(rr,cc)])<len(cc):
            labels[target_ids]=-1;rank_failed+=len(target_ids);continue
        all_ids=np.flatnonzero(np.isin(range_ids,rr))
        coords=np.asarray(records[all_ids,:3],dtype=np.float32)
        finite=np.isfinite(coords).all(axis=1)
        all_ids=all_ids[finite];coords=coords[finite]
        if len(all_ids)<21:
            labels[target_ids]=-1;small_neighborhood+=len(target_ids);continue
        tree=cKDTree(coords)
        # Components return sorted range numbers; lookup is explicit for safety.
        lookup={int(r):i for i,r in enumerate(rr)}
        local_range=np.fromiter((lookup[int(r)] for r in range_ids[all_ids]),dtype=np.int32,count=len(all_ids))
        good_target=target_ids[np.isfinite(np.asarray(records[target_ids,:3],dtype=np.float32)).all(axis=1)]
        labels[target_ids]=-1
        A_group=A[np.ix_(rr,cc)]
        for start in range(0,len(good_target),512):
            query_ids=good_target[start:start+512]
            query_xyz=np.asarray(records[query_ids,:3],dtype=np.float32)
            if kind=='knn':
                k=min(int(neighbors)+1,len(all_ids))
                distances,idx=tree.query(query_xyz,k=k,workers=1)
                idx=np.atleast_2d(idx)
                neighborhoods=[row[(row<len(all_ids))&(all_ids[row]!=target)] for row,target in zip(idx,query_ids)]
            else:
                neighborhoods=[np.asarray(ids,dtype=np.intp) for ids in tree.query_ball_point(query_xyz,float(radius),workers=1)]
                neighborhoods=[ids[all_ids[ids]!=target] for ids,target in zip(neighborhoods,query_ids)]
            counts=np.zeros((len(query_ids),len(rr)),dtype=np.float64)
            for i,ids in enumerate(neighborhoods):
                if len(ids):counts[i]=np.bincount(local_range[ids],minlength=len(rr))
            enough=counts.sum(axis=1)>=20
            small_neighborhood+=int((~enough).sum())
            if not np.any(enough):continue
            fitted=_fit_local(counts[enough],A_group)
            valid_ids=query_ids[enough]
            for target_range in targets:
                mask=range_ids[valid_ids]==target_range
                if not np.any(mask):continue
                candidates=shared[target_range]['alternatives']
                jpos=[list(cc).index(c['species_index']) for c in candidates]
                weights=fitted[mask][:,jpos]*A[target_range,[c['species_index'] for c in candidates]]
                totals=weights.sum(axis=1)
                usable=np.isfinite(totals)&(totals>0)
                chosen_ids=valid_ids[mask][usable]
                if not len(chosen_ids):continue
                probabilities=weights[usable]/totals[usable,None]
                cumulative=np.cumsum(probabilities,axis=1);cumulative[:,-1]=1.0
                draws=_random_for_ids(chosen_ids)
                labels[chosen_ids]=np.sum(draws[:,None]>=cumulative,axis=1).astype(np.int16)
                assigned+=len(chosen_ids)
        unresolved+=int((labels[target_ids]<0).sum())
    rows[0]['_event_labels']=labels
    epos=project.get('epos_file') or ''
    if epos:
        candidate=Path(epos).expanduser()
        if not candidate.is_absolute():candidate=path.parent/candidate
        epos=str(candidate.resolve()) if candidate.is_file() else ''
    return rows,{'source':str(path),'unresolved':unresolved,'epos':epos,
                 'local_assigned':assigned,'rank_failed':rank_failed,
                 'small_neighborhood':small_neighborhood,'shared_events':assigned+unresolved,
                 'warnings':['Local MLE uses observed neighbor counts without a local background correction.']}
