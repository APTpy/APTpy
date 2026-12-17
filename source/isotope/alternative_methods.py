"""Independent, conditional APT overlap estimators for the v1.0.49 comparison UI.

Each estimator uses the same candidate/isotope model and saved fixed background.
Full-shape methods require an isolated reference peak from the actual EPOS file;
without this evidence they return unavailable instead of inventing a peak shape.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize, nnls
from scipy.special import xlogy
from scipy.stats import exponnorm, norm

from apt_isotope_overlap import components, count_ranges, formula_text, poisson_fit


METHODS = {
    'single_peak': 'Single-peak isotope estimate',
    'nnls': 'Weighted nonnegative least squares (NNLS)',
    'mle': 'Poisson maximum likelihood (MLE)',
    'shape': 'Isolated-reference full peak-shape fit',
}


def _single(M, observed, background, anchor=None):
    """Use one exclusive isotope window per anchored species, then one residual.

    For >2 species this method only runs if all but at most one have an
    independent window. It does not silently substitute an NNLS solution.
    """
    net = np.maximum(observed-background, 0.)
    n = M.shape[1]
    estimate = np.zeros(n)
    anchors = {}
    for j in range(n):
        eligible = np.flatnonzero((M[:, j] > 0) & ((M > 0).sum(axis=1) == 1))
        if anchor and j in anchor:
            eligible = eligible[eligible == anchor[j]]
            if len(eligible) != 1:
                raise ValueError('Selected guide window is not exclusive to the chosen ion.')
        if len(eligible):
            k = eligible[np.argmax(net[eligible])]
            estimate[j] = net[k] / M[k, j]
            anchors[j] = int(k)
    missing = [j for j in range(n) if j not in anchors]
    if len(missing) > 1 or (not anchors and n > 1):
        raise ValueError('Single-peak estimate needs exclusive isotope evidence for all but one candidate.')
    if missing:
        j = missing[0]
        candidate = net - M @ estimate
        usable = np.flatnonzero(M[:, j] > 0)
        if not len(usable):
            raise ValueError('The remaining ion has no measured isotope window.')
        k = usable[np.argmax(M[usable, j] * np.maximum(candidate[usable], 0))]
        estimate[j] = max(candidate[k] / M[k, j], 0.)
    return estimate, {'guide_windows': {str(j): k for j, k in anchors.items()},
                      'inferred_as_remainder': missing}


def _nnls(M, observed, background):
    coverage=M.sum(axis=0)
    if np.any(coverage<=0):raise ValueError('A species has no selected isotope window.')
    pattern=M/coverage
    weights = np.sqrt(np.maximum(observed, 1.))
    fitted=nnls(pattern/weights[:, None], np.maximum(observed-background, 0.)/weights)[0]
    return fitted/coverage


def _shape_bins(model, observed, background, epos_path, max_bins=160):
    """Histogram exact EPOS events within the selected ranges, with fixed background.

    The saved range background is distributed evenly over its range. This is a
    documented approximation; individual background curves are not refitted.
    """
    path = Path(epos_path).expanduser()
    if not path.is_file() or path.stat().st_size % 44:
        raise ValueError('Full-shape methods require the matching, valid .epos file.')
    records = np.memmap(path, dtype='>f4', mode='r').reshape(-1, 11)
    ranges = model['ranges']
    edges = [np.linspace(r['lower_mz'], r['upper_mz'],
             max(11, min(max_bins+1, int(np.ceil((r['upper_mz']-r['lower_mz'])/0.003))+1)))
             for r in ranges]
    hist = [np.zeros(len(e)-1, float) for e in edges]
    lower = np.array([r['lower_mz'] for r in ranges]); upper=np.array([r['upper_mz'] for r in ranges])
    for start in range(0, len(records), 600_000):
        mass=np.asarray(records[start:start+600_000,3],float)
        index=np.searchsorted(lower,mass,side='right')-1
        good=(index>=0)&np.isfinite(mass)
        for k in np.unique(index[good]):
            if mass.size:
                selected=mass[good][index[good]==k]
                hist[k] += np.histogram(selected[selected<upper[k]], edges[k])[0]
    if not np.allclose([h.sum() for h in hist], observed):
        raise ValueError('EPOS histogram counts do not agree with the integrated range counts.')
    bg=[np.full(len(h),background[k]/len(h),float) for k,h in enumerate(hist)]
    return edges,hist,bg


def _density_edges(edges, center, sigma, tail):
    if tail <= 1e-8:
        return np.diff(norm.cdf(edges,loc=center,scale=sigma))
    return np.diff(exponnorm.cdf(edges,tail,loc=center,scale=sigma))


def _calibrate_shape(model, A, edges, hist, bg):
    references=[]
    for k in range(len(edges)):
        jx=np.flatnonzero(A[k]>0)
        if len(jx)!=1 or hist[k].sum()-bg[k].sum()<45:continue
        j=int(jx[0]); low=model['ranges'][k]['lower_mz']; high=model['ranges'][k]['upper_mz']
        masses,probs=model['patterns'][j]
        eligible=np.flatnonzero((masses>=low)&(masses<high))
        if len(eligible)!=1:continue
        center=float(masses[eligible[0]])
        if min(center-low,high-center)<0.012:continue
        references.append((k,center))
    if not references:
        raise ValueError('No isolated, sufficiently counted isotope peak to learn a peak shape.')
    def score(p):
        sigma,tail,offset=p
        total=0.
        for k,center in references:
            density=np.maximum(_density_edges(edges[k],center+offset,sigma,tail),0)
            if density.sum()<1e-9:return 1e100
            mu=bg[k]+max(hist[k].sum()-bg[k].sum(),0)*density/density.sum()
            total+=np.sum(mu-xlogy(hist[k],np.maximum(mu,1e-100)))
        return total
    fit=minimize(score,[0.012,0.8,0.0],method='L-BFGS-B',
                 bounds=[(0.0015,0.08),(0,6),(-0.02,0.02)],options={'maxiter':120})
    if not fit.success or not np.isfinite(fit.fun):
        raise ValueError('Could not learn a stable peak shape from isolated isotope peaks.')
    return tuple(map(float,fit.x)), [{'range_number':k+1,'mass':center} for k,center in references]


def _design(model, M, rr, cc, edges, shape):
    sigma,tail,offset=shape
    blocks=[]
    for k in rr:
        row=np.zeros((len(edges[k])-1,len(cc)))
        lo,hi=edges[k][0],edges[k][-1]
        for col,j in enumerate(cc):
            masses,probs=model['patterns'][j]
            for mass,prob in zip(masses,probs):
                if prob<=0 or mass<lo-0.8 or mass>hi+0.2:continue
                row[:,col]+=prob*np.maximum(_density_edges(edges[k],float(mass)+offset,sigma,tail),0)
            # Ranges define which isotope lines count toward a species. If an
            # unselected candidate would contribute here, the common model
            # already reports that conflict; do not silently include it.
            if model['A'][k,j]<=0:row[:,col]=0
        blocks.append(row)
    return np.vstack(blocks)


def _fit_shape(D, y, b):
    """Poisson fit to the measured mass bins with a fixed learned peak profile."""
    start = nnls(D/np.sqrt(np.maximum(y,1))[:,None],
                 np.maximum(y-b,0)/np.sqrt(np.maximum(y,1)))[0]
    def objective(t):
        mu=np.maximum(D@t+b,1e-12)
        return np.sum(mu-xlogy(y,mu)), D.T@(1-y/mu)
    fit=minimize(objective,start,jac=True,bounds=[(0,None)]*D.shape[1],method='L-BFGS-B',
                 options={'maxiter':500,'ftol':1e-12})
    if not fit.success or not np.isfinite(fit.fun):
        raise ValueError('Full peak-shape likelihood fit did not converge.')
    return fit.x


def run_method(method, project, model, observed, background, epos_path=None,
               repeats=100, seed=865, anchor=None):
    """Fit one method; propagate count variation through ion and composition values."""
    if method=='mle':
        raise ValueError('Use the existing isotope module for MLE.')
    if method not in METHODS:
        raise ValueError('Unknown or removed deconvolution method.')
    A=model['A']; observed=np.asarray(observed,float);background=np.asarray(background,float)
    if observed.shape!=(len(A),) or background.shape!=observed.shape or np.any(background<0):
        raise ValueError('Invalid peak counts or background.')
    rng=np.random.default_rng(seed)
    shape=None;references=[];edges=hists=background_bins=None
    if method=='shape':
        edges,hists,background_bins=_shape_bins(model,observed,background,epos_path)
        shape,references=_calibrate_shape(model,A,edges,hists,background_bins)
    trials=np.full((repeats,len(model['species'])),np.nan)
    totals=np.full(len(model['species']),np.nan)
    fitted=np.full(len(A),np.nan)
    groups=[];share_rows=[];fit_profiles=[]
    for group,(rr,cc) in enumerate(components(A),1):
        M=A[np.ix_(rr,cc)]; y=observed[rr];b=background[rr]
        names=[model['species'][j]['ion_label'] for j in cc]
        base={'group':group,'ions':' / '.join(names),'windows':len(rr),'species':len(cc)}
        coverage=M.sum(axis=0)
        if np.any(coverage<=0) or np.linalg.matrix_rank(M/np.maximum(coverage,1e-300))<len(cc):
            groups.append({**base,'status':'not_identifiable','message':'Isotope windows do not uniquely identify all candidates.'});continue
        try:
            if method=='single_peak':
                local_anchor={np.where(cc==j)[0][0]:int(np.where(rr==k)[0][0])
                              for j,k in (anchor or {}).items() if j in cc and k in rr}
                estimate,details=_single(M,y,b,local_anchor)
                def refit(counts):return _single(M,counts,b,local_anchor)[0]
                mu=M@estimate+b
            elif method=='nnls':
                estimate=_nnls(M,y,b)
                def refit(counts):return _nnls(M,counts,b)
                mu=M@estimate+b;details={'weighted_by':'square root of observed range counts'}
            else:
                D=_design(model,M,rr,cc,edges,shape)
                yy=np.concatenate([hists[k] for k in rr]);bb=np.concatenate([background_bins[k] for k in rr])
                shape_coverage=D.sum(axis=0)
                if np.any(shape_coverage<=0) or np.linalg.matrix_rank(D/np.maximum(shape_coverage,1e-300))<len(cc):
                    raise ValueError('Observed peak shapes cannot distinguish these candidate ions.')
                def refit(counts):return _fit_shape(D,counts,bb)
                estimate=refit(yy);mu_bins=D@estimate+bb
                sizes=[len(hists[k]) for k in rr];starts=np.r_[0,np.cumsum(sizes)]
                mu=np.array([mu_bins[starts[i]:starts[i+1]].sum() for i in range(len(rr))])
                contribution_matrix=np.array([D[starts[i]:starts[i+1]].sum(axis=0)
                                              for i in range(len(rr))])
                details={'shape_sigma_Da':shape[0],'right_tail_factor':shape[1],
                         'mass_offset_Da':shape[2], 'reference_peaks':references,
                         'fixed_background_within_range':'uniform approximation'}
                offset=0
                for i,k in enumerate(rr):
                    count=sizes[i]; fitted_bins=np.asarray(mu_bins[offset:offset+count])
                    profile={'range_number':int(k+1),'mass_bin_centers':((edges[k][:-1]+edges[k][1:])/2).tolist(),
                             'observed_bins':hists[k].tolist(),'fitted_bins':fitted_bins.tolist(),
                             'components':{names[z]:(D[offset:offset+count,z]*estimate[z]).tolist()
                                           for z in range(len(cc))}}
                    fit_profiles.append(profile);offset+=count
            totals[cc]=estimate;fitted[rr]=mu
            failures=0;good_draws=[]
            for t in range(repeats):
                try:
                    draw=refit(rng.poisson(mu if method in ('single_peak','nnls') else mu_bins))
                    trials[t,cc]=draw;good_draws.append(draw)
                except (ValueError,RuntimeError):failures+=1
            draw_array=np.array(good_draws)
            if failures>repeats*.1 or not len(draw_array):
                trials[:,cc]=np.nan
            for k in rr:
                if (A[k,cc]>0).sum()<2:continue
                weights=(contribution_matrix[np.where(rr==k)[0][0]] if method=='shape'
                         else A[k,cc])
                denom=float(weights@estimate)
                for local,j in enumerate(cc):
                    if A[k,j]<=0:continue
                    share=float(100*weights[local]*estimate[local]/denom) if denom>0 else np.nan
                    draw_total=draw_array@weights if len(draw_array) else np.array([])
                    valid=draw_total>0
                    fractions=100*draw_array[valid,local]*weights[local]/draw_total[valid]
                    lo,hi=np.percentile(fractions,[2.5,97.5]) if len(fractions) and failures<=repeats*.1 else (np.nan,np.nan)
                    share_rows.append({'range_number':int(k+1),'ion':model['species'][j]['ion_label'],
                                       'signal_share_percent':share,'share_low95_percent':float(lo),
                                       'share_high95_percent':float(hi)})
            residual=(y-mu)/np.sqrt(np.maximum(mu,1))
            groups.append({**base,'status':'conditional_estimate' if failures<=repeats*.1 else 'unstable_bootstrap',
                           'largest_standardized_residual':float(np.max(np.abs(residual))),
                           'bootstrap_failures':failures,**details})
        except (ValueError,RuntimeError) as exc:
            groups.append({**base,'status':'unavailable','message':str(exc)})
    species_rows=[{'ion':ion['ion_label'],'formula':formula_text(ion['formula']),
                   'charge':ion['charge'],'fitted_full_pattern_ions':totals[j],
                   'status':'conditional_estimate' if np.isfinite(totals[j]) else 'unavailable'}
                  for j,ion in enumerate(model['species'])]
    return {'method':method,'model':model,'species_fit':pd.DataFrame(species_rows),
            'bootstrap_species_samples':trials,'shares':pd.DataFrame(share_rows),
            'range_fit':pd.DataFrame([{'range_number':k+1,'observed_ions':observed[k],
                                       'fixed_background_ions':background[k],
                                       'fitted_total_ions':fitted[k]} for k in range(len(A))]),
            'group_diagnostics':pd.DataFrame(groups),'fit_profiles':fit_profiles,
            'uncertainty_note':'95% parametric intervals: counting variation with fixed candidates, fixed background and fixed learned shape.',
            'count_source':'exact EPOS counts'}
