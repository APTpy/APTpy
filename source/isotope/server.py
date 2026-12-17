import json,secrets,subprocess,webbrowser,tempfile,os,sys,math
import numpy as np
from pathlib import Path
from http.server import ThreadingHTTPServer,BaseHTTPRequestHandler
ROOT=Path(__file__).parent
sys.path.insert(0,str(ROOT))
from apt_isotope_overlap import analyse, components, formula_text, build_model, background_for_ranges, count_ranges
from alternative_methods import METHODS, run_method
from compose_project import composition_report, atomic_mass
from simple_range_export import valid_selection, export as export_simple_rrng
sys.path.insert(0,str(ROOT.parent))
from project_store import merge_project
def json_safe(value):
 if isinstance(value,np.generic):return json_safe(value.item())
 if isinstance(value,np.ndarray):return json_safe(value.tolist())
 if isinstance(value,float) and (math.isnan(value) or math.isinf(value)): return None
 if isinstance(value,dict): return {k:json_safe(v) for k,v in value.items()}
 if isinstance(value,list): return [json_safe(v) for v in value]
 return value
def explain_peak(peak):
 windows=peak['related_windows'];selected=next(w for w in windows if w['range_number']==peak['range_number'])
 names=[c['ion'] for c in selected['contributions'] if c['isotope_probability']>0]
 terms=[f"{c['isotope_probability']:.6g} × total {c['ion']}" for c in selected['contributions'] if c['isotope_probability']>0]
 evidence=[]
 for c in selected['contributions']:
  if c['isotope_probability']<=0:continue
  support=[w for w in windows if w['range_number']!=peak['range_number'] and any(x['ion']==c['ion'] and x['isotope_probability']>0 for x in w['contributions'])]
  exclusive=[w['range_number'] for w in support if sum(x['isotope_probability']>0 for x in w['contributions'])==1]
  text=(f"{c['ion']}: this window captures {100*c['isotope_probability']:.4f}% of its full natural isotope pattern. ")
  if support:
   text+='Other constraining windows: '+', '.join('R'+str(w['range_number']) for w in support)+'. '
   text+=('Windows assigned only to this species in the current model: '+', '.join('R'+str(n) for n in exclusive)+'. ') if exclusive else 'All other supporting windows are also shared in this model. '
  else:text+='There is no other supporting isotope window in this fitted group. Its contribution is inferred from the remainder after fitting the other candidates; this is not independent confirmation of this ion. '
  evidence.append(text)
 worst=sorted([w for w in windows if w['pearson_residual'] is not None and math.isfinite(w['pearson_residual'])],key=lambda w:abs(w['pearson_residual']),reverse=True)[:3]
 status=peak['diagnostic']['status']
 if status=='model_misfit':decision='The group fails the isotope-pattern agreement check. Review the largest discrepancies below, candidate identities, range capture and background. A good match in this one range does not validate the split. Do not decide to remove an ion from its estimated share alone.'
 elif status=='no_redundant_check':decision='This group has no extra independent measurements for a fit check. The split depends on the assumed candidates and isotope ratios; seek additional isotope evidence before changing an assignment.'
 elif status=='not_identifiable':decision='These windows cannot uniquely separate the candidates. Additional independent isotope information or a justified constraint is needed; no split is reported.'
 else:decision='The group passes the current count-based agreement check. Inspect each ion’s supporting windows and uncertainties before changing its selection. Agreement supports this model but does not prove every candidate identity.'
 return {'steps':[
  f"1. Count the signal: Range {peak['range_number']} spans {peak['lower_mz']:.4f}–{peak['upper_mz']:.4f} Da/e and contains {peak['observed_ions']:.0f} counts. Selected candidates: {', '.join(names)}.",
  '2. Link isotope windows: fit '+', '.join('R'+str(w['range_number']) for w in windows)+f" together, with {peak['diagnostic']['species']} ion species. An overlap in another window can connect further species to this group.",
  '3. Build the equation for this range: expected counts = '+' + '.join(terms)+' + background. Each total means the fitted amount across that species’ full isotope pattern, not just this range.',
  '4. Fit all these equations together using nonnegative Poisson maximum likelihood and the saved general and local background. Multiply each fitted species total by its isotope probability in this window, then divide by the total fitted signal to obtain the reported shares.',
  '5. Check the whole group: '+decision], 'ion_evidence':evidence,
  'largest_discrepancies':[{'range_number':w['range_number'],'observed_ions':w['observed_ions'],'fitted_total_ions':w['fitted_total_ions'],'observed_minus_fitted':w['observed_ions']-w['fitted_total_ions'],'pearson_residual':w['pearson_residual']} for w in worst],
  'comparison_advice':'For a doubtful candidate, save an alternative candidate selection, rerun and compare the same isotope windows. More candidates can improve a fit simply by adding flexibility, so fit improvement alone does not establish an ion’s identity.'}
def peak_details(result):
 model=result['model'];A=model['A'];fits=result['range_fit'].to_dict('records')
 shares=result['shares'].to_dict('records');totals=result['species_fit'].to_dict('records')
 details=[]
 for group,(rr,cc) in enumerate(components(A),1):
  diagnostic=next(g for g in result['group_diagnostics'].to_dict('records') if g['group']==group)
  windows=[]
  for k in rr:
   contributions=[]
   for j in cc:
    ion=model['species'][j];formula=formula_text(ion['formula'])
    total=next((s for s in totals if s['group']==group and s['formula']==formula and s['charge']==ion['charge']),None)
    contributions.append({'ion':ion['ion_label'],'isotope_probability':float(A[k,j]),'fitted_signal_ions':float(A[k,j])*total['fitted_full_pattern_ions'] if total else None})
   windows.append({**fits[k],'contributions':contributions})
  for k in rr:
   if fits[k]['checked_species']<2:continue
   details.append({**fits[k],'group':group,'diagnostic':diagnostic,
    'contributions':[s for s in shares if s['range_number']==k+1],
    'related_windows':windows,
    'method':{'name':'Nonnegative Poisson maximum likelihood','equation':'Expected range counts = sum(isotope probability × fitted ion total) + background',
     'background':'Saved general background plus any accepted local fit for each range. The background is held fixed during the isotope fit.',
     'uncertainty':'95% conditional counting interval; see selected method for details.',
     'count_source':result['count_source'],
     'interpretation':'All connected isotope windows are fitted together. Signal share divides the fitted signal; allocated counts divide the observed counts using those fitted fractions. Contributions are estimates, not individual event identities.'}})
 details=json_safe(details)
 cache=result.get('display_spectrum') or {}
 x=cache.get('mass',[]);y=cache.get('counts',[])
 saved_background=result.get('project_background') or {}
 general=np.asarray(saved_background.get('background_counts',[]),float)
 local=np.zeros(len(x),float)
 if general.shape!=(len(x),):
  general=np.zeros(len(x),float)
 for fit in saved_background.get('local_fits',[]):
  curve=np.asarray(fit.get('local_background_counts',[]),float)
  if curve.shape==(len(x),):local+=curve
 for peak in details:peak['walkthrough']=explain_peak(peak)
 for peak in details:
  rr,cc=next((r,c) for g,(r,c) in enumerate(components(A),1) if g==peak['group'])
  related=[model['ranges'][k]['lower_mz'] for k in rr]+[model['ranges'][k]['upper_mz'] for k in rr]
  for j in cc:
   masses,probabilities=model['patterns'][j]
   related.extend(float(m) for m,a in zip(masses,probabilities) if a>0)
  lo=max(0.,min(related)-0.25);hi=max(related)+0.25
  index=[i for i,m in enumerate(x) if lo<=m<=hi]
  # Peak-preserving max sampling only for unusually dense display histograms.
  if len(index)>2500:
   stride=(len(index)+2499)//2500
   index=[max(index[k:k+stride],key=lambda i:y[i]) for k in range(0,len(index),stride)]
  peak['spectrum_plot']={'mass':[x[i] for i in index],'counts':[y[i] for i in index],
   'final_background':[float(general[i]+local[i]) for i in index],
   'lower':lo,'upper':hi,'ranges':[{'range_number':k+1,'lower':model['ranges'][k]['lower_mz'],
   'upper':model['ranges'][k]['upper_mz'],'shared':bool((A[k]>0).sum()>1),
   'shares':[s for s in shares if s['range_number']==k+1]}
   for k in rr if model['ranges'][k]['upper_mz']>lo and model['ranges'][k]['lower_mz']<hi],
   'fingerprints':[{'ion':model['species'][j]['ion_label'],
   'lines':[{'mass':float(m),'probability':float(a)} for m,a in zip(*model['patterns'][j]) if a>0 and lo<=m<=hi]}
   for j in cc]}
 return json_safe(details)
class App:
 def open_project(self,filename):
  path=Path(filename).expanduser().resolve()
  if path.suffix.lower()!='.json' or not path.is_file():raise ValueError('Choose an existing project JSON file.')
  project=json.loads(path.read_text());ep=project.get('epos_file') or ''
  if ep:
   candidate=Path(ep).expanduser();candidate=candidate if candidate.is_absolute() else path.parent/candidate
   ep=str(candidate.resolve()) if candidate.is_file() else ''
  saved=project.get('isotope_deconvolution') or {}
  data={'path':str(path),'epos_path':ep,'manual_share_overrides':saved.get('manual_share_overrides') or {},
        'manual_recalculation_pending':saved.get('manual_recalculation_pending',False)}
  if not saved.get('stale') and saved.get('shared_peak_details') and saved.get('method_runs',{}).get('mle'):
   data.update({'shared_peaks':saved['shared_peak_details'],'method_run':saved['method_runs']['mle'],
    'simple_range_choices':project.get('simple_range_choices') or {}})
  return data
 def choose_epos_path(self,filename):
  ep=Path(filename).expanduser().resolve()
  if not ep.is_file() or ep.suffix.lower()!='.epos':raise ValueError('Choose an existing .epos file.')
  if ep.stat().st_size%44:raise ValueError('This EPOS file does not contain complete 44-byte records.')
  return {'epos_path':str(ep)}
 def apply_manual_splits(self,payload,overrides):
  """Apply saved user shares to every method and its composition."""
  from compose_project import atomic_mass
  import copy
  peaks={r['range_id']:r for r in payload.get('shared_peak_details',[])}
  runs=payload.get('method_runs') or {}
  valid={}
  for rid,entry in overrides.items():
   peak=peaks.get(rid)
   if not peak or peak.get('diagnostic',{}).get('status')!='not_identifiable':continue
   candidates=peak['contributions'];values=entry.get('percentages',[])
   if len(values)!=len(candidates) or any(type(v) not in (int,float) or not math.isfinite(v) or v<0 or v>100 for v in values) or abs(sum(values)-100)>0.01:continue
   if entry.get('ions')!=[{'formula':c['ion_formula'],'charge':c['charge']} for c in candidates]:continue
   valid[rid]=entry
  payload['manual_share_overrides']=valid
  if not valid:return payload
  for rid,entry in valid.items():
   peak=peaks[rid];values=entry['percentages'];number=peak['range_number']
   net=max(0,float(peak['observed_ions'])-float(peak['fixed_background_ions']))
   window=next(w for w in peak['related_windows'] if w['range_number']==number)
   for c,v,w in zip(peak['contributions'],values,window['contributions']):
    c.setdefault('model_signal_share_percent',c.get('signal_share_percent'))
    c.update(status='manual_override',signal_share_percent=v,allocated_detected_ions=net*v/100,
             fitted_signal_ions=net*v/100,fraction_of_all_peak_counts_percent=100*net*v/100/peak['observed_ions'] if peak['observed_ions'] else 0)
   peak['manual_override']=True
   for r in peak.get('spectrum_plot',{}).get('ranges',[]):
    if r['range_number']==number:
     for c,v in zip(r.get('shares',[]),values):c.update(status='manual_override',signal_share_percent=v)
  for method,run in runs.items():
   if 'shares' not in run or 'ion_estimates' not in run:continue
   if 'model_baseline' not in run:
    run['model_baseline']={'ion_estimates':copy.deepcopy(run['ion_estimates']),
                           'element_composition':copy.deepcopy(run.get('element_composition',[])),
                           'shares':copy.deepcopy(run['shares']),
                           'uncertainty_samples':run.get('uncertainty_samples')}
   baseline=run['model_baseline'];ions=copy.deepcopy(baseline['ion_estimates']);atoms=copy.deepcopy(baseline['element_composition'])
   shares=copy.deepcopy(baseline['shares'])
   for rid,entry in valid.items():
    peak=peaks[rid];number=peak['range_number'];net=max(0,float(peak['observed_ions'])-float(peak['fixed_background_ions']))
    window=next(w for w in peak['related_windows'] if w['range_number']==number)
    for c,v,w in zip(peak['contributions'],entry['percentages'],window['contributions']):
     probability=float(w['isotope_probability'])
     if probability<=0:raise ValueError('Manual ion has no isotope probability in this range.')
     ion=next((x for x in ions if x['ion']==c['ion'] and x['charge']==c['charge']),None)
     if ion is None:
      ion={'ion':c['ion'],'formula':c.get('formula'),'charge':c['charge'],'ion_count':0,'status':'not_identifiable'}
      ions.append(ion)
     old=float(ion.get('ion_count') or 0);new=net*v/100/probability
     ion.update(ion_count=new,status='manual_override',fitted_full_pattern_ions=new)
     for key in ('ion_count_low95','ion_count_high95'):
      if ion.get(key) is not None:ion[key]+=new-old
     for element,quantity in c['ion_formula'].items():
      atom=next((x for x in atoms if x['element']==element),None)
      if atom is None:
       atom={'element':element,'atom_count':0};atoms.append(atom)
      atom['atom_count']=float(atom.get('atom_count') or 0)+(new-old)*quantity
     share=next((x for x in shares if x['range_number']==number and x['ion']==c['ion']),None)
     if share is None:
      share={'range_number':number,'ion':c['ion'],'formula':c.get('formula'),'ion_formula':c['ion_formula'],
             'charge':c['charge'],'signal_share_percent':None,'status':'not_identifiable'}
      shares.append(share)
     share.setdefault('model_signal_share_percent',share.get('signal_share_percent'))
     share.update(signal_share_percent=v,status='manual_override',allocated_detected_ions=net*v/100,
                  fitted_signal_ions=net*v/100,fraction_of_all_peak_counts_percent=100*net*v/100/peak['observed_ions'] if peak['observed_ions'] else 0)
   if any(x.get('ion_count') is None for x in ions) or any(x.get('atom_count') is None for x in atoms):
    run.update(ion_estimates=ions,shares=shares,composition_complete=False,
               uncertainty_note='Manual shares applied, but other unresolved ions prevent a complete composition for this method.')
    continue
   total=sum(float(x['atom_count']) for x in atoms);mass_total=sum(float(x['atom_count'])*atomic_mass(x['element']) for x in atoms)
   for atom in atoms:
    original=next((x for x in baseline['element_composition'] if x['element']==atom['element']),{})
    before={key:original.get(key) for key in ('atom_count','at_percent','wt_percent')}
    mass=float(atom['atom_count'])*atomic_mass(atom['element'])
    atom.update(at_percent=100*float(atom['atom_count'])/total, mass_contribution=mass,wt_percent=100*mass/mass_total)
    for key,old_value in before.items():
     if old_value is None:continue
     shift=atom[key]-old_value
     for bound in (key+'_low95',key+'_high95'):
      if atom.get(bound) is not None:atom[bound]+=shift
   # Rebuild the *conditional* composition distribution from the original
   # fitted draws and independently sampled observed counts in manually
   # assigned windows. A manual percentage is treated as fixed, not inferred.
   sample_rows=baseline.get('uncertainty_samples') or run.get('uncertainty_samples')
   identities=run.get('uncertainty_species') or []
   if sample_rows and identities:
    draws=np.asarray(sample_rows,float).copy()
    if draws.ndim==2 and draws.shape[1]==len(identities):
     unresolved=np.all(~np.isfinite(draws),axis=0)
     draws[:,unresolved]=0.
     rng=np.random.default_rng(2026)
     for rid,entry in valid.items():
      peak=peaks[rid];window=next(w for w in peak['related_windows'] if w['range_number']==peak['range_number'])
      sampled=np.maximum(rng.poisson(float(peak['observed_ions']),size=len(draws))-float(peak['fixed_background_ions']),0.)
      for c,v,w in zip(peak['contributions'],entry['percentages'],window['contributions']):
       j=next((ix for ix,item in enumerate(identities) if item['formula']==c['ion_formula'] and item['charge']==c['charge']),None)
       if j is not None:draws[:,j]=sampled*v/100/float(w['isotope_probability'])
     good=np.all(np.isfinite(draws),axis=1)
     if good.sum()>=max(20,len(draws)*.8):
      draws=draws[good]
      elements=[a['element'] for a in atoms]
      stoich=np.asarray([[i['formula'].get(e,0) for e in elements] for i in identities],float)
      atom_draws=draws@stoich
      mass=atom_draws*np.asarray([atomic_mass(e) for e in elements])
      at_draws=100*atom_draws/np.maximum(atom_draws.sum(axis=1)[:,None],1e-300)
      wt_draws=100*mass/np.maximum(mass.sum(axis=1)[:,None],1e-300)
      for k,atom in enumerate(atoms):
       for key,sample in (('atom_count',atom_draws),('at_percent',at_draws),('wt_percent',wt_draws)):
        atom[key+'_low95'],atom[key+'_high95']=map(float,np.percentile(sample[:,k],[2.5,97.5]))
      for ion in ions:
       j=next((ix for ix,item in enumerate(identities) if item['formula']==next((c['ion_formula'] for peak in peaks.values() for c in peak['contributions'] if c['ion']==ion['ion'] and c['charge']==ion['charge']),None) and item['charge']==ion['charge']),None)
       if j is not None:ion['ion_count_low95'],ion['ion_count_high95']=map(float,np.percentile(draws[:,j],[2.5,97.5]))
   run.update(ion_estimates=ions,element_composition=atoms,shares=shares,composition_complete=True,
              uncertainty_note='Point values use fixed user manual shares. The ± values use half a recalculated 95% counting interval at those fixed percentages; the min/max fields retain the wider all-splits scenario envelope. Background, candidates and range boundaries remain fixed. A model mismatch is not included in this statistical interval.')
  mle=runs.get('mle')
  if mle:
   payload['shares']=copy.deepcopy(mle['shares']);payload['ion_estimates']=copy.deepcopy(mle['ion_estimates'])
   payload['element_composition']=copy.deepcopy(mle['element_composition'])
  payload['manual_recalculation_pending']=False
  return payload
 def run(self,path,epos_path):
  p=Path(path).expanduser().resolve(); project=json.loads(p.read_text())
  if not epos_path:raise ValueError('Choose the EPOS file used for this project before running deconvolution.')
  ep=Path(epos_path).expanduser().resolve()
  if not ep.is_file() or ep.suffix.lower()!='.epos':raise ValueError('Choose an existing .epos file.')
  original_spectrum=project.get('spectrum_cache')
  original_ranges=project.get('range_editor')
  original_background=project.get('background_analysis')
  model=build_model(project,isotope_source='apav')
  bg,background_rows=background_for_ranges(project,model)
  result=analyse(project,isotope_source='apav',epos_path=ep,background_counts=bg,bootstrap=200,model=model)
  result['display_spectrum']=project.get('spectrum_cache')
  result['project_background']=project.get('background_analysis')
  result['range_fit']['general_background_ions']=[r['general'] for r in background_rows]
  result['range_fit']['local_background_ions']=[r['local'] for r in background_rows]
  ions,atoms,composition_note,composition_complete=composition_report(result)
  peaks=peak_details(result)
  payload=json_safe({'format':'aptpy-deconvoluted-range-analysis','version':2,'source_project':str(p),'source_epos':str(ep),'range_count':len(result['range_fit']),'shared_range_count':int((result['range_fit']['checked_species']>1).sum()),'warnings':result['warnings'],'ion_estimates':ions.to_dict('records'),'element_composition':atoms.to_dict('records'),'range_fit':result['range_fit'].to_dict('records'),'shares':result['shares'].to_dict('records'),'group_diagnostics':result['group_diagnostics'].to_dict('records')})
  payload['shared_peak_details']=peaks
  payload['analysis_settings']={'isotope_source':'apav','bootstrap_repeats':200,'count_source':result['count_source'],
   'background_source':'saved general and accepted local fits','background_integration':'fractional histogram boundary bins',
   'background_fixed':True}
  previous=project.get('isotope_deconvolution') or {}
  method_runs={}
  method_runs['mle']={'method':'mle','title':METHODS['mle'],'ion_estimates':payload['ion_estimates'],
                      'element_composition':payload['element_composition'],'shares':payload['shares'],
                      'group_diagnostics':payload['group_diagnostics'],
                      'composition_complete':composition_complete,
                      'uncertainty_samples':json_safe(result['bootstrap_species_samples']),
                      'uncertainty_species':[{'formula':i['formula'],'charge':i['charge'],'ion':i['ion_label']} for i in model['species']],
                      'uncertainty_note':composition_note+' Resolved estimates use 95% parametric bootstrap with fixed candidates and background.'}
  payload['method_runs']=method_runs
  payload=json_safe(payload)
  payload['manual_share_overrides']=previous.get('manual_share_overrides') or {}
  payload['manual_recalculation_pending']=bool(payload['manual_share_overrides'])
  def check(current):
   if (current.get('spectrum_cache')!=original_spectrum or
       current.get('range_editor')!=original_ranges or
       current.get('background_analysis')!=original_background):
    raise ValueError('The spectrum, ranges or background changed. Reload and rerun the analysis.')
  merge_project(p,{'isotope_deconvolution':json_safe(payload)},check=check)
  return json_safe({'output_path':str(p),'source_epos':str(ep),'count_source':result['count_source'],
   'range_count':len(result['range_fit']),'species_count':len(result['species_fit']),'shared_count':int((result['range_fit']['checked_species']>1).sum()),'composition':atoms.to_dict('records'),'ions':ions.to_dict('records'),'warnings':result['warnings'],'shared_peaks':peaks,'method_run':method_runs['mle'],
   'simple_range_choices':project.get('simple_range_choices') or {}})
 def choose_manual_split(self,path,range_id,percentages,method='mle'):
  p=Path(path).expanduser().resolve();project=json.loads(p.read_text())
  previous=project.get('isotope_deconvolution') or {}
  if previous.get('stale'):raise ValueError('Ranges changed. Rerun deconvolution first.')
  peak=next((x for x in previous.get('shared_peak_details',[]) if x['range_id']==range_id),None)
  if not peak or peak.get('diagnostic',{}).get('status')!='not_identifiable':raise ValueError('Only unidentifiable shared ranges accept a manual split.')
  candidates=peak['contributions']
  if not isinstance(percentages,list) or len(percentages)!=len(candidates) or any(type(v) not in (int,float) or not math.isfinite(v) or v<0 or v>100 for v in percentages) or abs(sum(percentages)-100)>0.01:
   raise ValueError('Enter a percentage from 0 to 100 for every ion; the total must equal 100%.')
  entry={'ions':[{'formula':c['ion_formula'],'charge':c['charge']} for c in candidates], 'percentages':percentages,'source':'user_manual_split'}
  overrides=dict(previous.get('manual_share_overrides') or {});overrides[range_id]=entry
  updated=dict(previous);updated['manual_share_overrides']=overrides;updated['manual_recalculation_pending']=True
  def check(current):
   if current.get('isotope_deconvolution')!=previous or current.get('range_editor')!=project.get('range_editor'):
    raise ValueError('The analysis changed. Reload before saving manual shares.')
  merge_project(p,{'isotope_deconvolution':json_safe(updated)},check=check)
  return {'manual_recalculation_pending':True,'manual_share_overrides':overrides}
 def recalculate_manual(self,path,method='mle'):
  p=Path(path).expanduser().resolve();project=json.loads(p.read_text())
  previous=project.get('isotope_deconvolution') or {}
  if previous.get('stale') or not previous.get('method_runs',{}).get('mle'):
   raise ValueError('Run deconvolution first, then recalculate manual shares.')
  updated=json.loads(json.dumps(previous))
  self.apply_manual_splits(updated,updated.get('manual_share_overrides') or {})
  def check(current):
   if current.get('isotope_deconvolution')!=previous or current.get('range_editor')!=project.get('range_editor'):
    raise ValueError('The analysis changed. Reload before recalculating.')
  merge_project(p,{'isotope_deconvolution':json_safe(updated)},check=check)
  return {'shared_peaks':updated['shared_peak_details'],'method_run':updated['method_runs'].get(method,updated['method_runs']['mle']),
          'manual_recalculation_pending':False,'manual_share_overrides':updated['manual_share_overrides'],
          'simple_range_choices':project.get('simple_range_choices') or {}}
 def run_london(self,path,epos_path):
  """Independent London overlap uncertainty output, preserving existing MLE."""
  p=Path(path).expanduser().resolve();project=json.loads(p.read_text())
  ep=Path(epos_path).expanduser().resolve()
  if not ep.is_file() or ep.suffix.lower()!='.epos':raise ValueError('Choose the matching EPOS file.')
  previous=project.get('isotope_deconvolution') or {}
  if previous.get('stale') or previous.get('source_epos')!=str(ep) or not previous.get('method_runs',{}).get('mle'):
   self.run(path,epos_path)
   project=json.loads(p.read_text());previous=project.get('isotope_deconvolution') or {}
  model=build_model(project,isotope_source='apav');bg,_=background_for_ranges(project,model)
  result=analyse(project,isotope_source='apav',epos_path=ep,background_counts=bg,bootstrap=600,seed=2019,model=model)
  ions,atoms,note,complete=composition_report(result)
  ion_rows=ions.to_dict('records');atom_rows=atoms.to_dict('records')
  mismatch={row['element'] for _,g in result['group_diagnostics'].iterrows() if g['status']=='model_misfit'
            for ion in result['model']['species'] if ion['ion_label'] in g['ions'].split(' / ')
            for row in [{'element':e} for e in ion['formula']]}
  manual_elements={e for _,g in result['group_diagnostics'].iterrows() if g['status']=='not_identifiable'
                   for ion in result['model']['species'] if ion['ion_label'] in g['ions'].split(' / ') for e in ion['formula']}
  for row in atom_rows:
   row['model_misfit']=row['element'] in mismatch
   row['manual_assignment_required']=row['element'] in manual_elements
  run=json_safe({'method':'london','title':'MLE — London overlap uncertainty',
   'ion_estimates':ion_rows,'element_composition':atom_rows,'shares':result['shares'].to_dict('records'),
   'group_diagnostics':result['group_diagnostics'].to_dict('records'),
   'composition_complete':complete,'uncertainty_note':note+' London (2019) overlap curvature (Fisher/Wald) is recorded in ion and group diagnostics. The table shows half the 95% Monte Carlo interval width from 600 Poisson refits of all connected isotope groups; each trial propagates molecular stoichiometry to at.% and wt.%. Background, candidate identities and range edges are fixed. A model-misfit flag means these conditional bounds are not a validated total uncertainty.',
   'uncertainty_samples':json_safe(result['bootstrap_species_samples']),
   'uncertainty_species':[{'formula':i['formula'],'charge':i['charge'],'ion':i['ion_label']} for i in model['species']],
   'uncertainty_model':'London 2019 conditional overlap Fisher information + parametric Monte Carlo (fixed background)'})
  updated=dict(previous);runs=dict(previous.get('method_runs') or {});runs['london']=run;updated['method_runs']=runs
  updated['manual_recalculation_pending']=bool(updated.get('manual_share_overrides'))
  def check(current):
   if (current.get('range_editor')!=project.get('range_editor') or current.get('background_analysis')!=project.get('background_analysis')
       or current.get('isotope_deconvolution')!=previous):raise ValueError('Analysis inputs changed; reload and rerun.')
  merge_project(p,{'isotope_deconvolution':json_safe(updated)},check=check)
  return {'method_run':run,'output_path':str(p),'shared_peaks':updated.get('shared_peak_details') or [],
          'simple_range_choices':project.get('simple_range_choices') or {}}
 def run_other(self,path,epos_path,method,anchor=None):
  if method=='london':return self.run_london(path,epos_path)
  if method not in METHODS or method=='mle':raise ValueError('Choose an alternative method.')
  p=Path(path).expanduser().resolve();project=json.loads(p.read_text())
  ep=Path(epos_path).expanduser().resolve()
  if not ep.is_file() or ep.suffix.lower()!='.epos':raise ValueError('Choose the matching EPOS file.')
  previous=project.get('isotope_deconvolution') or {}
  peaks=previous.get('shared_peak_details') or []
  has_background_preview=bool(peaks and ('final_background' in (peaks[0].get('spectrum_plot') or {}) or 'general_background' in (peaks[0].get('spectrum_plot') or {})))
  if previous.get('stale') or previous.get('source_epos')!=str(ep) or not has_background_preview:
   self.run(path,epos_path)
   project=json.loads(p.read_text());previous=project.get('isotope_deconvolution') or {}
  model=build_model(project,isotope_source='apav');bg,_=background_for_ranges(project,model)
  observed,_=count_ranges(model,project,epos_path=ep)
  result=run_method(method,project,model,observed,bg,epos_path=ep,repeats=100,anchor=anchor)
  ion_table,atom_table,composition_note,composition_complete=composition_report(result)
  ions=ion_table.to_dict('records');atoms=atom_table.to_dict('records')
  note=composition_note+' '+result['uncertainty_note']
  method_result=json_safe({'method':method,'title':METHODS[method],
     'ion_estimates':ions,'element_composition':atoms,'shares':result['shares'].to_dict('records'),
     'composition_complete':composition_complete,
     'range_fit':result['range_fit'].to_dict('records'),
     'group_diagnostics':result['group_diagnostics'].to_dict('records'),
     'fit_profiles':result['fit_profiles'],'uncertainty_note':note,
     'uncertainty_samples':json_safe(result['bootstrap_species_samples']),
     'uncertainty_species':[{'formula':i['formula'],'charge':i['charge'],'ion':i['ion_label']} for i in model['species']]})
  original_ranges=project['range_editor'];original_bg=project.get('background_analysis')
  original_spectrum=project.get('spectrum_cache');original_fit=previous
  def check(current):
   if (current.get('range_editor')!=original_ranges or current.get('background_analysis')!=original_bg
       or current.get('spectrum_cache')!=original_spectrum or current.get('isotope_deconvolution')!=original_fit):
    raise ValueError('The analysis inputs changed. Reload and rerun before comparing methods.')
  updated=dict(previous);runs=dict(updated.get('method_runs') or {});runs[method]=method_result
  runs.pop('em',None)
  updated['method_runs']=runs
  updated['manual_recalculation_pending']=bool(updated.get('manual_share_overrides'))
  merge_project(p,{'isotope_deconvolution':json_safe(updated)},check=check)
  return {'method_run':updated['method_runs'][method],'output_path':str(p),
          'shared_peaks':updated.get('shared_peak_details') or [],
          'simple_range_choices':project.get('simple_range_choices') or {}}
 def choose_simple_ion(self,path,range_id,assignment):
  p=Path(path).expanduser().resolve();project=json.loads(p.read_text())
  if (project.get('isotope_deconvolution') or {}).get('stale'):
   raise ValueError('Ranges changed. Rerun deconvolution first.')
  valid_selection(project,range_id,assignment)
  original_ranges=project['range_editor'];original_fit=project.get('isotope_deconvolution')
  selections=dict(project.get('simple_range_choices') or {});selections[range_id]=assignment
  def check(current):
   if current.get('range_editor')!=original_ranges or current.get('isotope_deconvolution')!=original_fit:
    raise ValueError('Ranges or fit changed. Reload and rerun before choosing an ion.')
  merge_project(p,{'simple_range_choices':selections},check=check)
  return {'simple_range_choices':selections}
 def export_simple(self,path):
  p=Path(path).expanduser().resolve();project=json.loads(p.read_text())
  result=export_simple_rrng(p,project)
  return {'path':result['path'],'range_count':result['range_count']}
def main():
 app=App();token=secrets.token_urlsafe(24)
 class H(BaseHTTPRequestHandler):
  def log_message(self,*a):pass
  def do_GET(self):
   raw=(ROOT/'index.html').read_text().replace('__TOKEN__',token).encode();self.send_response(200);self.send_header('Content-Type','text/html');self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
  def do_POST(self):
   if self.headers.get('X-Editor-Token')!=token:self.send_error(403);return
   try:
    b=json.loads(self.rfile.read(int(self.headers.get('Content-Length',0))) or '{}')
    if self.path=='/open':
     r=subprocess.run(['osascript','-e','POSIX path of (choose file with prompt "Open APT project JSON")'],capture_output=True,text=True)
     if r.returncode:
      if 'User canceled' in r.stderr:d={'cancelled':True}
      else:raise ValueError('File chooser failed: '+r.stderr.strip())
     else:d=app.open_project(r.stdout.strip())
    elif self.path=='/open_path':d=app.open_project(b['filename'])
    elif self.path=='/choose_epos':
     # AppleScript's "of type" expects a recognized file type/UTI, not an
     # arbitrary filename extension. It can gray out every .epos file.
     r=subprocess.run(['osascript','-e','POSIX path of (choose file with prompt "Choose the EPOS used for this APTpy project")'],capture_output=True,text=True)
     if r.returncode:
      if 'User canceled' in r.stderr:d={'cancelled':True}
      else:raise ValueError('File chooser failed: '+r.stderr.strip())
     else:d=app.choose_epos_path(r.stdout.strip())
    elif self.path=='/choose_epos_path':d=app.choose_epos_path(b['filename'])
    elif self.path=='/analyse':d=app.run(b['path'],b.get('epos_path'))
    elif self.path=='/analyse_method':d=app.run_other(b['path'],b.get('epos_path'),b['method'],b.get('anchor'))
    elif self.path=='/choose_simple_ion':d=app.choose_simple_ion(b['path'],b['range_id'],b['assignment'])
    elif self.path=='/choose_manual_split':d=app.choose_manual_split(b['path'],b['range_id'],b['percentages'],b.get('method','mle'))
    elif self.path=='/recalculate_manual':d=app.recalculate_manual(b['path'],b.get('method','mle'))
    elif self.path=='/export_simple_rrng':d=app.export_simple(b['path'])
    else:raise ValueError('Unknown action')
    raw=json.dumps(json_safe(d),allow_nan=False).encode();self.send_response(200);self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
   except Exception as e:
    raw=json.dumps({'error':str(e)}).encode();self.send_response(400);self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
 s=ThreadingHTTPServer(('127.0.0.1',0),H);url=f'http://127.0.0.1:{s.server_port}/';print(url,flush=True)
 if '--no-browser' not in sys.argv:webbrowser.open(url)
 s.serve_forever()
if __name__=='__main__':main()
