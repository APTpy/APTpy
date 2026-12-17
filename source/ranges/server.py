import json, os, sys, secrets, threading, webbrowser, subprocess, tempfile, hashlib, math
from pathlib import Path
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from range_formats import validate_ranges, selected_ions
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from project_store import merge_project

ROOT=Path(__file__).parent

def range_file_paths(project_path):
    name = project_path.name
    for suffix in ('_APTpy.json', '_candidate list.json', '.apt-project.json', '.json'):
        if name.endswith(suffix):
            name = name[:-len(suffix)]
            break
    return project_path.with_name(name + '_range file.json')

def pending_range_path(project_path):
    return range_file_paths(project_path).with_name(
        range_file_paths(project_path).stem + '.unsaved.json')


def atomic_write(path, raw):
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name,dir=path.parent)
    try:
        with os.fdopen(fd,'wb') as f:
            f.write(raw);f.flush();os.fsync(f.fileno())
        if path.exists():os.chmod(tmp,path.stat().st_mode)
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)

def encoded(data):return (json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode()
def candidate_revision(data):
    """Version only the ion families needed by the range editor."""
    snapshot = {'selected_ions':data.get('selected_ions', []),
                'unknown_peak_positions':data.get('unknown_peak_positions', [])}
    return hashlib.sha256(json.dumps(snapshot, sort_keys=True, ensure_ascii=False,
                                    separators=(',', ':'), allow_nan=False).encode()).hexdigest()

def spectrum_id(data):
    spectrum=data['spectrum_cache']
    return hashlib.sha256(json.dumps([[float(x) for x in spectrum[k]] for k in ('mass','counts')],separators=(',',':'),allow_nan=False).encode()).hexdigest()

class Project:
    def __init__(self):self.path=None;self.data=None;self.fingerprint=None
    def load(self,path):
        p=Path(path).expanduser().resolve();raw=p.read_bytes();d=json.loads(raw)
        s=d.get('spectrum_cache') or {}
        if not s.get('mass') or len(s['mass'])!=len(s.get('counts',[])):raise ValueError('This project has no valid cached spectrum.')
        notice='';sidecar=range_file_paths(p)
        legacy=p.with_name(p.name+'.ranges-backup.json')
        restore_from=sidecar if sidecar.exists() else legacy
        if 'range_editor' not in d and restore_from.exists():
            backup=json.loads(restore_from.read_bytes())
            if backup.get('spectrum_sha256')==spectrum_id(d):
                validate_ranges(backup['range_editor']['ranges']);d['range_editor']=backup['range_editor']
                notice='Ranges restored from the independent range backup. Existing ion assignments were preserved; review them after candidate changes.'
            else:notice='A range backup exists for a different spectrum and was not restored.'
        if 'range_editor' in d:
            validate_ranges(d['range_editor']['ranges'])
        pending_recovered=False
        view=d
        pending_path=pending_range_path(p)
        if pending_path.exists():
            try:
                pending=json.loads(pending_path.read_bytes())
                if (pending['spectrum_sha256']==spectrum_id(d)
                    and pending.get('base_range_editor')==d.get('range_editor')):
                    validate_ranges(pending['range_editor']['ranges'])
                    view={**d,'range_editor':pending['range_editor']}
                    pending_recovered=True
                    notice='Unsaved range edits recovered; saving them to the project now.'
                else:
                    notice=('An unsaved range backup exists, but the project changed. '
                            'The backup was kept for manual review: '+str(pending_path))
            except (OSError, ValueError, KeyError, TypeError) as error:
                notice='An unsaved range backup could not be loaded: '+str(error)
        self.path=p;self.data=d;self.fingerprint=hashlib.sha256(raw).hexdigest()
        return {'name':p.name,'path':str(p),'project':view,'notice':notice,
                'pending_recovered':pending_recovered,'candidate_revision':candidate_revision(d)}
    def background_overlay(self):
        """Read the current saved curves without mutating ranges or project state."""
        if not self.path:
            raise ValueError('Load a project first.')
        current=json.loads(self.path.read_bytes())
        if spectrum_id(current)!=spectrum_id(self.data):
            raise ValueError('The spectrum changed. Reload the project before showing background.')
        saved=current.get('background_analysis') or {}
        if not isinstance(saved,dict) or not saved.get('parameters') or not isinstance(saved.get('background_counts'),list):
            raise ValueError('Background has not been defined yet. Define it in the Background step, then return here.')
        spectrum=current['spectrum_cache'];x=spectrum['mass'];general=saved['background_counts']
        if len(general)!=len(x) or any(not isinstance(v,(int,float)) or not math.isfinite(v) or v<0 for v in general):
            raise ValueError('Saved background does not match this spectrum. Refit it in the Background step.')
        ranges={r.get('id'):r for r in (current.get('range_editor') or {}).get('ranges',[]) if r.get('id')}
        corrections=[0.0]*len(x);local_windows=[];changed_targets=[]
        for fit in saved.get('local_fits',[]):
            curve=fit.get('local_background_counts')
            if not isinstance(curve,list) or len(curve)!=len(x) or any(not isinstance(v,(int,float)) or not math.isfinite(v) for v in curve):
                raise ValueError('A saved local background does not match this spectrum. Refit it in the Background step.')
            for target in fit.get('targets',[]):
                r=ranges.get(target.get('range_id'))
                lo,hi=float(target['lower_mz']),float(target['upper_mz'])
                if r is None or abs(lo-r['lower_mz'])>1e-7 or abs(hi-r['upper_mz'])>1e-7:
                    changed_targets.append(target.get('range_id'))
                # Display the saved correction on its *original* target interval.
                # Moving a range must not silently move or erase the fitted curve.
                local_windows.append({'range_id':target.get('range_id'),'lower_mz':lo,'upper_mz':hi})
                for i,m in enumerate(x):
                    if lo<=m<hi:corrections[i]+=curve[i]
        final=[g+local for g,local in zip(general,corrections)]
        if any(not math.isfinite(v) or v<0 for v in final):
            raise ValueError('The saved final background is invalid. Review it in the Background step.')
        warnings=[]
        if changed_targets:warnings.append(str(len(set(changed_targets)))+' local correction(s) remain at their original range boundaries. Review them before recalculating composition.')
        elif saved.get('stale'):warnings.append('These are saved background curves from before the range edit. Check the fit if the edited range crosses a background fitting region.')
        return {'general':general,'final':final,'local_windows':local_windows,
                'local_count':len(saved.get('local_fits',[])),'warnings':warnings}

    def refresh_candidates(self, revision):
        if not self.path:
            raise ValueError('Open a project first.')
        current = json.loads(self.path.read_bytes())
        if spectrum_id(current) != spectrum_id(self.data):
            raise ValueError('The spectrum changed. Reopen this project.')
        if current.get('range_editor') != self.data.get('range_editor'):
            raise ValueError('Ranges changed in another window. Reopen this project.')
        self.data = current
        latest = candidate_revision(current)
        return {'changed':latest != revision, 'candidate_revision':latest,
                'selected_ions':current.get('selected_ions', []) if latest != revision else None,
                'unknown_peak_positions':current.get('unknown_peak_positions', []) if latest != revision else None}

    def save(self,ranges,export_record=None):
        if not self.path:raise ValueError('Open a project first.')
        validate_ranges(ranges)
        for r in ranges:
            if isinstance(r.get('ion_candidates'),list):
                r['ions']=selected_ions(r)
        editor=dict(self.data.get('range_editor',{}));editor.update({'version':1,'units':'Da/e','ranges':ranges})
        if export_record is not None:editor['last_export']=export_record
        def check(current):
            if spectrum_id(current)!=spectrum_id(self.data):
                raise ValueError('The spectrum changed in another module. Reopen this project before saving ranges.')
            if current.get('range_editor')!=self.data.get('range_editor'):
                raise ValueError('Ranges changed in another window. Reopen the project before saving.')
            previous_ranges=(current.get('range_editor') or {}).get('ranges',[])
            if editor['ranges'] != previous_ranges:
                # Ion labels do not change the fitted background. Boundary
                # changes can alter excluded fit bins and local target windows.
                geometry=lambda rs: sorted((str(r.get('id')),float(r['lower_mz']),float(r['upper_mz'])) for r in rs)
                if geometry(editor['ranges']) != geometry(previous_ranges):
                    if isinstance(current.get('background_analysis'),dict):
                        updates['background_analysis']={**current['background_analysis'],'stale':True}
                if isinstance(current.get('isotope_deconvolution'),dict):
                    updates['isotope_deconvolution']={**current['isotope_deconvolution'],'stale':True}
        updates={'range_editor':editor}
        previous_editor=self.data.get('range_editor')
        pending_path=pending_range_path(self.path)
        try:
            d=merge_project(self.path,updates,check=check)
        except Exception as error:
            pending={'spectrum_sha256':spectrum_id(self.data),
                     'base_range_editor':previous_editor,'range_editor':editor}
            try:
                atomic_write(pending_path,encoded(pending))
            except OSError as backup_error:
                raise RuntimeError(str(error)+'; unsaved range backup also failed: '
                                   +str(backup_error)) from error
            raise
        if pending_path.exists():
            try:
                pending=json.loads(pending_path.read_bytes())
                if (pending.get('spectrum_sha256')==spectrum_id(self.data)
                    and pending.get('base_range_editor')==previous_editor):
                    pending_path.unlink()
            except (OSError, ValueError, TypeError):
                pass
        self.data=d;self.fingerprint=hashlib.sha256(self.path.read_bytes()).hexdigest()
        return {'saved':True,'project':str(self.path)}

def main():
    project=Project();token=secrets.token_urlsafe(32);lock=threading.Lock()
    class Handler(BaseHTTPRequestHandler):
        def log_message(self,*a):pass
        def reply(self,status,obj):
            raw=json.dumps(obj,ensure_ascii=False).encode();self.send_response(status);self.send_header('Content-Type','application/json');self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
        def do_GET(self):
            if self.path.split('?')[0]!='/':self.send_error(404);return
            raw=(ROOT/'index.html').read_text().replace('__TOKEN__',token).encode();self.send_response(200);self.send_header('Content-Type','text/html; charset=utf-8');self.send_header('Cache-Control','no-store');self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
        def do_POST(self):
            if self.headers.get('X-Editor-Token')!=token:self.reply(403,{'error':'Unauthorized'});return
            try:
                body=json.loads(self.rfile.read(int(self.headers.get('Content-Length',0))) or '{}')
                with lock:
                    if self.path=='/open':
                        path=body.get('path')
                        if not path:
                            result=subprocess.run(['osascript','-e','POSIX path of (choose file with prompt "Open an APT project JSON")'],capture_output=True,text=True)
                            if result.returncode:self.reply(200,{'cancelled':True});return
                            path=result.stdout.strip()
                        result=project.load(path)
                    elif self.path=='/save':result=project.save(body['ranges'])
                    elif self.path=='/refresh':result=project.refresh_candidates(body.get('candidate_revision'))
                    elif self.path=='/background_overlay':result=project.background_overlay()
                    else:raise ValueError('Unknown action')
                self.reply(200,result)
            except Exception as e:self.reply(400,{'error':str(e)})
    server=ThreadingHTTPServer(('127.0.0.1',0),Handler);url='http://127.0.0.1:%s/'%server.server_port
    print(url,flush=True)
    if '--no-browser' not in sys.argv:webbrowser.open(url)
    server.serve_forever()
if __name__=='__main__':main()
