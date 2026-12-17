"""Local Background module service for APTpy V1.0.1."""
import hashlib
import json
import secrets
import subprocess
import sys
import threading
import webbrowser
from http.server import ThreadingHTTPServer, BaseHTTPRequestHandler
from pathlib import Path
import numpy as np
from model import load_project, fit_background
from apav_local import fit_apav_local
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from project_store import merge_project

ROOT = Path(__file__).parent

def choose(kind):
    script = 'POSIX path of (choose file with prompt "Load APTpy master project JSON")'
    r = subprocess.run(['osascript','-e',script],capture_output=True,text=True)
    if r.returncode:
        if '-128' in r.stderr: return None
        raise ValueError('The file dialog could not open: ' + r.stderr.strip())
    return r.stdout.strip()

class App:
    def __init__(self): self.path = None; self.result = None
    def load(self, path):
        source = Path(path).expanduser().resolve()
        project, x, y, digest = load_project(source)
        self.path, self.project, self.x, self.y, self.digest = source, project, x, y, digest
        self.result = None
        saved = project.get('background_analysis') or {}
        if (isinstance(saved, dict) and isinstance(saved.get('background_counts'), list)
                and len(saved['background_counts']) == len(x) and 'parameters' in saved
                and 'fit_domain' in saved):
            self.result = saved
        ranges = project['range_editor']['ranges']
        return {'name':source.name,'path':str(source),'mass':x.tolist(),'counts':y.tolist(),'bin_width':float(np.median(np.diff(x))), 'ranges':[{'id':r.get('id'),'lower_mz':r['lower_mz'],'upper_mz':r['upper_mz'],'assignment':r.get('assignment','')} for r in ranges], 'background':saved}
    def save_windows(self, windows):
        if self.path is None: raise ValueError('Load a project first.')
        if not isinstance(windows, list): raise ValueError('Regions must be a list.')
        selected = []
        for pair in windows:
            if not isinstance(pair, list) or len(pair) != 2: raise ValueError('Each region needs two boundaries.')
            lo, hi = map(float, pair)
            if not (np.isfinite(lo) and np.isfinite(hi) and 0 < lo < hi and self.x[0] <= lo and hi <= self.x[-1]):
                raise ValueError('Region boundaries must lie within the spectrum.')
            selected.append({'lower_mz':lo, 'upper_mz':hi})
        self._merge_background({'version':1, 'app_version':'1.0.80', 'status':'regions_selected', 'windows':selected})
        self.result = None
        return {'saved':True}
    def _merge_background(self, stored):
        def check(current):
            if (current.get('spectrum_cache') != self.project.get('spectrum_cache') or
                    current.get('range_editor') != self.project.get('range_editor')):
                raise ValueError('The spectrum or ranges changed. Reload the project before saving.')
            if current.get('background_analysis') != self.project.get('background_analysis'):
                raise ValueError('The background changed in another window. Reload the project before saving.')
        self.project = merge_project(self.path, {'background_analysis': stored}, check=check)
        self.digest = hashlib.sha256(self.path.read_bytes()).hexdigest()
    def fit(self, windows, model_key='power_law'):
        if self.path is None: raise ValueError('Load a project first.')
        self.result = fit_background(self.x,self.y,windows,self.project['range_editor']['ranges'],model_key=model_key)
        self.result['range_background_estimates'] = []
        for i,r in enumerate(self.project['range_editor']['ranges'],1):
            m = (self.x >= r['lower_mz']) & (self.x < r['upper_mz'])
            lo,hi = self.result['fit_domain']
            self.result['range_background_estimates'].append({'range_number':i,'range_id':r.get('id'), 'lower_mz':r['lower_mz'],'upper_mz':r['upper_mz'],'histogram_observed_counts':float(self.y[m].sum()),'model_background_counts':float(np.asarray(self.result['background_counts'])[m].sum()),'outside_fit_span':bool(r['lower_mz']<lo or r['upper_mz']>hi),'count_source':'cached histogram bin centres; not raw event integration'})
        stored = dict(self.result, version=1, app_version='1.0.80', local_fits=[])
        self._merge_background(stored)
        return self.result
    def local_preview(self, body):
        if self.result is None: raise ValueError('Fit the general background first.')
        ranges = self.project['range_editor']['ranges']
        target_indices = body.get('target_indices')
        for existing in self.project['background_analysis'].get('local_fits', []):
            if set(existing['target_indices']) & set(target_indices or []):
                raise ValueError('A selected range already has a local fit. Remove it before refitting that range.')
        return fit_apav_local(self.x, self.y, self.result['background_counts'], ranges,
                              body.get('fit_window'), target_indices,
                              body.get('model_key', 'shifted_power_law'), body.get('manual_value'))
    def local_accept(self, body):
        fit = self.local_preview(body)
        stored = dict(self.project['background_analysis'])
        stored['app_version'] = '1.0.80'
        stored['local_fits'] = [*stored.get('local_fits', []), fit]
        self._update_local_totals(stored)
        self._merge_background(stored)
        self.result = stored
        return stored
    def local_remove(self, index):
        if self.result is None: raise ValueError('Fit the general background first.')
        stored = dict(self.project['background_analysis'])
        stored['app_version'] = '1.0.80'
        fits = list(stored.get('local_fits', []))
        if type(index) is not int or index < 0 or index >= len(fits):
            raise ValueError('Invalid local fit selection.')
        fits.pop(index)
        stored['local_fits'] = fits
        self._update_local_totals(stored)
        self._merge_background(stored)
        self.result = stored
        return stored
    def _update_local_totals(self, stored):
        estimates = [dict(row) for row in stored['range_background_estimates']]
        for row in estimates:
            row['additional_local_counts'] = 0.
            row['net_estimated_counts'] = row['histogram_observed_counts'] - row['model_background_counts']
        for fit in stored['local_fits']:
            for target in fit['targets']:
                row = estimates[target['range_index']]
                row['additional_local_counts'] += target['additional_local_counts']
                row['net_estimated_counts'] -= target['additional_local_counts']
        stored['range_background_estimates'] = estimates

def main():
    app, token, lock = App(), secrets.token_urlsafe(32), threading.Lock()
    class Handler(BaseHTTPRequestHandler):
        def log_message(self,*args): pass
        def reply(self,status,obj):
            raw=json.dumps(obj,allow_nan=False).encode(); self.send_response(status)
            self.send_header('Content-Type','application/json'); self.send_header('Cache-Control','no-store')
            self.send_header('Content-Length',str(len(raw))); self.end_headers(); self.wfile.write(raw)
        def do_GET(self):
            if self.path.split('?')[0]!='/': self.send_error(404); return
            raw=(ROOT/'index.html').read_text().replace('__TOKEN__',token).encode(); self.send_response(200)
            self.send_header('Content-Type','text/html; charset=utf-8'); self.send_header('Cache-Control','no-store')
            self.send_header('Content-Length',str(len(raw))); self.end_headers(); self.wfile.write(raw)
        def do_POST(self):
            if self.headers.get('X-Editor-Token')!=token: self.reply(403,{'error':'Unauthorized'}); return
            try:
                length=int(self.headers.get('Content-Length',0))
                if length>1_000_000: raise ValueError('Request too large.')
                body=json.loads(self.rfile.read(length) or '{}')
                with lock:
                    if self.path=='/open':
                        path=body.get('path') or choose('file')
                        result=app.load(path) if path else {'cancelled':True}
                    elif self.path=='/fit': result=app.fit(body.get('windows'), body.get('model_key', 'power_law'))
                    elif self.path=='/windows': result=app.save_windows(body.get('windows'))
                    elif self.path=='/local/preview': result=app.local_preview(body)
                    elif self.path=='/local/accept': result=app.local_accept(body)
                    elif self.path=='/local/remove': result=app.local_remove(body.get('index'))
                    else: raise ValueError('Unknown action')
                self.reply(200,result)
            except Exception as e: self.reply(400,{'error':str(e)})
    server=ThreadingHTTPServer(('127.0.0.1',0),Handler)
    url=f'http://127.0.0.1:{server.server_port}/'; print(url,flush=True)
    if '--no-browser' not in sys.argv: webbrowser.open(url)
    server.serve_forever()

if __name__=='__main__': main()
