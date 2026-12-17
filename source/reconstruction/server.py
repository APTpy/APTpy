"""Module 5: interactive atomic positions using an EPOS and RRNG/APTpy project."""
import json
import math
import secrets
import subprocess
import sys
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path

import plotly.graph_objects as go
from plotly.subplots import make_subplots
import numpy as np

from model import elements,open_epos,read_project,read_probabilistic_project,available_methods,read_rrng,sample_element,concentration_grids,ranged_bounds
from local_deconvolution import local_assignments

ROOT=Path(__file__).parent


def choose_file(prompt):
    result=subprocess.run(['osascript','-e',f'POSIX path of (choose file with prompt "{prompt}")'],capture_output=True,text=True)
    if result.returncode:
        if '-128' in result.stderr:return None
        raise ValueError('File chooser failed: '+result.stderr.strip())
    return Path(result.stdout.strip()).expanduser().resolve()


class Reconstruction:
    def __init__(self):
        self.epos=None;self.range_path=None;self.rows=None;self.meta={};self.figure=None;self.plot_html=None;self.settings=None
        self.source_kind=None

    def load(self,kind):
        if kind not in ('epos','rrng','json'):raise ValueError('Unknown file type.')
        selected=choose_file({'epos':'Choose reconstructed EPOS','rrng':'Choose range file RRNG','json':'Choose APTpy project JSON'}[kind])
        if selected is None:return {'cancelled':True}
        if kind=='epos':
            records=open_epos(selected);self.epos=selected;count=len(records)
        else:
            if kind=='rrng':rows,meta=read_rrng(selected)
            else:rows,meta=read_project(selected)
            self.rows,self.meta,self.range_path=rows,meta,selected
            self.source_kind=kind
            if kind=='json' and meta.get('epos') and self.epos is None:
                candidate=Path(meta['epos']);open_epos(candidate);self.epos=candidate
            count=None
        self.figure=self.plot_html=self.settings=None
        return {'epos':str(self.epos) if self.epos else None,
                'range_source':str(self.range_path) if self.range_path else None,
                'event_count':count,'range_count':len(self.rows) if self.rows else 0,
                'skipped_ranges':self.meta.get('unresolved',0),'elements':elements(self.rows) if self.rows else [],
                'source_kind':self.source_kind,
                'methods':available_methods(self.range_path) if self.source_kind=='json' else []}

    def plot(self,settings,cameras=None,axes=None):
        if self.epos is None:raise ValueError('Load the matching EPOS with XYZ coordinates.')
        if not self.rows:raise ValueError('Load an RRNG or APTpy project JSON with ranges.')
        if not isinstance(settings,dict) or not isinstance(settings.get('panels'),list) or not 1<=len(settings['panels'])<=16:
            raise ValueError('Choose 1–16 reconstruction views.')
        panels=settings['panels']
        # Read older saved views with their former global controls.
        for panel in panels:
            for key,default in [('assignment','range'),('method',''),('limit',100000),('size',1.5),
                                ('opacity',.7),('voxel',2),('sigma',1)]:
                panel.setdefault(key,settings.get(key,default))
        records=open_epos(self.epos)
        base_rows,base_meta=(read_project(self.range_path) if self.source_kind=='json' else read_rrng(self.range_path))
        row_sets={('range',''):(base_rows,base_meta)}
        def row_key(panel):
            mode=panel['assignment']
            if mode=='range':return ('range','')
            if mode=='probabilistic':return (mode,panel.get('method'))
            try:return ('local',panel.get('neighbor_type','knn'),int(panel.get('neighbors',100)),float(panel.get('radius',2)))
            except (TypeError,ValueError,OverflowError):raise ValueError('Enter valid local neighborhood settings.')
        for index,panel in enumerate(panels,1):
            mode=panel.get('assignment')
            if mode not in ('range','probabilistic','local'):raise ValueError(f'View {index}: choose an assignment model.')
            if mode=='probabilistic':
                if self.source_kind!='json':raise ValueError(f'View {index}: load an APTpy project JSON for probability assignment.')
                method=panel.get('method');key=row_key(panel)
                if key not in row_sets:
                    fitted=(json.loads(self.range_path.read_text(encoding='utf-8')).get('isotope_deconvolution') or {}).get('source_epos')
                    if fitted and Path(fitted).is_file() and Path(fitted).resolve()!=self.epos.resolve():
                        raise ValueError('The selected EPOS differs from the EPOS used for saved deconvolution shares.')
                    row_sets[key]=read_probabilistic_project(self.range_path,method)
                if row_sets[key][1].get('unresolved'):
                    raise ValueError(f'View {index}: some shared ranges lack valid saved shares.')
            if mode=='local':
                if self.source_kind!='json':raise ValueError(f'View {index}: load an APTpy project JSON for local MLE.')
                key=row_key(panel)
                if key not in row_sets:
                    row_sets[key]=local_assignments(self.range_path,records,
                        kind=key[1],neighbors=key[2],radius=key[3])
            rows,_=row_sets[row_key(panel)]
            if panel.get('element') not in elements(rows) or panel.get('mode') not in ('dots','concentration'):
                raise ValueError(f'View {index}: choose an available element and display type.')
            color=panel.get('color','')
            if not isinstance(color,str) or len(color)!=7 or color[0]!='#' or any(c not in '0123456789abcdefABCDEF' for c in color[1:]):
                raise ValueError(f'View {index}: choose a valid colour.')
            try:
                limit=int(panel['limit']);size=float(panel['size']);opacity=float(panel['opacity'])
                voxel=float(panel['voxel']);sigma=float(panel['sigma'])
            except (TypeError,ValueError,OverflowError):raise ValueError(f'View {index}: enter valid numeric settings.')
            if not 100<=limit<=500000 or not math.isfinite(size) or not .5<=size<=8 or not math.isfinite(opacity) or not .05<=opacity<=1:
                raise ValueError(f'View {index}: use 100–500,000 dots, 0.5–8 px size, and 0.05–1 opacity.')
            if not math.isfinite(voxel) or not .2<=voxel<=10 or not math.isfinite(sigma) or not .2<=sigma<=20:
                raise ValueError(f'View {index}: voxel size must be 0.2–10 nm and Gaussian σ 0.2–20 nm.')
        bounds=ranged_bounds(records,base_rows)
        n=len(panels);cols=1 if n==1 else 2;grid_rows=math.ceil(n/cols)
        specs=[[{'type':'scene'} if r*cols+c<n else None for c in range(cols)] for r in range(grid_rows)]
        titles=[f"{p['element']} · {'Atomic dots' if p['mode']=='dots' else 'Smoothed concentration'}" for p in panels]
        fig=make_subplots(rows=grid_rows,cols=cols,specs=specs,subplot_titles=titles,
                          horizontal_spacing=.04,vertical_spacing=min(.08,.2/grid_rows))
        summary=[];grid_cache={}
        for index,panel in enumerate(panels,1):
            mode=panel['assignment'];key=row_key(panel)
            rows,meta=row_sets[key]
            element=panel['element'];color=panel['color']
            limit=int(panel['limit']);size=float(panel['size']);opacity=float(panel['opacity'])
            voxel=float(panel['voxel']);sigma=float(panel['sigma'])
            grid_row=(index-1)//cols+1;grid_col=(index-1)%cols+1
            if panel['mode']=='dots':
                xyz,total=sample_element(records,rows,element,limit)
                fig.add_trace(go.Scatter3d(x=xyz[:,0],y=xyz[:,1],z=xyz[:,2],mode='markers',name=element,
                              marker=dict(size=size,color=color,opacity=opacity)),row=grid_row,col=grid_col)
                summary.append(f'View {index} ({element}): {len(xyz):,} dots of {total:,} ions')
            else:
                cache_key=(key,voxel,sigma)
                if cache_key not in grid_cache:
                    selected=[p['element'] for p in panels if p['mode']=='concentration'
                              and row_key(p)==key
                              and float(p['voxel'])==voxel and float(p['sigma'])==sigma]
                    grid_cache[cache_key]=concentration_grids(records,rows,selected,voxel,sigma)
                centres,grids,ranged=grid_cache[cache_key];values=grids[element]
                positive=values[values>0]
                if not len(positive):
                    raise ValueError(f'View {index}: no usable concentration grid. Increase voxel width or check ranges.')
                upper=float(np.percentile(positive,99.5));lower=float(min(np.percentile(positive,10),upper*.5))
                if upper-lower<.01:lower=max(0.,upper-1.)
                X,Y,Z=np.meshgrid(*centres,indexing='ij')
                fig.add_trace(go.Volume(x=X.ravel(),y=Y.ravel(),z=Z.ravel(),value=values.ravel(),
                              isomin=lower,isomax=upper,surface_count=12,
                              caps=dict(x_show=False,y_show=False,z_show=False),showscale=False,
                              colorscale=[[0,'#f2f7fa'],[1,color]],opacity=min(opacity*.17,.14),name=element),
                              row=grid_row,col=grid_col)
                summary.append(f'View {index} ({element}): smoothed concentration, {ranged:,} ions')
            scene='scene' if index==1 else f'scene{index}'
            scene_config=dict(xaxis=dict(title='X (nm)',range=bounds[0]),
                              yaxis=dict(title='Y (nm)',range=bounds[1]),
                              zaxis=dict(title='Z (nm)',range=bounds[2]),aspectmode='data')
            if isinstance(cameras,dict) and isinstance(cameras.get(scene),dict):scene_config['camera']=cameras[scene]
            if isinstance(axes,dict) and axes.get(scene) is False:
                for axis in ('xaxis','yaxis','zaxis'):scene_config[axis]['visible']=False
            fig.update_layout(**{scene:scene_config})
            if mode=='probabilistic':
                summary.append(f'View {index}: {panel["method"]}, fixed random seed 42')
                summary.extend(meta.get('warnings',[]))
            elif mode=='local':
                summary.append(f'View {index}: local MLE, {meta["local_assigned"]:,}/{meta["shared_events"]:,} shared ions assigned; {meta["unresolved"]:,} unresolved')
                summary.extend(meta.get('warnings',[]))
        height=580*grid_rows+80
        scenes=['scene' if i==1 else f'scene{i}' for i in range(1,n+1)]
        fig.update_layout(height=height,showlegend=False,margin=dict(l=0,r=0,t=60,b=0),
                          paper_bgcolor='white',uirevision='aptpy-3d',
                          updatemenus=[dict(type='buttons',direction='right',x=0,y=1.12,
                            buttons=[dict(label='Show axes',method='relayout',args=[{
                              scene+'.'+axis+'.visible':True for scene in scenes
                              for axis in ('xaxis','yaxis','zaxis')}]),
                              dict(label='Hide axes',method='relayout',args=[{
                              scene+'.'+axis+'.visible':False for scene in scenes
                              for axis in ('xaxis','yaxis','zaxis')}])])])
        self.figure=fig;self.settings=settings
        self._refresh_html()
        return {'summary':summary,'height':height}

    def _refresh_html(self):
        capture="""var gd=document.getElementById('{plot_id}');
        window.aptpyView={cameras:{},axes:{}};
        const scenes=Array.from({length:SCENE_COUNT},(_,i)=>i?'scene'+(i+1):'scene');
        for(const s of scenes){if(gd._fullLayout[s]?.camera)window.aptpyView.cameras[s]=gd._fullLayout[s].camera;}
        gd.on('plotly_relayout',function(e){for(const s of scenes){
          if(e[s+'.camera'])window.aptpyView.cameras[s]=e[s+'.camera'];
          if(Object.prototype.hasOwnProperty.call(e,s+'.xaxis.visible'))window.aptpyView.axes[s]=e[s+'.xaxis.visible'];
        }});""".replace('SCENE_COUNT',str(len(self.settings['panels'])))
        self.plot_html=self.figure.to_html(full_html=True,include_plotlyjs=True,
                              config={'scrollZoom':True,'displaylogo':False},post_script=capture)

    def apply_view(self,cameras,axes):
        if self.figure is None:raise ValueError('Plot the reconstruction before saving the view.')
        cameras=cameras if isinstance(cameras,dict) else {};axes=axes if isinstance(axes,dict) else {}
        for i in range(1,len(self.settings['panels'])+1):
            scene='scene' if i==1 else f'scene{i}'
            if isinstance(cameras.get(scene),dict):self.figure.update_layout(**{scene+'_camera':cameras[scene]})
            if isinstance(axes.get(scene),bool):
                self.figure.update_layout(**{scene+'_'+axis+'_visible':axes[scene] for axis in ('xaxis','yaxis','zaxis')})
        self._refresh_html()
        return cameras,axes

    def save_view(self,cameras,axes):
        cameras,axes=self.apply_view(cameras,axes)
        result=subprocess.run(['osascript','-e','POSIX path of (choose file name with prompt "Save APTpy 3D view" default name "APTpy_3D_view.json")'],capture_output=True,text=True)
        if result.returncode:
            if '-128' in result.stderr:return {'cancelled':True}
            raise ValueError('Save dialog failed: '+result.stderr.strip())
        path=Path(result.stdout.strip()).expanduser()
        if path.suffix.lower()!='.json':path=path.with_suffix('.json')
        saved={'format':'aptpy-3d-view','version':1,'epos':str(self.epos),'ranges':str(self.range_path),
               'settings':self.settings,'cameras':cameras,'axes':axes}
        path.write_text(json.dumps(saved,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
        return {'path':str(path.resolve())}

    def load_view(self):
        path=choose_file('Open saved APTpy 3D view JSON')
        if path is None:return {'cancelled':True}
        saved=json.loads(path.read_text(encoding='utf-8'))
        if saved.get('format')!='aptpy-3d-view' or saved.get('version')!=1:
            raise ValueError('This is not a saved APTpy 3D view.')
        ep=Path(saved['epos']);rp=Path(saved['ranges']);open_epos(ep)
        if rp.suffix.lower()=='.rrng':rows,meta=read_rrng(rp)
        else:rows,meta=read_project(rp)
        self.epos,self.range_path,self.rows,self.meta=ep,rp,rows,meta
        self.source_kind='rrng' if rp.suffix.lower()=='.rrng' else 'json'
        result=self.plot(saved['settings'],saved.get('cameras'),saved.get('axes'))
        return {**result,'settings':saved['settings'],'epos':str(ep),'range_source':str(rp),
                'range_count':len(rows),'skipped_ranges':meta.get('unresolved',0),'elements':elements(rows),
                'source_kind':self.source_kind,
                'methods':available_methods(rp) if self.source_kind=='json' else []}

    def save(self,cameras=None,axes=None):
        if self.plot_html is None:raise ValueError('Plot the reconstruction before saving.')
        self.apply_view(cameras,axes)
        result=subprocess.run(['osascript','-e','POSIX path of (choose file name with prompt "Save interactive 3D plot" default name "APTpy_3D_atoms.html")'],capture_output=True,text=True)
        if result.returncode:
            if '-128' in result.stderr:return {'cancelled':True}
            raise ValueError('Save dialog failed: '+result.stderr.strip())
        target=Path(result.stdout.strip()).expanduser()
        if target.suffix.lower()!='.html':target=target.with_suffix('.html')
        target.write_text(self.plot_html,encoding='utf-8')
        return {'path':str(target.resolve())}


def main():
    app=Reconstruction();token=secrets.token_urlsafe(24)
    class Handler(BaseHTTPRequestHandler):
        def log_message(self,*args):pass
        def respond(self,status,payload):
            raw=json.dumps(payload,allow_nan=False).encode();self.send_response(status)
            self.send_header('Content-Type','application/json; charset=utf-8');self.send_header('Cache-Control','no-store')
            self.send_header('Content-Length',str(len(raw)));self.end_headers();self.wfile.write(raw)
        def do_GET(self):
            if self.path=='/':
                raw=(ROOT/'index.html').read_text().replace('__TOKEN__',token).encode()
            elif self.path.split('?',1)[0]=='/plot' and app.plot_html is not None:
                raw=app.plot_html.encode()
            else:self.send_error(404);return
            self.send_response(200);self.send_header('Content-Type','text/html; charset=utf-8')
            self.send_header('Cache-Control','no-store');self.send_header('Content-Length',str(len(raw)))
            self.end_headers();self.wfile.write(raw)
        def do_POST(self):
            if self.headers.get('X-Editor-Token')!=token:self.send_error(403);return
            try:
                body=json.loads(self.rfile.read(int(self.headers.get('Content-Length',0))) or '{}')
                if self.path=='/load':data=app.load(body.get('kind'))
                elif self.path=='/plot':data=app.plot(body.get('settings'))
                elif self.path=='/save':data=app.save(body.get('cameras'),body.get('axes'))
                elif self.path=='/save_view':data=app.save_view(body.get('cameras'),body.get('axes'))
                elif self.path=='/load_view':data=app.load_view()
                else:raise ValueError('Unknown action.')
                self.respond(200,data)
            except Exception as error:self.respond(400,{'error':str(error)})
    server=ThreadingHTTPServer(('127.0.0.1',0),Handler)
    print(f'http://127.0.0.1:{server.server_port}/',flush=True)
    server.serve_forever()

if __name__=='__main__':main()
