"""Regenerate publication figures from existing, authenticated scientific outputs."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import shutil
import pandas as pd
from ..common import ROOT, sha, require, read_json, atomic_json
from .common import plt, style

FAMILIES=('catchment','historical','future')
ANALYSIS_TABLES=('annual_hydrology_analysis','seasonal_scenario','monthly_discharge','event_frequency_scenario','member_summary','historical_comparison','historical_summary','empirical_annual_maxima')
DIAGNOSTIC_TABLES=('snow_cell_changes','snow_elevation','glacier_jump_attribution','annual_peak_month','event_severity')


def record(path, inputs, root):
    path=Path(path).resolve(); require(path.is_relative_to(root.resolve()) and path.is_file(),'Missing or external input: '+str(path))
    key=str(path.relative_to(root.resolve())); digest=sha(path)
    require(key not in inputs or inputs[key]==digest,'Input changed during rendering: '+key)
    inputs[key]=digest; return path


def receipts(base, production_hash, analysis=None, diagnostics=None):
    """Select the newest linked pair; explicit paths disambiguate older analyses."""
    require((analysis is None)==(diagnostics is None),'Supply both --analysis and --diagnostics')
    if analysis is not None: return Path(analysis).resolve(),Path(diagnostics).resolve()
    pairs=[]
    for d in (base/'diagnostics').glob('*/report.json'):
        dr=read_json(d)
        if dr.get('status')!='ENSEMBLE_DIAGNOSTICS_COMPLETE_PROVISIONAL' or dr.get('production_report_sha256')!=production_hash: continue
        for a in (base/'analysis').glob('*/report.json'):
            ar=read_json(a)
            if ar.get('status')=='ENSEMBLE_ANALYSIS_COMPLETE_PROVISIONAL' and ar.get('historical_available') and ar.get('production_report_sha256')==production_hash and sha(a)==dr.get('analysis_report_sha256'):
                pairs.append((d.stat().st_mtime_ns,str(d),a.parent,d.parent))
    require(pairs,'No linked complete analysis and diagnostics; run bash workflow.sh analyze first (postprocessing only)')
    _,_,a,d=max(pairs); return a,d


def table_set(folder, names, status, inputs, root):
    report=read_json(record(folder/'report.json',inputs,root)); require(report['status']==status,'Incorrect analysis receipt status')
    tables={}
    for name in names:
        p=record(folder/(name+'.csv'),inputs,root)
        require(sha(p)==report['outputs'].get(p.name),'Input checksum differs: '+str(p))
        tables[name]=pd.read_csv(p)
    return tables,report


def render_future(out, inputs, root, analysis=None, diagnostics=None):
    from ..ensemble_analysis import unchanged
    from ..ensemble_report import linked
    from .future import analysis_plots, diagnostic_plots, report_plots, severity_plot
    base=root/'results/5min/future/ensemble'; production=base/'production'; p=read_json(record(production/'report.json',inputs,root)); ph=sha(production/'report.json')
    require(p['status']=='ENSEMBLE_PRODUCTION_COMPLETE_PROVISIONAL' and p['completed']==p['expected']==15,'Complete ensemble required')
    for name in p['outputs']: record(production/name,inputs,root)
    unchanged(production,p,ph)
    a,d=receipts(base,ph,analysis,diagnostics)
    at,ar=table_set(a,ANALYSIS_TABLES,'ENSEMBLE_ANALYSIS_COMPLETE_PROVISIONAL',inputs,root)
    dt,dr=table_set(d,DIAGNOSTIC_TABLES,'ENSEMBLE_DIAGNOSTICS_COMPLETE_PROVISIONAL',inputs,root)
    linked(ar,dr,ph,sha(a/'report.json')); require(ar['production_outputs']==p['outputs'] and ar['frozen_source_sha256']==p['source_sha256'],'Analysis production provenance differs')
    g=pd.read_csv(production/'annual_geometry.csv')
    require(len(g)==1230 and not g.duplicated(['model','scenario','year']).any(),'Geometry coverage differs')
    analysis_plots(out,at,g); diagnostic_plots(out,dt,a); report_plots(out,{**at,**dt}); severity_plot(out,dt['event_severity'])
    require(len(list(out.glob('*.png')))==19,'Expected 19 future figures')
    return ['Future analysis: '+str(a.relative_to(root)),'Retained-state diagnostics: '+str(d.relative_to(root)),'Ranges are GCM spreads, not confidence intervals. Peak water refers to total on-glacier melt. See scientific receipts for limitations.']


def render(group,out,inputs,root,analysis=None,diagnostics=None):
    if group=='future': return render_future(out,inputs,root,analysis,diagnostics)
    from . import historical as h, catchment as c
    # These canonical historical readers use the installed project layout.
    require(root==ROOT,'Historical figure renderer requires the installed project root')
    f=h.Figures('.',('png',),'5min'); f.out=out; style()
    if group=='catchment': c.domain(f)
    else:
        h.paired_hydrology(f)
        # Retain the existing historical climate, glacier-input, storage and observation toolkit.
        for name,func in [('observations',h.observations),('fixed_storage',h.production_storage),('glacier_inputs',h.glaciers),('climate',h.climate)]:
            f.group=name; func(f)
    inputs.update(f.inputs); return f.notes


def code_hashes():
    package=Path(__file__).parent; dependencies=[package.parent/n for n in ('common.py','hydrology.py','final_validation.py','snow.py','ensemble_analysis.py','ensemble_diagnostics.py','ensemble_report.py')]
    return {str(p.relative_to(package.parent)):sha(p) for p in sorted([*package.glob('*.py'),*dependencies])}


def verify_manifest(folder, manifest):
    require(bool(manifest['outputs']),'Empty figure manifest')
    for name,digest in manifest['outputs'].items():
        p=folder/name; require(p.resolve().is_relative_to(folder.resolve()) and p.suffix=='.png' and p.is_file() and sha(p)==digest,'Figure checksum differs: '+str(p))


def generate(group,root=ROOT,analysis=None,diagnostics=None,force=False):
    root=Path(root).resolve(); base=root/'results/figures'/group; base.mkdir(parents=True,exist_ok=True)
    inputs={}; code=code_hashes()
    if group!='future': record(root/'config/project.json',inputs,root)
    # Stage first: no old figures or receipts are overwritten if rendering fails.
    with tempfile.TemporaryDirectory(prefix='.figures-',dir=base) as tmp:
        stage=Path(tmp)/'output'; stage.mkdir()
        try: notes=render(group,stage,inputs,root,analysis,diagnostics)
        finally: plt.close('all')
        require(all(sha(root/n)==v for n,v in inputs.items()),'A scientific input changed during figure generation')
        require(code_hashes()==code,'Figure source changed during rendering')
        outputs={str(p.relative_to(stage)):sha(p) for p in sorted(stage.rglob('*.png'))}
        require(outputs,'No figures generated')
        key=hashlib.sha256(json.dumps([inputs,code],sort_keys=True).encode()).hexdigest()[:16]; final=base/key
        manifest=dict(group=group,status='complete_with_notes' if notes else 'complete',inputs_sha256=inputs,source_sha256=code,outputs=outputs,notes=notes)
        atomic_json(stage/'figure_manifest.json',manifest)
        if final.exists():
            old=read_json(final/'figure_manifest.json'); require(old['inputs_sha256']==inputs and old['source_sha256']==code,'Existing figure key provenance differs')
            if not force:
                verify_manifest(final,old); print(f'{group}: {len(old["outputs"])} PNGs (verified existing) — {final}'); return final
            # Never overwrite an existing generation, including with --force.
            final=base/(key+'-'+hashlib.sha256(json.dumps(outputs,sort_keys=True).encode()).hexdigest()[:12])
            if final.exists():
                verify_manifest(final,read_json(final/'figure_manifest.json')); print(f'{group}: {len(outputs)} PNGs (verified existing) — {final}'); return final
        stage.rename(final)
    print(f'{group}: {len(outputs)} PNGs — {final}'); return final


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('group',nargs='?',choices=(*FAMILIES,'all'),default='all'); p.add_argument('--list',action='store_true'); p.add_argument('--analysis',type=Path); p.add_argument('--diagnostics',type=Path); p.add_argument('--force',action='store_true',help='Render a separate generation; never overwrite prior figures')
    args=p.parse_args()
    if args.list: print('\n'.join((*FAMILIES,'all'))); return
    if (args.analysis or args.diagnostics) and args.group not in ('all','future'): p.error('Receipt options apply to future figures only')
    for group in FAMILIES if args.group=='all' else (args.group,): generate(group,analysis=args.analysis,diagnostics=args.diagnostics,force=args.force)

if __name__=='__main__': main()
