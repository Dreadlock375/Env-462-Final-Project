"""Authenticate the actual fixed historical production, not assumed original bytes.

Exact reproduction remains a separate regression result. New data are not
accepted merely because a report says production completed.
"""
from pathlib import Path
from .common import require, sha, read_json


def historical():
    from . import production as p, fine_historical as fine
    r=read_json(p.OUT/'report.json'); s=read_json(p.OUT/'summary.json'); run=read_json(p.OUT/'run/report.json')
    require(r['status']==s['status'] and r['status'] in ('PRODUCTION_REFERENCE_MATCH','PRODUCTION_COMPLETE_REFERENCE_DIFFERS'),'Historical production incomplete')
    require(s['parameters']==p.PARAMS and s['version']==p.REFERENCE['version'],'Historical configuration differs')
    require(set(r['outputs'])==set(p.REPORT_FILES) and set(run['outputs'])==set(p.RUN_FILES),'Incomplete historical manifest')
    p.authenticate_inputs(p.OUT,r['outputs']); p.authenticate_inputs(p.OUT/'run',run['outputs'])
    require(sha(p.OUT/'run/report.json')==r['run_report_sha256']==s['run_report_sha256'],'Historical run receipt differs')
    actual=p.source_provenance(fine.landcover_year()); ip=run['inputs']
    require(ip['terrain']==actual and ip['parameters']==p.PARAMS and ip['implementation']==sha(Path(p.__file__)) and ip['reference']==sha(p.REFERENCE_PATH),'Historical input provenance differs')
    terrain=p.terrain.FORCING; tr=read_json(terrain/'report.json')
    require(ip['terrain_report']==sha(terrain/'report.json') and tr['inputs']==actual,'Terrain receipt differs'); p.authenticate_inputs(terrain,tr['outputs'])
    require(fine.checkpoint(fine.METEO,fine.climate_inputs()) is not None and fine.checkpoint(fine.MAPS,fine.glacier_inputs()) is not None,'Historical forcing absent')
    replay=read_json(p.REPLAY/'report.json'); sources=p.ref.replay_sources(); hashes={n:sha(path) for n,(path,_,_) in sources.items()}
    require(ip['replay_report']==sha(p.REPLAY/'report.json') and set(replay['outputs'])==set(sources),'Historical replay receipt differs')
    p.authenticate_inputs(p.REPLAY,replay['outputs'])
    if sha(p.REPLAY/'report.json')==p.REFERENCE['replay_report_sha256']:
        require(hashes==p.REFERENCE['replay_source_sha256'] and replay['outputs']==p.REFERENCE['replay_output_sha256'],'Original replay differs')
    else:
        require(replay['status']=='PRODUCTION_SYNTHETIC_INITIALIZATION_VERIFIED' and replay['inputs']['source_sha256']==hashes,'Local replay sources differ')
    if r['status']=='PRODUCTION_REFERENCE_MATCH':
        require(all(s['reference_match'].values()) and actual==p.REFERENCE['terrain_provenance'],'Exact reference differs')
    else:
        require(not all(s['reference_match'].values()),'Inconsistent reference comparison')
    return actual


def terrain_inputs():
    """Match geopotential/static bytes to the actual fixed historical receipt."""
    from . import production as p, acquire_climate as acquire
    from .common import ROOT
    r=read_json(p.OUT/'report.json'); s=read_json(p.OUT/'summary.json'); run=read_json(p.OUT/'run/report.json')
    require(r['status']==s['status'] and r['status'] in ('PRODUCTION_REFERENCE_MATCH','PRODUCTION_COMPLETE_REFERENCE_DIFFERS'),'Historical production incomplete')
    require(set(r['outputs'])==set(p.REPORT_FILES) and set(run['outputs'])==set(p.RUN_FILES),'Incomplete historical receipt')
    p.authenticate_inputs(p.OUT,r['outputs'])
    require(sha(p.OUT/'run/report.json')==r['run_report_sha256']==s['run_report_sha256'],'Historical run receipt differs')
    require(s['parameters']==p.PARAMS and s['version']==p.REFERENCE['version'] and run['inputs']['parameters']==p.PARAMS and run['inputs']['reference']==sha(p.REFERENCE_PATH) and run['inputs']['implementation']==sha(Path(p.__file__)),'Historical configuration differs')
    prov=run['inputs']['terrain']; static=ROOT/'config/spatial_5min_manifest.json'; meta=acquire.STATIC.with_suffix('.request.json')
    require(sha(acquire.STATIC)==prov['geopotential'] and sha(meta)==prov['geopotential_manifest'] and sha(static)==prov['static_manifest'],'Local terrain inputs differ')
    require(read_json(meta)['sha256']==prov['geopotential'],'Geopotential acquisition receipt differs')
    if r['status']=='PRODUCTION_REFERENCE_MATCH':
        require(all(s['reference_match'].values()) and prov==p.REFERENCE['terrain_provenance'],'Original terrain reference differs')
    return prov
