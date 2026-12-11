"""Acquire and verify project-owned software and raw scientific inputs."""
from __future__ import annotations
import argparse
import json
import os
import subprocess
import shutil
import tempfile
import re
from urllib.parse import urlsplit
from pathlib import Path
from .common import ROOT, CONFIG, SPATIAL, BASIN, CLIMATE, MAPS, require, sha, atomic_json, read_json, read_csv

STATIC_ROOT=Path('data/cwatm/spatial/30min')
STATIC_DIRS=('cwatm_input_30min','official_CWatM_Earth_30min')


def git_value(path,*args):
    return subprocess.check_output(['git','-C',str(path),*args],text=True).strip()


def static_hashes(root):
    """Hash the scientific spatial inputs, excluding Git's internal storage."""
    output={}
    for folder in STATIC_DIRS:
        base=root/STATIC_ROOT/folder
        require(base.is_dir(),f'Missing CWatM spatial data: {base}')
        for current,dirs,files in os.walk(base):
            dirs[:]=sorted(d for d in dirs if d!='.git')
            for name in sorted(files):
                path=Path(current)/name
                if path.is_file() and path.suffix.lower() in ('.nc','.nc4','.map','.tif','.tiff','.xml','.csv','.asc'):
                    output[str(path.relative_to(root))]=sha(path)
    require(output,'No static maps found')
    return output


def owned_target(path):
    """Reject links in destination paths: a fresh project owns its inputs."""
    path=Path(path)
    require(path.is_relative_to(ROOT),f'Destination outside project: {path}')
    for part in (path,*path.parents):
        if part==ROOT:break
        require(not part.is_symlink(),f'Destination is a symbolic link: {part}; use a fresh project directory')
    return path


def install_environments():
    """Install new environments into this project's own Miniforge prefix."""
    mf=owned_target(ROOT/'miniforge3');conda=mf/'bin/conda'
    require(conda.is_file(),'Install a fresh Miniforge at miniforge3/ first')
    require(not os.environ.get('KARAKORAM_MINIFORGE') or Path(os.environ['KARAKORAM_MINIFORGE']).resolve()==mf,'Unset KARAKORAM_MINIFORGE before installing')
    for name in ('oggm_env','cwatm_env'):
        prefix=owned_target(mf/'envs'/name)
        lockdir=ROOT/'config/locks';explicit=lockdir/f'{name}.conda.txt';pip=lockdir/f'{name}.pip.txt'
        require(explicit.is_file() and pip.is_file(),f'Capture package locks before installing {name}')
        env={**os.environ,'CONDA_PKGS_DIRS':str(mf/'pkgs'),'CONDA_ENVS_PATH':str(mf/'envs')}
        env.pop('PYTHONPATH',None)
        if not prefix.exists():
            subprocess.run([str(conda),'create','--yes','--prefix',str(prefix),'--file',str(explicit)],check=True,env=env)
        else:print('Checking existing new environment:',prefix,flush=True)
        def installed_versions():
            return json.loads(subprocess.check_output([str(prefix/'bin/python'),'-c',
                "import importlib.metadata as m,json;print(json.dumps({d.metadata['Name']:d.version for d in m.distributions()},sort_keys=True))"],text=True,env=env))
        expected=read_json(lockdir/f'{name}.versions.json')
        actual=installed_versions()
        if actual!=expected and pip.read_text().strip():
            subprocess.run([str(prefix/'bin/python'),'-m','pip','install','--no-deps','--no-cache-dir','-r',str(pip)],check=True,env=env)
            actual=installed_versions()
        differences={k:[v,actual.get(k)] for k,v in expected.items() if actual.get(k)!=v}
        extra=sorted(set(actual)-set(expected))
        require(not differences and not extra,f'Python package versions differ in {name}: {differences}; extra distributions: {extra}')
        print('Original Python package versions verified:',name,flush=True)



def verify_observations():
    """Check the two original user-supplied files before acquiring public inputs."""
    base=ROOT/'data/observations/wapda/original/WAPDA/Cleaned_Data'
    files={'SWHP_discharge/Indus_at_Besham_Qila_daily_discharge.csv':'observation_source_sha256',
           'metadata/stations.csv':'observation_metadata_source_sha256'}
    for rel,key in files.items():
        path=owned_target(base/rel)
        require(path.is_file(),f'Place original WAPDA file at {path}')
        require(sha(path)==CONFIG[key],f'Original WAPDA checksum differs: {path}')
    print('Original WAPDA station discharge and metadata verified.',flush=True)


def bootstrap():
    """Install a project-local Miniforge and locked model environments if needed."""
    import platform
    require(platform.system()=='Linux' and platform.machine()=='x86_64',
            'The captured environment locks target Linux x86_64')
    mf=owned_target(ROOT/'miniforge3')
    if not (mf/'bin/conda').is_file():
        require(not mf.exists(),f'Incomplete Miniforge installation: {mf}; inspect before retrying')
        release='26.9.4-2'
        name=f'Miniforge3-{release}-Linux-x86_64.sh'
        installer=ROOT/'data/raw/software'/name
        verified_download(f'https://github.com/conda-forge/miniforge/releases/download/{release}/{name}',installer,
                          'bbaf16b3897da24c4be50315934ba74848f617b4495982841d6a0a60e0edbbdf')
        subprocess.run(['bash',str(installer),'-b','-p',str(mf)],check=True)
    install_environments()


def static_subset(directory, folder, manifest):
    """Verify the exact reference file set for one static input directory."""
    prefix=str(STATIC_ROOT/folder)+'/'
    expected={k[len(prefix):]:v for k,v in manifest['static_sha256'].items() if k.startswith(prefix)}
    require(expected, f'No checksums for {folder}')
    require(directory.is_dir(), f'Missing map directory: {directory}')
    actual={str(p.relative_to(directory)):sha(p) for p in directory.rglob('*')
            if p.is_file() and '.git' not in p.relative_to(directory).parts
            and p.suffix.lower() in ('.nc','.nc4','.map','.tif','.tiff','.xml','.csv','.asc')}
    missing=sorted(set(expected)-set(actual)); extra=sorted(set(actual)-set(expected))
    changed=sorted(k for k in expected.keys() & actual.keys() if expected[k]!=actual[k])
    require(not (missing or extra or changed), f'Static map mismatch in {folder}: missing={missing}; extra={extra}; changed={changed}')
    return len(expected)


def verified_download(url, destination, expected):
    """Use local bytes first; promote a new download only after SHA-256 verification."""
    from urllib.request import urlopen
    destination=owned_target(destination)
    if destination.exists():
        require(sha(destination)==expected, f'Existing archive checksum differs: {destination}')
        return
    destination.parent.mkdir(parents=True,exist_ok=True)
    fd,name=tempfile.mkstemp(prefix='.'+destination.name+'-',dir=destination.parent)
    try:
        with os.fdopen(fd,'wb') as output, urlopen(url,timeout=120) as response:
            shutil.copyfileobj(response,output,1024*1024)
        require(sha(name)==expected,f'Download checksum differs: {url}; original source must be identified, not substituted')
        os.replace(name,destination)
    finally:Path(name).unlink(missing_ok=True)


def extract_static_archive(archive, destination, manifest):
    """Extract into private staging, reject traversal, links and differing map bytes."""
    import zipfile, stat
    destination=owned_target(destination)
    require(not destination.exists(),f'Existing destination: {destination}')
    destination.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.spatial-',dir=destination.parent) as tmp:
        stage=Path(tmp)
        with zipfile.ZipFile(archive) as z:
            for member in z.infolist():
                path=Path(member.filename)
                require(not path.is_absolute() and '..' not in path.parts and not stat.S_ISLNK(member.external_attr>>16),f'Unsafe ZIP member: {member.filename}')
            z.extractall(stage)
        candidate=stage/destination.name
        static_subset(candidate,destination.name,manifest)
        candidate.rename(destination)


def pinned_checkout(remote, revision, destination, verify=None):
    """Fetch a pinned public Git revision, including its Git LFS objects."""
    destination=owned_target(destination)
    if destination.exists():
        require(git_value(destination,'rev-parse','HEAD')==revision,f'Wrong source revision: {destination}')
        require(not git_value(destination,'status','--porcelain','--untracked-files=no'),f'Tracked source changes: {destination}')
        if verify:verify(destination)
        return
    destination.parent.mkdir(parents=True,exist_ok=True)
    require(shutil.which('git-lfs'),'Install Git LFS before acquiring CWatM source maps (Arch: sudo pacman -S git-lfs)')
    with tempfile.TemporaryDirectory(prefix='.checkout-',dir=destination.parent) as tmp:
        stage=Path(tmp)/'repository'
        env={**os.environ,'GIT_LFS_SKIP_SMUDGE':'1','GIT_TERMINAL_PROMPT':'0'}
        subprocess.run(['git','clone','--no-checkout',remote,str(stage)],check=True,env=env)
        subprocess.run(['git','-C',str(stage),'lfs','install','--local'],check=True)
        subprocess.run(['git','-C',str(stage),'checkout','--detach',revision],check=True,env=env)
        subprocess.run(['git','-C',str(stage),'lfs','pull','origin'],check=True)
        require(git_value(stage,'rev-parse','HEAD')==revision,'Pinned checkout failed')
        require(not git_value(stage,'status','--porcelain','--untracked-files=no'),'Downloaded tracked source modified')
        if verify:verify(stage)
        stage.rename(destination)


def acquire_static():
    """Install exact model and map sources without accessing the retired project."""
    manifest=read_json(ROOT/'config/source_manifest.json')
    require(manifest['cwatm_revision']==CONFIG['cwatm_revision'],'Source manifest revision differs')
    base=owned_target(ROOT/STATIC_ROOT)
    archive=base/'cwatm_input_30min.zip'
    legacy=base/STATIC_DIRS[0]
    if not legacy.exists():
        print('Acquire original CWatM spatial archive if missing',flush=True)
        verified_download('https://zenodo.org/records/3528097/files/cwatm_input_30min.zip?download=1',archive,manifest['original_spatial_archive_sha256'])
        extract_static_archive(archive,legacy,manifest)
    count=static_subset(legacy,STATIC_DIRS[0],manifest)
    official=base/STATIC_DIRS[1]
    if not official.exists():
        print('Acquire pinned official CWatM spatial repository',flush=True)
        pinned_checkout(manifest['static_remote'],manifest['static_revision'],official,lambda p:static_subset(p,STATIC_DIRS[1],manifest))
    count+=static_subset(official,STATIC_DIRS[1],manifest)
    pinned_checkout(manifest['cwatm_remote'],manifest['cwatm_revision'],ROOT/'cwatm/source')
    require(static_hashes(ROOT)==manifest['static_sha256'],'Static input verification failed')
    print(f'Local CWatM source and {count} spatial files verified.',flush=True)


def verify_static5(directory, manifest):
    """Verify inventory sizes and all historical runtime map hashes."""
    expected = manifest['files_bytes']
    require(directory.is_dir() and not directory.is_symlink(), f'Missing or linked fine spatial directory: {directory}')
    actual = {}
    for p in directory.rglob('*'):
        require(not p.is_symlink(), f'Linked fine spatial input: {p}')
        if p.is_file(): actual[p.relative_to(directory).as_posix()] = p.stat().st_size
    missing=sorted(expected.keys()-actual.keys()); extra=sorted(actual.keys()-expected.keys())
    changed=sorted(k for k in expected.keys() & actual.keys() if actual[k]!=expected[k])
    require(not (missing or extra or changed), f'Fine spatial inventory mismatch: missing={missing}; extra={extra}; size={changed}')
    for name,digest in manifest['runtime_sha256'].items():
        require(name in expected and sha(directory/name)==digest, f'Fine runtime map checksum mismatch: {name}')
    print(f'Fine spatial inventory verified: {len(expected)} sizes, {len(manifest["runtime_sha256"])} runtime SHA-256 hashes.',flush=True)


def extract_static5(archive, destination, manifest):
    """Authenticate source archive, validate ZIP member names, extract atomically."""
    import zipfile, stat
    from pathlib import PurePosixPath
    require(not destination.exists(), f'Fine spatial destination already exists: {destination}')
    require(sha(archive)==manifest['archive_sha256'], 'Fine archive SHA-256 differs from audited source')
    expected=manifest['files_bytes']
    require(shutil.disk_usage(destination.parent).free >= sum(expected.values()) + 8*2**30,
            'Insufficient free disk for extracted fine archive plus 8 GiB reserve')
    with tempfile.TemporaryDirectory(prefix='.spatial5-',dir=destination.parent) as tmp:
        stage=Path(tmp)/'data'; stage.mkdir()
        with zipfile.ZipFile(archive) as z:
            members={}
            for m in z.infolist():
                p=PurePosixPath(m.filename)
                require(p.parts and not p.is_absolute() and '..' not in p.parts and '\\' not in m.filename and not stat.S_ISLNK(m.external_attr>>16),f'Unsafe ZIP member: {m.filename}')
                if m.is_dir(): continue
                mode=stat.S_IFMT(m.external_attr>>16)
                require(mode in (0,stat.S_IFREG), f'Nonregular ZIP member: {m.filename}')
                require(p not in members, f'Duplicate ZIP member: {m.filename}')
                members[p]=m
            # Archive may be flat or wrapped in a single top-level folder.
            roots=[p.parts[:-2] for p in members if p.parts[-2:]==('routing','ldd.nc')]
            require(len(roots)==1,'Cannot identify unique fine archive root')
            root=roots[0]; mapped={}
            for p,m in members.items():
                require(p.parts[:len(root)]==root,'Unexpected file outside fine archive root')
                key=PurePosixPath(*p.parts[len(root):]).as_posix()
                require(key not in mapped,'Duplicate mapped member')
                mapped[key]=m
            require({k:m.file_size for k,m in mapped.items()}==expected,'Fine ZIP inventory differs from audit')
            for key,m in mapped.items():
                p=stage/key; p.parent.mkdir(parents=True,exist_ok=True)
                with z.open(m) as src,p.open('xb') as dst: shutil.copyfileobj(src,dst,1024*1024)
        verify_static5(stage,manifest)
        require(not destination.exists(),'Fine destination appeared during extraction')
        stage.rename(destination)


def acquire_static5():
    """Local-first 5-minute acquisition with resumable public FTP and optional mirror."""
    import fcntl
    manifest=read_json(ROOT/'config/spatial_5min_manifest.json')
    dest=owned_target(ROOT/'data/cwatm/spatial/5min')
    archive=owned_target(ROOT/'archives'/manifest['archive_name'])
    part=owned_target(archive.with_suffix('.zip.part'))
    archive.parent.mkdir(parents=True,exist_ok=True); dest.parent.mkdir(parents=True,exist_ok=True)
    lock=owned_target(archive.parent/'.acquire-static5.lock')
    with lock.open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if dest.exists():
            verify_static5(dest,manifest); return
        if not archive.exists():
            require(shutil.which('curl'),'Install curl to acquire the 5-minute archive')
            require(shutil.disk_usage(dest.parent).free >= sum(manifest['files_bytes'].values())+8*2**30,'Insufficient space even for extracted fine inputs')
            if not part.exists() or sha(part)!=manifest['archive_sha256']:
                # This is the publicly documented IIASA read-only data account, not a user credential.
                sources=[(manifest['source'],['--user','rcwatm:Water1090'])]
                mirror=os.environ.get('CWATM_5MIN_MIRROR_URL')
                if mirror:
                    require(urlsplit(mirror).scheme in ('https','ftps') and urlsplit(mirror).hostname,'Mirror must be an HTTPS or FTPS download URL')
                    sources.append((mirror,[]))
                for i,(url,auth) in enumerate(sources):
                    print('Acquiring fine archive from '+('IIASA public FTP' if i==0 else 'configured mirror')+' (resumable)',flush=True)
                    rc=subprocess.run(['curl','--fail','--location','--show-error','--retry','3','--retry-delay','5','--connect-timeout','30','--continue-at','-','--proto','=https,ftp,ftps','--proto-redir','=https,ftp,ftps','--output',str(part),*auth,url]).returncode
                    if rc==0:
                        require(part.is_file() and sha(part)==manifest['archive_sha256'],'Downloaded archive hash mismatch; preserve .part and investigate, do not extract')
                        break
                else: raise RuntimeError('Fine archive download failed; partial file retained for resume')
            require(sha(part)==manifest['archive_sha256'],'Fine partial archive checksum mismatch')
            part.rename(archive)
        extract_static5(archive,dest,manifest)
        print('Fine spatial archive installed; archive may be deleted after verification:',archive,flush=True)

def verify_release5():
    """Check both resolutions against their existing reference evidence; no publication."""
    import math
    import zipfile
    expected=read_json(ROOT/'config/historical_5min_reference.json')
    manifest=read_json(ROOT/'config/spatial_5min_manifest.json')
    coarse=ROOT/'results/hydrology/calibrated/regression_report.json'
    fine=ROOT/'results/5min/hydrology/evaluation/validation_report.json'
    regression=read_json(coarse); actual=read_json(fine)
    require(regression['daily_match'] is True,'30-minute daily regression failed')
    require(actual['status']==expected['status'] and actual['selection']==expected['selection'] and actual['parameters']==expected['parameters'],'Fine reference calibration changed')
    require(actual['provenance']['static_sha256']==manifest['runtime_sha256'],'Fine runtime static input hashes changed')
    require({k:v for k,v in actual['provenance'].items() if k!='static_sha256'}==expected['provenance'],'Fine historical reference provenance changed')
    differences={}
    for name,period in expected['periods'].items():
        differences[name]={}
        for case,metrics in period.items():
            differences[name][case]={}
            for key,value in metrics.items():
                got=actual['periods'][name][case][key]
                require(math.isclose(got,value,rel_tol=1e-9,abs_tol=1e-8),f'Fine reference metric differs: {name}/{case}/{key}')
                differences[name][case][key]=got-value
    pilot=actual['pilot']
    require(pilot['cells']==2325 and math.isclose(pilot['outlet_upstream_km2'],164417.541512,rel_tol=0,abs_tol=1e-6),'Fine pilot catchment changed')
    require(pilot['GlacierMelt']['max_cell_day_difference_m3']==0 and pilot['GlacierRain']['max_cell_day_difference_m3']==0 and pilot['glacier_cover_max_abs_difference']==0,'Fine runtime glacier check differs')
    figures=ROOT/'results/5min/figures'
    fm=read_json(figures/'figure_manifest.json')
    require(fm['validation_sha256']==sha(fine) and len(fm['figures'])==22,'Fine figure manifest differs')
    for name,digest in fm['figures'].items():
        require(Path(name).name==name and sha(figures/name)==digest,f'Fine figure differs: {name}')
    report=ROOT/'archives/5min_release_check.json'
    atomic_json(report,dict(status='LOCAL_DUAL_RESOLUTION_REFERENCE_CHECK_PASSED',default_historical_resolution='5min',coarse_regression=regression,fine_selection=actual['selection'],fine_parameters=actual['parameters'],fine_metric_differences=differences,fine_validation_sha256=sha(fine),fine_reference_report_sha256=expected['validation_report_sha256'],figure_count=len(fm['figures'])//2,limitations=['Fine comparison is of reported metrics and provenance, not an independent daily-series reference comparison.','Existing extracted maps checked against 143 sizes and 59 runtime hashes; cold source acquisition not demonstrated by this check.','Historical results are provisional and do not validate future flood projections or full catchment water balance.']))
    archive=report.with_suffix('.zip')
    with zipfile.ZipFile(archive.with_suffix('.zip.part'),'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in (report,coarse): z.write(p,p.relative_to(ROOT))
    archive.with_suffix('.zip.part').replace(archive)
    print('Local dual-resolution reference checks passed:',archive,flush=True)


def configure_oggm(internet):
    """Write only project-owned OGGM paths; never depend on a user's old home."""
    home=ROOT/'.runtime-home'; base=home/'OGGM'
    path=owned_target(home/'.oggm_config')
    home.mkdir(parents=True,exist_ok=True)
    values={'dl_cache_dir':base/'download_cache','dl_cache_readonly':False,
            'tmp_dir':base/'tmp','rgi_dir':base/'rgi','test_dir':base/'tests',
            'has_internet':bool(internet)}
    fd,name=tempfile.mkstemp(prefix='.oggm_config-',dir=home)
    try:
        with os.fdopen(fd,'w') as f:
            for key,value in values.items():f.write(f'{key} = {value}\n')
        os.replace(name,path)
    finally:Path(name).unlink(missing_ok=True)


def missing_rgi_regions():
    """Locate complete RGI shapefile sets in either supported local source."""
    missing=[]
    for region in CONFIG['rgi_regions']:
        found=False
        for base in (ROOT/'data/raw/rgi',ROOT/'.runtime-home/OGGM/rgi'):
            paths=sorted(base.rglob(f'{region}_rgi62_*.shp'))
            require(len(paths)<=1,f'Ambiguous RGI source: {region}')
            if paths:
                require(all(paths[0].with_suffix(ext).is_file() for ext in ('.shp','.dbf','.shx','.prj')),
                        f'Incomplete local RGI source: {paths[0]}')
                found=True;break
        if not found:missing.append(region)
    return missing


def glacier_archives(reproduce_omissions, jobs=None):
    """Use regenerated worklist, not reference output, to select archive groups."""
    if jobs is None:
        worklist=read_csv(ROOT/'data/processed/basin/worklist.csv')
        require(len(worklist)==CONFIG['expected_glaciers'],'Unexpected glacier worklist count')
    else:
        worklist=jobs
    omissions=set(CONFIG['reference_omissions']) if reproduce_omissions else set()
    url=CONFIG['era5_archive'].rstrip('/')+'/RGI62/b_080/L3/'
    prefixes=sorted({j['rgi_id'][:11] for j in worklist if j['rgi_id'] not in omissions})
    result={}
    for group in prefixes:
        require(re.fullmatch(r'RGI60-(13|14|15)\.\d{2}',group),'Invalid archive group')
        remote=url+group[:8]+'/'+group+'.tar'
        u=urlsplit(remote)
        local=ROOT/'.runtime-home/OGGM/download_cache'/u.netloc/u.path.lstrip('/')
        result[remote]=owned_target(local)
    return result


def auxiliary_present():
    """Known sample-data caches for the pinned OGGM/Salem installation."""
    home=ROOT/'.runtime-home'
    salem=home/'.salem_cache/salem-sample-data-454bf696324000d198f574a1bf5bc56e3e489051'
    oggm=home/'.oggm/oggm-sample-data-8af40f89620c6bd72f3485a777a018dcacb99d94'
    return salem.is_dir() and any(salem.iterdir()) and oggm.is_dir() and any(oggm.iterdir())


def prepare_oggm(stage,reproduce_omissions=False,allow_download=False, jobs=None):
    """Acquire missing source groups once; computation always uses offline mode.

    Does not touch glacier calculations, the worklist or numerical provenance.
    Run with the isolated OGGM launcher. Network errors here stop the workflow
    before the glacier loop, rather than marking individual glaciers blocked.
    """
    regions=missing_rgi_regions() if stage=='basin' else []
    archives=(glacier_archives(reproduce_omissions) if jobs is None else glacier_archives(reproduce_omissions,jobs)) if stage=='glaciers' else {}
    # Missing or zero-length archives need attention. Existing nonempty TARs
    # are checked by OGGM when extracted; corrupt local files are not silently replaced.
    missing={url:path for url,path in archives.items() if not path.is_file() or not path.stat().st_size}
    auxiliary=stage=='glaciers' and not auxiliary_present()
    needs_network=bool(regions or missing or auxiliary)
    configure_oggm(False)
    print(f'OGGM input check: {len(regions)} missing RGI regions, '
          f'{len(missing)}/{len(archives)} missing glacier archives, '
          f'auxiliary initialization needed: {auxiliary}',flush=True)
    if not needs_network:
        print('Local inputs available; OGGM offline mode enabled.',flush=True)
        return
    require(allow_download,'Missing OGGM source inputs; explicitly allow acquisition with --download')
    configure_oggm(True)
    try:
        import oggm
        from oggm import cfg,utils
        require(oggm.__version__==CONFIG['oggm_version'],'Unexpected OGGM version')
        # Full initialization acquires the auxiliary data for a cold installation.
        cfg.initialize(logging_level='WARNING')
        for region in regions:
            print('Acquire RGI region',region,flush=True)
            utils.get_rgi_region_file(region,version='62')
        for url,path in missing.items():
            print('Acquire glacier archive',path.name,flush=True)
            actual=utils.file_downloader(url)
            require(actual and Path(actual).resolve()==path.resolve() and path.stat().st_size>0,
                    f'Archive acquisition failed: {url}')
        require(not (missing_rgi_regions() if stage=='basin' else []),'RGI acquisition incomplete')
        require(all(p.is_file() and p.stat().st_size>0 for p in archives.values()),'Glacier archive acquisition incomplete')
    finally:
        configure_oggm(False)
    print('Acquisition complete; OGGM offline mode enabled.',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='mode',required=True)
    sub.add_parser('install-environments')
    sub.add_parser('acquire-static')
    sub.add_parser('acquire-static5')
    sub.add_parser('verify-release5')
    sub.add_parser('bootstrap')
    sub.add_parser('verify-observations')
    a=sub.add_parser('prepare-oggm');a.add_argument('stage',choices=['basin','glaciers']);a.add_argument('--download',action='store_true');a.add_argument('--reproduce-omissions',action='store_true')
    a=p.parse_args()
    if a.mode=='prepare-oggm':prepare_oggm(a.stage,a.reproduce_omissions,a.download)
    elif a.mode=='acquire-static':acquire_static()
    elif a.mode=='acquire-static5':acquire_static5()
    elif a.mode=='verify-release5':verify_release5()
    elif a.mode=='bootstrap':bootstrap()
    elif a.mode=='verify-observations':verify_observations()
    else:install_environments()

if __name__=='__main__':main()
