"""Catchment, routing, and glacier coverage maps."""
from collections import defaultdict
import numpy as np
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle
from ..common import CONFIG, ROOT, read_csv, require
from .common import plt

def grid_geometry(rows):
    return {(int(r['row']),int(r['col'])):(float(r['longitude']),float(r['latitude']),float(r['cell_area_km2'])) for r in rows}


def map_cells(ax, cells, values=None, label=None, spacing=.5, outlet=None):
    rects=[Rectangle((lon-spacing/2,lat-spacing/2),spacing,spacing) for lon,lat,area in cells.values()]
    collection=PatchCollection(rects,edgecolor='#6b8797',linewidth=.16 if spacing<.5 else .45,facecolor='#e4edf2' if values is None else None,cmap='viridis')
    if values is not None: collection.set_array(np.array([values.get(k,0) for k in cells])); ax.figure.colorbar(collection,ax=ax,label=label,shrink=.8)
    ax.add_collection(collection); ax.autoscale_view(); ax.set_aspect(1/np.cos(np.deg2rad(np.mean([v[1] for v in cells.values()])))); ax.set(xlabel='Longitude (°E)',ylabel='Latitude (°N)'); ax.grid(False)
    lon,lat=CONFIG['outlet_lon_lat'] if outlet is None else outlet; station=CONFIG['observation_station']; ax.scatter(lon,lat,marker='*',s=95,color='#ba362a',edgecolor='white',lw=.6,label='Model outlet',zorder=5); ax.scatter(station['longitude'],station['latitude'],marker='x',s=35,color='black',label='WAPDA gauge',zorder=6)


def fine_routes(path, cells):
    """Read corrected LDD directions at active cells, without loading the global grid."""
    from netCDF4 import Dataset
    from ..basin import DIRS
    r0=min(r for r,c in cells); r1=max(r for r,c in cells)+1
    c0=min(c for r,c in cells); c1=max(c for r,c in cells)+1
    with Dataset(path) as ds:
        ldd=ds['ldd']
        if ldd.dimensions != ('lat','lon'): raise ValueError('Unexpected LDD dimensions')
        lat=ds['lat'][r0:r1]; lon=ds['lon'][c0:c1]; a=ldd[r0:r1,c0:c1]
    for (r,c),(x,y,_) in cells.items():
        if not np.isclose(lat[r-r0],y,atol=1e-8,rtol=0) or not np.isclose(lon[c-c0],x,atol=1e-8,rtol=0):
            raise ValueError('LDD and cell coordinates differ')
        code=a[r-r0,c-c0]
        if np.ma.is_masked(code) or not np.isfinite(code) or code not in (*DIRS,5): raise ValueError('Invalid active LDD code')
        if code==5: continue
        dr,dc=DIRS[int(code)]; dest=(r+dr,c+dc)
        if dest in cells: yield (r,c),dest


def plot_map(f, ax, cells, values=None, label=None):
    map_cells(ax,cells,values,label,spacing=f.spacing,outlet=f.outlet)


def basin(f):
    cells=grid_geometry(read_csv(f.routing_source('cells.csv')))
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells)
    if f.fine:
        routes=list(fine_routes(f.routing_source('ldd.nc'),cells))
        x,y,u,w=[],[],[],[]
        for k,dest in routes:
            a,b,_=cells[k]; c,d,_=cells[dest]
            x.append(a); y.append(b); u.append(.72*(c-a)); w.append(.72*(d-b))
        ax.quiver(x,y,u,w,angles='xy',scale_units='xy',scale=1,width=.0012,color='#40657e')
    else:
        for r in read_csv(f.source(f.routing/'routing.csv')):
            k=int(r['grid_row']),int(r['grid_col'])
            try: dest=int(r['downstream_row']),int(r['downstream_col'])
            except ValueError: continue
            if k in cells and dest in cells and k!=dest:
                x,y,_=cells[k]; xx,yy,_=cells[dest]; ax.annotate('',(x+.72*(xx-x),y+.72*(yy-y)),(x,y),arrowprops={'arrowstyle':'->','color':'#40657e','lw':.65})
    ax.set_title(f'Besham Qila catchment — {len(cells)} cells, {sum(v[2] for v in cells.values()):,.0f} km²'); ax.legend(frameon=False,loc='upper right'); f.save(fig,'catchment_routing')
    overlap=defaultdict(float)
    overlaps=read_csv(f.inventory_source('overlap.csv'))
    for r in overlaps: overlap[int(r['grid_row']),int(r['grid_col'])]+=float(r['glacier_polygon_area_in_cell_m2'])/1e6
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,{k:100*overlap[k]/v[2] for k,v in cells.items()},'Polygon overlap (% of cell area)'); ax.set_title('RGI 6.2 glacier polygon coverage within model cells'); ax.legend(frameon=False); f.save(fig,'glacier_cover')
    manifest=read_csv(f.manifest_source()); release=defaultdict(int)
    if f.fine:
        represented=defaultdict(float); ids={r['rgi_id'] for r in manifest}
        for r in overlaps:
            if r['rgi_id'] in ids: represented[int(r['grid_row']),int(r['grid_col'])]+=float(r['glacier_polygon_area_in_cell_m2'])/1e6
        fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,{k:100*min(1,represented[k]/v[2]) for k,v in cells.items()},'Represented coverage (% of cell area)'); ax.set_title('Static glacier cover for included glaciers only'); ax.legend(frameon=False); f.save(fig,'represented_glacier_cover')
    for r in manifest: release[int(r['release_row']),int(r['release_col'])]+=1
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,release,'Glaciers assigned per cell'); ax.set_title('Glacier release cells'); ax.legend(frameon=False); f.save(fig,'release_cells')
    # True outlines from locally available RGI shapefiles, not centroid approximations.
    try:
        import geopandas as gpd
        candidates={r['rgi_id'] for r in read_csv(f.inventory_source('candidates.csv'))}; fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells)
        for region in sorted({gid[6:8] for gid in candidates}):
            paths=[]
            for root in (ROOT/'data/raw/rgi',ROOT/'.runtime-home/OGGM/rgi'):
                paths=sorted(root.rglob(f'{region}_rgi62_*.shp'))
                if paths: break
            if len(paths)!=1: raise FileNotFoundError(f'Unique local RGI {region} shapefile not available')
            for ext in ('.shp','.shx','.dbf','.prj'): f.source(paths[0].with_suffix(ext))
            g=gpd.read_file(paths[0]); g=g[g.RGIId.isin(candidates)].to_crs(4326)
            if len(g): g.plot(ax=ax,color='#3b82b4',linewidth=0,aspect=None,zorder=2)
        ax.set_title('RGI glacier outlines intersecting the catchment'); ax.legend(frameon=False); f.save(fig,'glacier_outlines')
    except (FileNotFoundError,ImportError) as exc:
        plt.close('all'); f.notes.append(f'Glacier outlines skipped: {exc}')


def domain(f):
    """Corrected model domain, the excluded cells, and area-weighted elevation."""
    cells=grid_geometry(read_csv(f.routing_source('cells.csv')))
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells)
    ax.set_title(f'Besham Qila catchment | {sum(v[2] for v in cells.values()):,.0f} km²'); ax.legend(); f.save(fig,'catchment_overview')
    excluded=grid_geometry(read_csv(f.routing_source('excluded_cells.csv')))
    require(not set(cells)&set(excluded),'Excluded cells overlap active catchment')
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells)
    rects=[Rectangle((x-f.spacing/2,y-f.spacing/2),f.spacing,f.spacing) for x,y,_ in excluded.values()]
    ax.add_collection(PatchCollection(rects,facecolor='#D55E00',edgecolor='none',alpha=.65,label='Excluded Pangong drainage')); ax.autoscale_view(); ax.legend(); ax.set_title('Pangong Tso drainage correction'); f.save(fig,'drainage_audit')
    # Zoom around the gauge and outlet, with the same model-grid geometry.
    fig,ax=plt.subplots(figsize=(6,5)); plot_map(f,ax,cells)
    x,y=f.outlet; ax.set(xlim=(x-.30,x+.30),ylim=(y-.25,y+.25),title='Besham Qila gauge and model outlet'); ax.legend(); f.save(fig,'outlet_and_station')
    path=ROOT/'data/processed/5min/climate_terrain/elevation.csv'
    rows=read_csv(f.verified_source(path,path.parent/'report.json'))
    elev={(int(r['row']),int(r['col'])):(float(r['dem_m']),float(r['area_m2'])/1e6) for r in rows}
    require(len(rows)==len(elev)==len(cells) and set(elev)==set(cells),'Elevation grid differs from catchment')
    require(all(np.isfinite(z) and np.isclose(area,cells[k][2],rtol=1e-6,atol=1e-5) for k,(z,area) in elev.items()),'Invalid elevation or cell area')
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,{k:v[0] for k,v in elev.items()},'Elevation (m)'); ax.legend(); ax.set_title('Catchment elevation'); f.save(fig,'elevation_map')
    z,area=np.array(list(elev.values())).T; bins=np.arange(np.floor(z.min()/500)*500,np.ceil(z.max()/500)*500+500,500)
    fig,ax=plt.subplots(figsize=(7,4.5)); ax.hist(z,bins=bins,weights=area,color='#0072B2',edgecolor='white'); ax.set(xlabel='Elevation (m)',ylabel='Catchment area (km²)',title='Area-weighted elevation distribution'); f.save(fig,'hypsometry')
    network(f,cells)
    resolution_comparison(f,cells)
    basin(f)


def contributing_area(cells, routes):
    """Accumulate active-cell area along the already authenticated LDD links."""
    from collections import deque
    down=dict(routes); require(len(down)==len(routes),'Duplicate downstream links')
    indegree={k:0 for k in cells}; area={k:v[2] for k,v in cells.items()}
    for k,d in down.items():
        require(k in cells and d in cells and k!=d,'Invalid routing edge'); indegree[d]+=1
    queue=deque(k for k,n in indegree.items() if n==0); seen=0
    while queue:
        k=queue.popleft(); seen+=1
        if k in down:
            d=down[k]; area[d]+=area[k]; indegree[d]-=1
            if indegree[d]==0: queue.append(d)
    require(seen==len(cells),'Routing network contains a cycle')
    return area


def network(f,cells):
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    routes=list(fine_routes(f.routing_source('ldd.nc'),cells)); area=contributing_area(cells,routes)
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells)
    thresholds=[(500,5000,.6),(5000,20000,1.1),(20000,float('inf'),1.8)]; handles=[]
    for lo,hi,width in thresholds:
        seg=[(cells[k][:2],cells[d][:2]) for k,d in routes if lo<=area[k]<hi]
        if seg:
            ax.add_collection(LineCollection(seg,colors='#27689b',linewidths=width,zorder=3)); handles.append(Line2D([0],[0],color='#27689b',lw=width,label=f'{lo:,}–{hi:,} km²' if np.isfinite(hi) else f'≥{lo:,} km²'))
    h,l=ax.get_legend_handles_labels(); ax.legend(handles=h+handles,title='Upstream contributing area',loc='upper right'); ax.set_title('Model drainage network'); f.save(fig,'drainage_network')


def boundary_segments(cells,spacing):
    """Exterior grid edges only; includes holes and disconnected components."""
    segments=[]; half=spacing/2
    for (r,c),(x,y,_) in cells.items():
        for neighbor,edge in [((r-1,c),((x-half,y+half),(x+half,y+half))),((r+1,c),((x-half,y-half),(x+half,y-half))),((r,c-1),((x-half,y-half),(x-half,y+half))),((r,c+1),((x+half,y-half),(x+half,y+half)))]:
            if neighbor not in cells: segments.append(edge)
    return segments


def resolution_comparison(f,cells):
    from matplotlib.collections import LineCollection
    coarse=ROOT/'data/processed/basin/cells.csv'; report=coarse.parent/'report.json'
    if not coarse.is_file() or not report.is_file():
        f.notes.append('30-minute comparison omitted: prepared coarse catchment unavailable.'); return
    old=grid_geometry(read_csv(f.verified_source(coarse,report)))
    fig,ax=plt.subplots(figsize=(10,6)); plot_map(f,ax,cells)
    ax.add_collection(LineCollection(boundary_segments(cells,1/12),colors='#0072B2',linewidths=1.2,label='Corrected 5-minute boundary',zorder=3)); ax.add_collection(LineCollection(boundary_segments(old,.5),colors='#D55E00',linewidths=1.4,linestyles='dashed',label='30-minute boundary',zorder=4)); ax.autoscale_view(); ax.legend(); ax.set_title('Catchment delineation by grid resolution'); f.save(fig,'resolution_comparison')
