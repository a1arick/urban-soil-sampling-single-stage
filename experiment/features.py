import json,numpy as np,glob,rasterio
from pyproj import Transformer
from scipy.spatial import cKDTree
TYPES=['industrial','works','power','port','railway','quarry','fuel','landfill']
CITY_NAME={'dublin':'Dublin','cork':'Cork','galway':'Galway','limerick':'Limerick','waterford':'Waterford'}
EPSG={}
DEMS=sorted(glob.glob('../data/dem/*.tif'))
class City:
    def __init__(s,name,osm):
        s.name=name; R=osm[name]; ep=EPSG.get(name,2157)
        s.fwd=Transformer.from_crs(4326,ep,always_xy=True); s.inv=Transformer.from_crs(ep,4326,always_xy=True)
        P=lambda lon,lat: np.c_[s.fwd.transform(np.asarray(lon),np.asarray(lat))]
        c=[r for r in R['city'] if r[0]==CITY_NAME[name]][0]; s.center=P([c[1]],[c[2]])[0]
        b=np.array(R['bld']); s.bxy=P(b[:,0],b[:,1]); s.barea=b[:,2]; s.btree=cKDTree(s.bxy)
        pts=[]
        for hw,line in R['road']:
            L=P([p[0] for p in line],[p[1] for p in line])
            for a,bb in zip(L[:-1],L[1:]):
                k=max(1,int(np.hypot(*(bb-a))/20)); t=(np.arange(k)+0.5)/k; pts.append(a+t[:,None]*(bb-a))
        s.rxy=np.vstack(pts); s.rtree=cKDTree(s.rxy)
        s.src={t:np.array([P([r[1]],[r[2]])[0] for r in R['src'] if r[0]==t]).reshape(-1,2) for t in TYPES}
        s.rose=np.load(f'../data/wind/{name}_rose.npy')
    def elev(s,xy):
        lon,lat=s.inv.transform(xy[:,0],xy[:,1]); z=np.full(len(xy),np.nan)
        for f in DEMS:
            with rasterio.open(f) as r:
                b=r.bounds; m=(lon>=b.left)&(lon<b.right)&(lat>b.bottom)&(lat<=b.top)
                if m.any(): z[m]=np.array([v[0] for v in r.sample(zip(lon[m],lat[m]))])
        return z
    def background(s,xy,R=300.):
        d=np.hypot(*(xy-s.center).T)/1000
        ba=np.array([s.barea[i].sum() for i in s.btree.query_ball_point(xy,R)])/(np.pi*R*R)
        rl=np.array([len(i) for i in s.rtree.query_ball_point(xy,R)])*0.02
        e=s.elev(xy)
        return dict(dcen=d,bld=ba,road=rl,elev=e)
    def kernels(s,xy,L,gam):
        """dict type -> n x J matrix exp(-d/L)*(1-gam+gam*16*rose(bearing s->source))"""
        out={}
        for t in TYPES:
            S=s.src[t]
            if len(S)==0: out[t]=np.zeros((len(xy),0)); continue
            dx=S[None,:,0]-xy[:,None,0]; dy=S[None,:,1]-xy[:,None,1]; d=np.hypot(dx,dy)
            brg=(np.degrees(np.arctan2(dx,dy))+360)%360   # direction from s towards source = wind FROM direction that carries to s
            sec=((brg+11.25)%360//22.5).astype(int)
            w=1-gam+gam*16*s.rose[sec]
            out[t]=np.exp(-d/L)*w
        return out
def grid(city,xy_samples,step=400.):
    from scipy.spatial import Delaunay
    lo=xy_samples.min(0); hi=xy_samples.max(0)
    gx,gy=np.meshgrid(np.arange(lo[0],hi[0],step),np.arange(lo[1],hi[1],step)); G=np.c_[gx.ravel(),gy.ravel()]
    tri=Delaunay(xy_samples); G=G[tri.find_simplex(G)>=0]
    d,_=cKDTree(xy_samples).query(G); return G[d<1500]
