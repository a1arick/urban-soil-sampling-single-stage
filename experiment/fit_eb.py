import json,sys,numpy as np,pandas as pd,pickle,time
from features import City
from model import *
EL=['Pb','Zn','Cu','Hg','As','Cd','Ni']; CITIES=['dublin','cork','galway','limerick','waterford']
osm=json.load(open('osm_ie.json')); S=pd.read_csv('samples.csv')
Cs={c:City(c,osm) for c in CITIES}
XY={c:S[S.city==c][['x','y']].values for c in CITIES}
ER={c:np.nanmedian(Cs[c].elev(XY[c])) for c in CITIES}
variant=sys.argv[1]; test=sys.argv[2]   # variant: full|nowind|nosrc|nobg|plain
use_bg=variant not in('nobg','plain'); use_src=variant not in('nosrc','plain')
grid={'full':[(L,g) for L in (60,125,250,600) for g in (0,0.6)],'nobg':[(60,0),(125,0),(250,0)]}.get(variant,[(500,0)])
train=[c for c in CITIES if c!=test]
if test=='none': EL=['Pb','Zn','Cu','As','Ni']
res={}; allres={}
for (L,g) in grid:
    t=time.time()
    Ds=[Design(Cs[c],XY[c],L,g,ER[c],use_bg,use_src) for c in train]
    for e in EL:
        ys=[np.log(S[S.city==c][e].values) for c in train]
        p=fit(Ds,ys,use_src); p['L']=L; p['gam']=g; allres[(e,L,g)]=p
        if e not in res or p['nll']<res[e]['nll']: res[e]=p
    print(variant,test,L,g,round(time.time()-t,1),flush=True)
for e in EL: print(e,{k:(np.round(v,3) if k!='beta' else np.round(v,2)) for k,v in res[e].items()})
pickle.dump(res,open(f'eb/{variant}_{test}.pkl','wb'))
if variant=='full':
    nw={e:min([v for (ee,L,g),v in allres.items() if ee==e and g==0],key=lambda p:p['nll']) for e in EL}
    pickle.dump(nw,open(f'eb/nowind_{test}.pkl','wb')); pickle.dump(allres,open(f'eb/grid_{test}.pkl','wb'))
