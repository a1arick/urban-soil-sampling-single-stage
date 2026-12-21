import pandas as pd,numpy as np,glob,json
from pyproj import Transformer
from sklearn.cluster import KMeans
EL=['Pb','Zn','Cu','Hg','As','Cd','Ni']
def load(f):
    d=pd.read_excel(f,sheet_name=0)
    cols={}
    for e in EL:
        c=[k for k in d.columns if k.startswith(e+'_')]
        cols[e]=c[0]
    out=pd.DataFrame({'id':d.Sample_ID,'x':d.Easting_ITM,'y':d.Northing_ITM})
    for e in EL: out[e]=pd.to_numeric(d[cols[e]],errors='coerce')
    print(f[-60:],cols)
    return out
D=load(glob.glob('../data/gsi/IE_GSI_Geochemistry_Shallow_Topsoil_A_ICPar_G8*/*.xlsx')[0]); D['city']='dublin'
G=load(glob.glob('../data/gsi/IE_GSI_Geochemistry_Shallow_Topsoil_A_G12*/*.xlsx')[0])
km=KMeans(4,n_init=10,random_state=0).fit(G[['x','y']])
names={}
for k,c in enumerate(km.cluster_centers_):
    names[k]= 'waterford' if c[0]>640000 else 'galway' if c[1]>700000 else 'cork' if c[1]<600000 else 'limerick'
G['city']=[names[k] for k in km.labels_]
S=pd.concat([D,G],ignore_index=True)
print(S.groupby('city').size()); print(S[EL].describe().T[['min','50%','max']]); print(S[EL].isna().sum())
tr=Transformer.from_crs(2157,4326,always_xy=True)
S['lon'],S['lat']=tr.transform(S.x.values,S.y.values)
bb={}
for c,g in S.groupby('city'):
    bb[c]=[g.lon.min()-0.03,g.lat.min()-0.02,g.lon.max()+0.03,g.lat.max()+0.02]
print(bb)
S.to_csv('samples.csv',index=False); json.dump(bb,open('bbox.json','w'))
