"""Before-trip forecast of the number of exceedances among planned points vs what was actually found (Ireland, LOCO).
expected(N) = sum_{i in plan[:N]} P(z_i > tau | 6 start samples)  ;  actual(N) = #{i in plan[:N]: y_i > tau}"""
import json,sys,pickle,numpy as np,pandas as pd
from features import City,grid as mkgrid
from sel import CityModel
from scipy.stats import norm
EL=['Pb','Zn','Cu','Hg','As','Cd','Ni']; CITIES=['dublin','cork','galway','limerick','waterford']
osm=json.load(open('osm_ie.json')); S=pd.read_csv('samples.csv')
T={e:np.quantile(np.log(S[e]),0.9) for e in EL}
rows=[]
for test in CITIES:
    C=City(test,osm); D=S[S.city==test].reset_index(drop=True); xy=D[['x','y']].values; n=len(xy)
    step=400.
    while True:
        G=mkgrid(C,xy,step)
        if len(G)<=600: break
        step*=1.15
    V=np.r_[xy,G]; er=np.nanmedian(C.elev(xy)); Y={e:np.log(D[e].values) for e in EL}
    P=pickle.load(open(f'eb/full_{test}.pkl','rb')); cache={}; M={e:CityModel(C,V,P[e],er,True,True,cache) for e in EL}
    R=pickle.load(open(f'res/sel_{test}.pkl','rb'))
    for r,(test_i,start,cand) in R['SPLIT'].items():
        pr={}
        for e in EL:
            m,Pc=M[e].condition(start,Y[e][start],np.arange(n)); pr[e]=norm.sf((T[e]-m)/np.sqrt(np.clip(np.diag(Pc),1e-9,None)+M[e].tau2))
        for meth in ('ours_lam0.5','random','categorical','kv'):
            for b in (25,50,100):
                if (r,b) not in R['SEL']: continue
                s=R['SEL'][(r,b)][meth]
                Ns=range(10,b+1,10) if meth in('ours_lam0.5','random','kv') and b==100 else [b]
                if meth in('ours_lam0.5','random','kv') and b!=100 and (r,100) in R['SEL']: continue
                for N in Ns:
                    ss=s[:N]
                    for e in EL: rows.append(dict(city=test,rep=r,method=meth,N=N,el=e,expected=pr[e][ss].sum(),actual=int((Y[e][ss]>T[e]).sum())))
    print(test,flush=True)
pd.DataFrame(rows).to_csv('budget_calib.csv',index=False)
