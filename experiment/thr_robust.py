"""Robustness of the hot-spot metric to the threshold definition. Designs fixed (method's own tau unchanged)."""
import pickle,numpy as np,pandas as pd
from scipy.stats import wilcoxon
EL=['Pb','Zn','Cu','Hg','As','Cd','Ni']; CITIES=['dublin','cork','galway','limerick','waterford']
ODK={'Pb':130,'Zn':220,'Cu':132,'Ni':80,'As':10,'Cd':2,'Hg':2.1}          # ГН 2.1.7.2511-09 (суглинистые, pH>5,5); Hg — ПДК
NLI={'Pb':530,'Zn':720,'Cu':190,'Ni':100,'As':76,'Cd':13,'Hg':36}          # Dutch intervention values 2009 (inorganic Hg)
S=pd.read_csv('samples.csv')
def thr(D,e,kind):
    y=D[e].values
    if kind.startswith('q'): return np.quantile(y,float(kind[1:])/100)
    if kind=='kc2': return 2*np.median(y)
    if kind=='odk': return ODK[e]
    if kind=='nli': return NLI[e]
KINDS=['q90','q95','q99','kc2','odk','nli']
rows=[]
for c in CITIES:
    D=S[S.city==c].reset_index(drop=True); R=pickle.load(open(f'res/sel_{c}.pkl','rb'))
    for (r,b),sels in R['SEL'].items():
        test_i,start,cand=R['SPLIT'][r]; pool=np.r_[start,cand]
        for k in KINDS:
            for e in EL:
                top=D[e].values>=thr(D,e,k) if k.startswith('q') else D[e].values>thr(D,e,k)
                nh=top[pool].sum()
                if nh<3: continue
                for m,s in sels.items():
                    obs=np.r_[start,s]; rows.append(dict(city=c,rep=r,budget=b,thr=k,el=e,method=m,cap=top[obs].sum()/nh,nh=nh))
d=pd.DataFrame(rows); d.to_csv('thr_robust_raw.csv',index=False)
g=d.groupby(['city','rep','budget','thr','method']).cap.mean().reset_index()
# coverage: which (city,element) are included per threshold
cov=d[(d.method=='random')&(d.budget==50)].groupby(['thr','city']).el.nunique().unstack(); print(cov)
nh=d[(d.method=='random')&(d.budget==50)&(d.rep==0)].groupby(['thr']).nh.median(); print(nh)
M=['ours_lam0.5','categorical','kv','mi','kmeans','clhs','random']
T=g.groupby(['thr','budget','method','city']).cap.mean().groupby(['thr','budget','method']).mean().unstack('method')[M]
print(T.round(3).to_string()); T.to_csv('thr_robust_summary.csv')
# paired: ours vs categorical / random per city at 50
out=[]
for (k,b,c),G in g.groupby(['thr','budget','city']):
    A=G[G.method=='ours_lam0.5'].set_index('rep').cap
    for m in ('categorical','random','kv'):
        B=G[G.method==m].set_index('rep').cap; i=A.index.intersection(B.index); dd=(A[i]-B[i]).values
        out.append(dict(thr=k,budget=b,city=c,other=m,ours=A[i].mean(),oth=B[i].mean(),diff=dd.mean(),p=wilcoxon(dd).pvalue if np.any(dd!=0) else 1.0))
O=pd.DataFrame(out); O.to_csv('thr_robust_paired.csv',index=False)
print(O[O.budget==50].pivot_table(index=['thr','city'],columns='other',values='p').round(4).to_string())
print(O[O.budget==50].pivot_table(index=['thr','city'],columns='other',values='diff').round(3).to_string())
