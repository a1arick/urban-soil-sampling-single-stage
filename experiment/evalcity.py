import json,sys,pickle,time,numpy as np,pandas as pd
from features import City,grid as mkgrid
from model import Design
from sel import *
EL=['Pb','Zn','Cu','Hg','As','Cd','Ni']; CITIES=['dublin','cork','galway','limerick','waterford']
BUD=[25,50,100,150]
VAR={'full':(1,1),'nowind':(1,1),'nosrc':(1,0),'nobg':(0,1),'plain':(0,0)}
def run(test,R,seed0=0,out=None):
    osm=json.load(open('osm_ie.json')); S=pd.read_csv('samples.csv')
    T={e:np.quantile(np.log(S[e]),0.9) for e in EL}
    C=City(test,osm); D=S[S.city==test].reset_index(drop=True); xy=D[['x','y']].values; n=len(xy)
    step=400.
    while True:
        G=mkgrid(C,xy,step)
        if len(G)<=600: break
        step*=1.15
    V=np.r_[xy,G]; gi=np.arange(n,len(V)); er=np.nanmedian(C.elev(xy))
    Y={e:np.log(D[e].values) for e in EL}
    models={}
    for v,(ub,us) in VAR.items():
        import os
        if not os.path.exists(f'eb/{v}_{test}.pkl'): print('missing',v); continue
        P=pickle.load(open(f'eb/{v}_{test}.pkl','rb')); cache={}
        models[v]={e:CityModel(C,V,P[e],er,bool(ub),bool(us),cache) for e in EL}
    # averaged plain model for MI / categorical kriging variance
    class Avg: pass
    Mavg=Avg(); Mavg.K=np.mean([models['plain'][e].K/np.mean(np.diag(models['plain'][e].K)) for e in EL],0)
    Mavg.tau2=np.mean([models['plain'][e].tau2/np.mean(np.diag(models['plain'][e].K)) for e in EL]); Mavg.mu=np.zeros(len(V))
    # covariates for cLHS / categorical
    B=C.background(xy); K250=C.kernels(xy,250,0)
    heavy=sum(K250[t].sum(1) for t in ['industrial','works','power','quarry','landfill']); trans=sum(K250[t].sum(1) for t in ['port','railway'])
    X=np.c_[B['dcen'],np.sqrt(B['bld']),B['road'],np.nan_to_num(B['elev']),np.log1p(heavy),np.log1p(trans),np.log1p(K250['fuel'].sum(1))]
    srcs=[(t,p) for t in C.src for p in C.src[t]]; src_xy=np.array([p for t,p in srcs]); src_h=np.array([t in('industrial','works','power','quarry','landfill') for t,p in srcs])
    rows=[]
    for r in range(seed0,seed0+R):
        rng=np.random.default_rng(1000*CITIES.index(test)+r); t0=time.time()
        perm=rng.permutation(n); ntest=int(0.4*n); test_i=np.sort(perm[:ntest]); pool=perm[ntest:]
        start=np.sort(pool[:6]); cand=np.sort(pool[6:])
        nmax=min(150,len(cand)); buds=[b for b in BUD if b<=nmax]
        ys={e:Y[e][start] for e in EL}
        sels={}
        sels['random']=list(rng.permutation(cand)[:nmax])
        sels['kv']=greedy_var(models['plain'],start,ys,cand,gi,nmax,None)
        sels['mi']=greedy_mi(Mavg,cand,gi,nmax,start)
        for lam in (0.0,0.25,0.5,0.75,1.0):
            sels[f'ours_lam{lam}']=greedy_var(models['full'],start,ys,cand,gi,nmax,T,lam=lam)
        for v in [v for v in ['nowind','nosrc','nobg','plain'] if v in models]:
            sels['ours_'+v]=greedy_var(models[v],start,ys,cand,gi,nmax,T,lam=0.5)
        sels['ours_unw']=greedy_var(models['full'],start,ys,cand,gi,nmax,None)
        _,Pk=Mavg.K,None
        kvc=np.diag(Mavg.K)[cand]-np.einsum('ij,ij->i',Mavg.K[np.ix_(cand,start)]@np.linalg.inv(Mavg.K[np.ix_(start,start)]+Mavg.tau2*np.eye(6)),Mavg.K[np.ix_(cand,start)])
        pm=np.mean([(models['full'][e].mu[cand]-T[e]) for e in EL],0)
        for b in buds:
            per={m:s[:b] for m,s in sels.items()}
            per['kmeans']=kmeans_cov(V,cand,G,b,start,r)
            per['clhs']=clhs(X[cand],cand,b,rng)
            per['categorical']=categorical(xy,cand,start,b,src_xy,src_h,kvc,pm,heavy[cand])
            for m,s in per.items():
                obs=np.r_[start,np.array(s,int)]; assert len(set(obs))==len(obs)
                for e in EL:
                    top=Y[e]>=np.quantile(Y[e],0.95); cap=top[obs].sum()/max(1,top[cand].sum()+top[start].sum())
                    for est in ('plain','full'):
                        pr=models[est][e].predict(obs,Y[e][obs],test_i); yt=Y[e][test_i]
                        tp=((pr>T[e])&(yt>T[e])).sum(); fp=((pr>T[e])&(yt<=T[e])).sum(); fn=((pr<=T[e])&(yt>T[e])).sum()
                        ex=yt>T[e]; auc=np.nan
                        if 0<ex.sum()<len(ex):
                            from scipy.stats import rankdata
                            rk=rankdata(pr); auc=(rk[ex].sum()-ex.sum()*(ex.sum()+1)/2)/(ex.sum()*(~ex).sum())
                        rows.append(dict(auc=auc,city=test,rep=r,budget=b,method=m,el=e,est=est,rmse=np.sqrt(np.mean((pr-yt)**2)),
                                         tp=tp,fp=fp,fn=fn,cap=cap))
        print(test,r,round(time.time()-t0,1),flush=True)
        if out: pd.DataFrame(rows).to_csv(out,index=False)
    return pd.DataFrame(rows)
if __name__=='__main__':
    test=sys.argv[1]; R=int(sys.argv[2]); s0=int(sys.argv[3]) if len(sys.argv)>3 else 0
    run(test,R,s0,f'res/{test}_{s0}.csv')
