import numpy as np
from scipy.stats import norm
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from sklearn.cluster import KMeans
from model import Design,GN,V0
from scipy.linalg import cho_factor,cho_solve

class CityModel:
    """prior mean/cov over V = all sample points + grid for one element under params p"""
    def __init__(s,C,V,p,elev_ref,use_bg,use_src,cache):
        key=(p['L'],p['gam'],use_bg,use_src)
        if key not in cache: cache[key]=Design(C,V,p['L'],p['gam'],elev_ref,use_bg,use_src)
        D=cache[key]
        s.mu=D.F()@p['beta']
        K=p['s2']*np.exp(-D.D/p['rho'])+V0
        if use_src:
            for i,g in enumerate(GN): K=K+p['sg'][i]*D.G[g]
        F=D.F()
        if 'beta_city' in p:
            bc=p['beta_city']; sb=(1.4826*np.median(np.abs(bc-np.median(bc,0)),0))**2; sb[0]=0   # robust between-city spread
            K=K+(F*sb)@F.T
        s.K=K; s.tau2=p['tau2']
    def condition(s,obs,y,idx=None):
        """posterior mean/cov at idx (default all) given obs indices with values y"""
        if idx is None: idx=np.arange(len(s.mu))
        if len(obs)==0: return s.mu[idx].copy(),s.K[np.ix_(idx,idx)].copy()
        Koo=s.K[np.ix_(obs,obs)]+s.tau2*np.eye(len(obs)); cf=cho_factor(Koo,lower=True)
        Kio=s.K[np.ix_(idx,obs)]
        m=s.mu[idx]+Kio@cho_solve(cf,y-s.mu[obs]); P=s.K[np.ix_(idx,idx)]-Kio@cho_solve(cf,Kio.T)
        return m,P
    def predict(s,obs,y,idx):
        Koo=s.K[np.ix_(obs,obs)]+s.tau2*np.eye(len(obs)); cf=cho_factor(Koo,lower=True)
        return s.mu[idx]+s.K[np.ix_(idx,obs)]@cho_solve(cf,y-s.mu[obs])

def greedy_var(models,start,ystart,cand,grid,n,thr=None,alpha=0.15,lam=0.0,log=None):
    """weighted greedy variance reduction summed over elements. thr: dict el->tau (None => unweighted)"""
    U=np.r_[grid,cand]; ng=len(grid); ci=np.arange(ng,len(U))
    st=[]; x_m={}
    for e,M in models.items():
        m,P=M.condition(start,ystart[e],U); vbar=np.mean(np.diag(P)[:ng]); x_m[e]=m[ng:]
        st.append([e,m[:ng],P,M.tau2,vbar])
    chosen=[]; avail=np.ones(len(cand),bool)
    for k in range(n):
        score=np.zeros(len(cand)); det=np.zeros(len(cand))
        for e,mg,P,t2,vb in st:
            if lam>0:
                mc=x_m[e]; det+=norm.sf((thr[e]-mc)/np.sqrt(np.diag(P)[ci]+t2))
            sd=np.sqrt(np.maximum(np.diag(P)[:ng],1e-12))
            w=np.ones(ng) if thr is None else norm.pdf((mg-thr[e])/sd)+alpha
            Pgc=P[:ng][:,ci]; score+= (w[:,None]*Pgc**2).sum(0)/(np.diag(P)[ci]+t2)/vb
        if lam>0:
            a=avail; vr=score/max(score[a].max(),1e-12); dt=det/max(det[a].max(),1e-12)
            score=(1-lam)*vr+lam*dt
        score[~avail]=-np.inf; j=int(np.argmax(score)); chosen.append(cand[j]); avail[j]=False
        if log is not None and lam>0: log.append(((1-lam)*vr[j],lam*dt[j],det[j]/len(st)))
        for x in st:
            P=x[2]; c=ci[j]; v=P[:,c].copy(); x[2]=P-np.outer(v,v)/(v[c]+x[3])
    return chosen

def greedy_mi(M,cand,grid,n,start):
    """Krause, Singh & Guestrin (2008) greedy mutual information on the plain GP.
    V = start ∪ cand ∪ grid. delta_y = Var(y|A)/Var(y|V minus A minus y)"""
    U=np.r_[start,cand,grid]; ns=len(start); ci=np.arange(ns,ns+len(cand))
    K=M.K[np.ix_(U,U)]+1e-3*np.eye(len(U))
    SA=K.copy()
    def cond(Sg,a):
        v=Sg[:,a].copy(); return Sg-np.outer(v,v)/(v[a]+M.tau2)
    def drop(Pm,a):
        v=Pm[:,a].copy(); Pm=Pm-np.outer(v,v)/v[a]; Pm[a,:]=0; Pm[:,a]=0; Pm[a,a]=1; return Pm
    Prec=np.linalg.inv(K)
    for a in range(ns): SA=cond(SA,a); Prec=drop(Prec,a)
    chosen=[]; avail=np.ones(len(cand),bool)
    for k in range(n):
        num=np.diag(SA)[ci]; den=1/np.maximum(np.diag(Prec)[ci],1e-12)
        sc=num/den; sc[~avail]=-np.inf; j=int(np.argmax(sc)); a=ci[j]
        chosen.append(cand[j]); avail[j]=False; SA=cond(SA,a); Prec=drop(Prec,a)
    return chosen

def kmeans_cov(xy_all,cand,grid_xy,n,start,seed):
    km=KMeans(n+len(start),n_init=3,random_state=seed).fit(grid_xy)
    cen=km.cluster_centers_
    # drop centers closest to start points
    if len(start):
        d=cdist(cen,xy_all[start]).min(1); cen=cen[np.argsort(d)[len(start):]]
    chosen=[]; avail=list(cand)
    for c in cen:
        j=int(np.argmin(np.hypot(*(xy_all[avail]-c).T))); chosen.append(avail.pop(j))
    return chosen

def clhs(Xc,cand,n,rng,iters=3000):
    """conditioned Latin hypercube (Minasny & McBratney 2006), continuous objective only"""
    k=Xc.shape[1]; q=np.array([np.quantile(Xc[:,j],np.linspace(0,1,n+1)) for j in range(k)])
    def obj(I):
        o=0
        for j in range(k):
            h=np.histogram(Xc[I,j],bins=np.unique(q[j]))[0]; o+=np.abs(h-1).sum() if len(h)==n else np.abs(h-n/len(h)).sum()
        cr=np.corrcoef(Xc[I].T); c0=np.corrcoef(Xc.T); return o+np.nansum(np.abs(cr-c0))
    I=rng.choice(len(cand),n,replace=False); f=obj(I); T=1.0
    for it in range(iters):
        J=I.copy(); out=np.setdiff1d(np.arange(len(cand)),J)
        if len(out)==0: break
        J[rng.integers(n)]=rng.choice(out); g=obj(J)
        if g<f or rng.random()<np.exp((f-g)/T): I,f=J,g
        T*=0.998
    return [cand[i] for i in I]

def categorical(xy_all,cand,start,n,src_xy,src_heavy,kv,prior_mean,kern):
    """categorical expert baseline: quotas 36/30/12/10/8/4 %"""
    q=np.floor(np.array([36,30,12,10,8,4])*n/100).astype(int); q[0]+=n-q.sum()
    C=xy_all[cand]; avail=np.ones(len(cand),bool); chosen=[]
    def take(j):
        avail[j]=False; chosen.append(cand[j])
    dsrc=cdist(C,src_xy) if len(src_xy) else np.full((len(C),1),1e9)
    # 1) rings 180-550 m around sources, greedy max new sources covered, heavy first
    ring=(dsrc>=180)&(dsrc<=550); covered=np.zeros(dsrc.shape[1],bool); wsrc=np.where(src_heavy,2.,1.)
    for _ in range(q[0]):
        g=(ring[:,~covered]*wsrc[~covered]).sum(1) if (~covered).any() else ring.sum(1)*0
        g=g.astype(float); g[~avail]=-1
        if g.max()<=0: break
        j=int(np.argmax(g)); covered|=ring[j]; take(j)
    # 2) transects source -> nearest existing sample at 1/3, 2/3
    S=xy_all[start]; ideal=[]
    order=np.argsort(-wsrc*0+np.arange(len(src_xy))) if len(src_xy) else []
    for si in order:
        s=src_xy[si]; t=S[np.argmin(np.hypot(*(S-s).T))]
        for f in (1/3,2/3): ideal.append(s+f*(t-s))
    tree_ok=0
    for p in ideal:
        if tree_ok>=q[1]: break
        d=np.hypot(*(C-p).T); d[~avail]=np.inf; j=int(np.argmin(d))
        if d[j]<400: take(j); tree_ok+=1
    # 3) background: >550 m from sources, farthest-point
    def farthest(mask,k):
        for _ in range(k):
            ok=np.where(avail&mask)[0]
            if not len(ok): return
            ref=xy_all[np.r_[start,chosen]]; d=cdist(C[ok],ref).min(1); take(ok[int(np.argmax(d))])
    farthest(dsrc.min(1)>550,q[2])
    # 4) highest kriging variance, 5) high exposure far from data (overconfidence), 6) highest predicted conc
    for score,k in ((kv,q[3]),(kern*(cdist(C,S).min(1)>1000),q[4]),(prior_mean,q[5])):
        s=score.astype(float).copy()
        for _ in range(k):
            s[~avail]=-np.inf; j=int(np.argmax(s)); take(j)
    farthest(np.ones(len(C),bool),n-len(chosen))
    return chosen
