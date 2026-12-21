import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from features import TYPES
GROUPS={'heavy':['industrial','works','power','quarry','landfill'],'transport':['port','railway'],'fuel':['fuel']}
GN=list(GROUPS)
BG=['ec3','bld','road','elev']
V0=1.0   # prior variance of city intercept (log units)
def bg_matrix(B,elev_ref):
    d=B['dcen']; e=np.clip(np.nan_to_num(B['elev']-elev_ref)/50,-2,2)
    return np.c_[np.exp(-d/3),np.sqrt(B['bld']),np.minimum(B['road']/2,2),e]
class Design:
    """precomputed per-city pieces for given (L,gam): bg matrix, source kernels grouped"""
    def __init__(s,C,xy,L,gam,elev_ref,use_bg=True,use_src=True):
        s.xy=xy; s.n=len(xy)
        s.X=bg_matrix(C.background(xy),elev_ref) if use_bg else np.zeros((len(xy),0))
        K=C.kernels(xy,L,gam) if use_src else {t:np.zeros((len(xy),0)) for t in TYPES}
        s.Kg={g:np.hstack([K[t] for t in GROUPS[g]]) for g in GN}
        s.M=np.c_[[s.Kg[g].sum(1) for g in GN]].T if use_src else np.zeros((len(xy),0))  # mean features (mu_g)
        s.D=cdist(xy,xy)
        s.G={g:s.Kg[g]@s.Kg[g].T for g in GN}
    def F(s): return np.c_[np.ones(s.n),s.X,s.M]
def cov_blocks(Da,Db,Dab,p,use_src=True):
    """cross-cov between point sets given designs; Dab distance matrix"""
    C=p['s2']*np.exp(-Dab/p['rho'])+V0
    if use_src:
        for i,g in enumerate(GN):
            if Da.Kg[g].shape[1]: C=C+p['sg'][i]*Da.Kg[g]@Db.Kg[g].T
    return C
def unpack(th,use_src):
    p={'s2':np.exp(th[0]),'rho':np.exp(th[1]),'tau2':np.exp(th[2])}
    p['sg']=np.exp(th[3:6]) if use_src else np.zeros(3)
    return p
def self_cov(D,p,use_src):
    C=p['s2']*np.exp(-D.D/p['rho'])+V0+p['tau2']*np.eye(D.n)
    if use_src:
        for i,g in enumerate(GN): C=C+p['sg'][i]*D.G[g]
    return C
def nll(th,designs,ys,use_src,ret_beta=False):
    p=unpack(th,use_src); A=0; b=0; parts=[]
    for D,y in zip(designs,ys):
        C=self_cov(D,p,use_src)
        try: cf=cho_factor(C,lower=True)
        except np.linalg.LinAlgError: return 1e10
        F=D.F(); CiF=cho_solve(cf,F); Ciy=cho_solve(cf,y)
        A=A+F.T@CiF; b=b+F.T@Ciy; parts.append((cf,F,y,Ciy,CiF))
    # beta prior: weak ridge so it's identifiable; intercept free (absorbed by V0 anyway)
    beta=np.linalg.solve(A+1e-6*np.eye(len(b)),b)
    out=0
    for cf,F,y,Ciy,CiF in parts:
        r=y-F@beta; out+=np.sum(np.log(np.diag(cf[0])))+0.5*r@cho_solve(cf,r)
    if ret_beta: return out,beta
    return out
def fit(designs,ys,use_src=True):
    th0=np.log([0.3,500.,0.2,0.05,0.05,0.05]) if use_src else np.log([0.3,500.,0.2])
    bnds=[(np.log(1e-3),np.log(5)),(np.log(50),np.log(5000)),(np.log(1e-3),np.log(5))]+([(np.log(1e-5),np.log(5))]*3 if use_src else [])
    r=minimize(nll,th0,args=(designs,ys,use_src),method='L-BFGS-B',bounds=bnds,options={'maxiter':60})
    val,beta=nll(r.x,designs,ys,use_src,True)
    p=unpack(r.x,use_src); p['beta']=beta; p['nll']=val
    # between-city spread of regression coefficients -> prior covariance of beta at a new city
    bc=[]
    for D,y in zip(designs,ys):
        C=self_cov(D,p,use_src); cf=cho_factor(C,lower=True); F=D.F()
        A=F.T@cho_solve(cf,F); bc.append(np.linalg.solve(A+1e-3*np.eye(len(A)),F.T@cho_solve(cf,y)))
    bc=np.array(bc); sb=np.var(bc,0,ddof=1); sb[0]=0   # intercept handled by V0
    p['Sbeta']=sb; p['beta_city']=bc; return p
