from common import require,HOME,json
CFG={"model":json.loads((HOME/"experiments/model.json").read_bytes())["indicator"]}
import numpy as np
from scipy.special import ndtr,ndtri
from scipy.spatial.distance import cdist
par=CFG['model']
mu,sd,regional,ell,sigma=[par[k] for k in ('mean','sd','regional_sd','range','sigma')]
s=np.hypot(sd,regional)
pi=ndtr(-mu/s)
def corr(u,v):
    return np.exp(-.5*cdist(u,v,'sqeuclidean')/ell**2)
def likelihood(y,prior):
    # Rounded observations are not censored. H=0 vs H>0 with normal measurement noise.
    total=np.hypot(s,sigma)
    m=(mu*sigma**2+y*s**2)/total**2
    se=s*sigma/total
    f0=np.exp(-.5*(y/sigma)**2)/sigma
    f1=np.exp(-.5*((y-mu)/total)**2)/total*ndtr(m/se)/ndtr(mu/s)
    return np.clip(prior*f0/(prior*f0+(1-prior)*f1),1e-14,1-1e-14)
def generate(x,y,xy,measured,seed):
    seed=int(seed)
    cells=np.stack(np.meshgrid(x,y,indexing='ij'),axis=2).reshape(-1,2)
    pos=np.argmin(cdist(xy,cells),axis=1)
    require(len(set(pos))==12 and np.array_equal(cells[pos],xy),'survey coordinates')
    R=corr(cells,xy)
    bridge=np.linalg.solve(R[pos],R.T).T
    C=regional**2+sd**2*R
    L=[np.linalg.cholesky(corr(v[:,None],v[:,None])+np.eye(len(v))*1e-12) for v in (x,y)]
    def spatial(rng):
        return (L[0]@rng.normal(size=(len(x),len(y)))@L[1].T).ravel()
    out={}
    for mult,label in zip(par['priors'],['half','base','double']):
        prior=pi*mult
        prob=likelihood(measured,prior)
        out[label+'_p']=prob
        maps=[]
        draws=[]
        for k in range(1,9):
            rng=np.random.default_rng([seed,k,par['status_seed_suffix']])
            u=rng.uniform(size=len(pos))
            absent=u<prob
            # Site-specific quantile transport into the lower/upper Gaussian tail.
            q=np.where(absent,prior*u/prob,prior+(1-prior)*(u-prob)/(1-prob))
            latent=spatial(rng)
            field=latent+bridge@(ndtri(np.clip(q,1e-14,1-1e-14))-latent[pos])
            drop=field<ndtri(prior)
            require(np.array_equal(drop[pos],absent),'site state reproduction')
            # Couple the positive thickness field to the archived continuous draws.
            rng=np.random.default_rng([seed,k,2])
            h=mu+regional*rng.normal()+sd*spatial(rng)
            eps=rng.normal(0,sigma,len(pos))
            keep=~absent
            ix=pos[keep]
            X=C[:,keep]
            w=np.linalg.solve(X[ix]+sigma**2*np.eye(len(ix)),X.T).T
            cond=h+w@(measured[keep]-h[ix]-eps[keep])
            center=mu+w@(measured[keep]-mu)
            stdev=np.sqrt(np.maximum(s*s-(w*X).sum(axis=1),1.e-12))
            tail=ndtr(-center/stdev)
            v=tail+(1-tail)*ndtr((cond-center)/stdev)
            positive=center+stdev*ndtri(np.clip(v,1.e-14,1-1.e-14))
            require(np.isfinite(positive).all() and (positive>0).all(),'positive thickness')
            maps.append(np.where(drop,0.,positive).reshape(len(x),len(y)))
            draws.append(absent)
        out[label]=np.stack(maps)
        out[label+'_states']=np.stack(draws)
    return out
