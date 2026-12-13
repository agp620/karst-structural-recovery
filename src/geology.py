from inputs import *
from functools import lru_cache
from scipy.ndimage import distance_transform_edt,zoom
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
import hashlib

@lru_cache(None)
def chol(ax):
    d=np.subtract.outer(ax,ax)/P['thickness_prior']['range']
    return np.linalg.cholesky(np.exp(-.5*d*d)+np.eye(len(ax))*1e-12)
def fitted(data,n,member):
    x,y=data['x'],data['y']
    obs=data['obs'][:n]
    seed=int(data['seed'])
    top=data['m'+str(member)]
    i,j=sites(x,y)[:,:n]
    np.testing.assert_array_equal(np.c_[x[i],y[j]],obs[:,:2])
    prior=P['thickness_prior']
    sigma=P['errors_m'][1]
    xy=np.stack(np.meshgrid(x,y,indexing='ij'),axis=2).reshape(-1,2)
    cross=prior['regional_sd']**2+prior['sd']**2*np.exp(-.5*cdist(xy,obs[:,:2],'sqeuclidean')/prior['range']**2)
    C=cross.reshape(len(x),len(y),n)[i,j]+sigma**2*np.eye(n)
    h=np.full(top.shape,float(prior['mean']))
    e=np.zeros(n)
    if member:
        rng=np.random.default_rng([seed,member,2])
        h+=prior['regional_sd']*rng.normal()+prior['sd']*(chol(tuple(x))@rng.normal(size=h.shape)@chol(tuple(y)).T)
        e=rng.normal(0,sigma,12)[:n]
    h+=(cross @ np.linalg.solve(C,obs[:,3]-h[i,j]-e)).reshape(h.shape)
    return top,np.maximum(h,0.),float((h<0).mean())
@lru_cache(maxsize=6)
def grid(case,fine):
    axes,active,xyz,top,h=inputs(case)
    if fine:
        require(active.all(),'refine only full domain')
        axes=tuple(np.linspace(a[0],a[-1],2*len(a)-1) for a in axes)
        active=np.ones(tuple(map(len,axes)),bool)
    x,y,z=axes
    step=np.array([a[1]-a[0] for a in axes])
    ends=list(map(tuple,old.nearest_cells(xyz,axes)))
    np.testing.assert_array_equal(old.coordinates(ends,axes),xyz)
    u,v=x[:,None],y[None,:]
    def r2(a):return (u-a[0])**2+(v-a[1])**2
    def gauss(a,s,h):
        return np.exp(-.5*(r2(a)[...,None]/s**2+((z-a[2])/h)**2))
    if case in P['pilot']:
        pts=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,3)
        def kernel(loc,scale,amp):
            d=cKDTree(loc/scale).query(pts/scale)[0].reshape(active.shape).astype('f4')
            return amp*np.exp(-.5*d**2)
        rec=kernel(xyz[:2],[350,350,250],.85)
        out=kernel(xyz[2:],[600,600,400],.78)
    else:
        rec=(.85*np.maximum(gauss(xyz[0],350,250),gauss(xyz[1],350,250))).astype('f4')
        out=(.78*gauss(xyz[2],600,400)).astype('f4')
    envelopes=[]
    for a in xyz[:2]:
        di=np.sqrt(r2(a))
        ref=a[2]+(xyz[2,2]-a[2])*di/(di+np.sqrt(r2(xyz[2])))
        envelopes.append((old.P['lambda_z']*abs(z-ref[...,None])).astype('f4'))
    return dict(active=active,axes=axes,xyz=xyz,step=step,ends=ends,rec=rec,out=out,envelopes=envelopes,top=top,h=h)
def build(case,g,top,h):
    z=g['axes'][2]
    if top.shape!=g['active'].shape[:2]:
        def refine(a):return zoom(a,np.array(g['active'].shape[:2])/a.shape,order=1)
        top,h=refine(top),refine(h)
    low=(z>=(top-h)[...,None])&(z<top[...,None])&g['active']
    unit=np.where(g['active'],np.where(low,2,np.where(z>=top[...,None],1,3)),0) if case in P['pilot'] else low
    edge=np.zeros_like(low)
    for dim in range(3):
        a=np.moveaxis(unit,dim,0)
        b=np.moveaxis(edge,dim,0)
        diff=(a[1:]!=a[:-1])
        if case in P['pilot']:diff&=(a[1:]>0)&(a[:-1]>0)
        b[1:]|=diff
        b[:-1]|=diff
    dist=distance_transform_edt(~edge,sampling=g['step'])
    contact=(.55*np.exp(-.5*(dist/225)**2)).astype('f4')
    support=.35*np.where(low,.05,1.).astype('f4')+.15*contact+.16*g['rec']+.14*g['out']
    base=-np.log(support+old.P['epsilon'])+low.astype('f4')*old.P['penalty_by_class'][4]
    return base,low
