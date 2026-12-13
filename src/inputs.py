"""Synthetic geological inputs. Does not import reference polylines."""
from pathlib import Path
import json,numpy as np
from common import HOME,surface,thickness,require
from types import SimpleNamespace
P=json.loads((HOME/'experiments/model.json').read_bytes())
D=HOME/'data/geology'
old=SimpleNamespace(P=P['cost'],nearest_cells=lambda p,axes:np.floor(p/[25,25,10]).astype(int),coordinates=lambda idx,axes:(np.asarray(idx)+.5)*[25,25,10])
def inputs(case):
    g=json.loads((D/(case+'.json')).read_bytes())
    axes=np.arange(12.5,2000,25),np.arange(12.5,1000,25),np.arange(5.,400,10)
    u,v=axes[0][:,None],axes[1][None,:]
    return axes,np.ones((80,40,40),bool),np.array(g['ends']),surface(g,u,v),thickness(g,u,v)
def sites(x,y):
    positions=np.array([[a,b] for b in [1,5,2,4] for a in [1,3,5]])/6
    return np.floor((positions*[2000,1000]-[x[0],y[0]])/25+.50000001).astype(int).T
def seeds(c,i):
    ix=P['formal'].index(c)*100+i
    return P['obs_seed'][1]+ix,P['geo_seed'][1]+ix,P['path_seed'][1]+ix*40
def observations(c,i):
    (x,y,z),_,_,u,h=inputs(c)
    a,b=sites(x,y)
    seed,k,_=seeds(c,i)
    pair=np.c_[u[a,b],h[a,b]]
    return dict(x=x,y=y,seed=k,obs=np.c_[x[a],y[b],pair+np.random.default_rng(seed).normal(size=(12,2))*P['errors_m']])
def jobs(batch):
    if batch=='initial':return [(c,i,n) for c in ['V1','V2','V3'] for i in range(1,13) for n in (6,12)]
    if batch=='fresh':return [(c,i,12) for c,r in [('V2',range(13,31)),('V4',range(1,13))] for i in r]
    if batch=='tree':return [(c,i,12) for c in ['V2','V3'] for i in range(1,13)]
    if batch=='allocation':return [('V2',i,12) for i in range(1,13)]
    if batch=='exchange':return [(c,i,12) for c in ('V1','V2') for i in range(1,13)]
    raise ValueError(batch)
