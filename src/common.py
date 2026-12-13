"""Stage 1 I/O. Upstream files are read-only. Each output is verified on re-use."""
from pathlib import Path
import csv, json, gzip, hashlib, io, os
from collections import Counter, defaultdict
import numpy as np

HOME = Path(__file__).absolute().parents[1]
CFG=json.loads((HOME/'experiments/metrics.json').read_bytes())
CELL = np.array(CFG['cell_m'],float)
TOL = CFG['tolerances_m']
D = CFG['primary_tolerance_m']
CASES = ('V1','V2','V3')

def require(ok,label):
    if not ok:
        raise ValueError(label)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def surface(g,x,y):
    z,a,b,c,w,d=g['upper']
    return z+a*x+b*(y-500)+c*np.sin(2*np.pi*x/w)+d*np.sin(2*np.pi*y/1000)

def thickness(g,x,y):
    h=np.full(np.broadcast_shapes(np.shape(x),np.shape(y)),float(g['thickness']))
    if 'thin' in g:
        u,v,minimum,sx,sy=g['thin']
        h-=(h-minimum)*np.exp(-.5*(((x-u)/sx)**2+((y-v)/sy)**2))
    for u,v,sx,sy in g['windows']:
        h=np.where((x>=u-sx/2)&(x<u+sx/2)&(y>=v-sy/2)&(y<v+sy/2),0.,h)
    return h

def path_edges(line):
    a=np.asarray(line,float)
    return np.stack([a[:-1],a[1:]],axis=1)

def truth(case):
    return json.loads((HOME/'data/truth'/f'{case}.json').read_bytes())
