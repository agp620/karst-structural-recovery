"""Continuous geometry. Segment sets have shape (n, 2, 3), in metres."""
from common import np, CFG, TOL, require, path_edges
from numba import njit

def clip(edges,ends,radius):
    """Clip segments analytically outside the union of endpoint spheres."""
    e=np.array(edges,dtype=float,copy=True)
    for center in np.asarray(ends):
        if not len(e):
            break
        a=e[:,0]
        d=e[:,1]-a
        v=center-a
        q=(d*d).sum(1)
        require(q.min()>0,'zero-length segment')
        t=(v*d).sum(1)/q
        r2=(radius**2-((v-t[:,None]*d)**2).sum(1))/q
        r=np.sqrt(np.maximum(0.,r2))
        lo=np.clip(t-r,0,1)
        hi=np.clip(t+r,0,1)
        hit=(hi-lo)>1.e-12
        left=hit & (lo>1.e-12)
        right=hit & (hi<1-1.e-12)
        e=np.concatenate([e[~hit],np.stack([a[left],a[left]+lo[left,None]*d[left]],1),
                          np.stack([a[right]+hi[right,None]*d[right],e[right,1]],1)])
    return e

@njit
def nearest(points,edges):
    """Exact point-to-segment distance, with a bounding-box lower bound."""
    n=len(edges)
    data=np.empty((n,13))
    for i in range(n):
        sq=0.
        for k in range(3):
            a=edges[i,0,k]
            b=edges[i,1,k]
            data[i,k]=a
            data[i,k+3]=b-a
            data[i,k+6]=min(a,b)
            data[i,k+9]=max(a,b)
            sq+=(b-a)**2
        data[i,12]=1./sq
    dist=np.empty(len(points))
    for j in range(len(points)):
        x,y,z=points[j,0],points[j,1],points[j,2]
        best=np.inf
        for i in range(n):
            dx=max(0.,data[i,6]-x,x-data[i,9])
            if dx*dx>best: continue
            dy=max(0.,data[i,7]-y,y-data[i,10])
            dz=max(0.,data[i,8]-z,z-data[i,11])
            if dx*dx+dy*dy+dz*dz>best: continue
            u=x-data[i,0]
            v=y-data[i,1]
            w=z-data[i,2]
            p,q,r=data[i,3],data[i,4],data[i,5]
            t=min(1.,max(0.,(u*p+v*q+w*r)*data[i,12]))
            best=min(best,(u-t*p)**2+(v-t*q)**2+(w-t*r)**2)
        dist[j]=np.sqrt(best)
    return dist

def samples(edges,step):
    lens=np.linalg.norm(edges[:,1]-edges[:,0],axis=1)
    counts=np.ceil(lens/step).astype(int)
    ids=np.repeat(np.arange(len(edges)),counts)
    fractions=(np.arange(len(ids))-(np.cumsum(counts)-counts)[ids]+.5)/counts[ids]
    points=edges[ids,0]+(edges[ids,1]-edges[ids,0])*fractions[:,None]
    return points,(lens/counts)[ids]

def p90(dist,weight):
    idx=np.argsort(dist)
    cumulative=np.cumsum(weight[idx])
    return dist[idx[np.searchsorted(cumulative,.9*cumulative[-1])]]

def distance_stats(candidate,ref,step=CFG['max_midpoint_step_m']):
    cand=clip(candidate,ref['ends'],CFG['exclude_endpoint_m'])
    require(len(cand)>0,'empty clipped network')
    p,w=samples(cand,step)
    q,v=samples(ref['clipped'],step)
    to_truth=nearest(p,ref['clipped'])
    to_cand=nearest(q,cand)
    f,b=p90(to_truth,w),p90(to_cand,v)
    res=dict(candidate_m=w.sum(),reference_m=v.sum(),c_to_t_p90_m=f,t_to_c_p90_m=b,
             symmetric_p90_m=max(f,b))
    for d in TOL:
        res['precision'+str(d)+'_pct']=100*w[to_truth<=d+1e-9].sum()/w.sum()
    return res

def area_center(edges):
    return np.average(edges.mean(axis=1),axis=0,weights=np.linalg.norm(edges[:,0]-edges[:,1],axis=1))

def unique_edges(lines):
    return np.array(sorted({tuple(sorted((tuple(u),tuple(v)))) for line in lines
                          for u,v in zip(line,line[1:])}),dtype=float)

def as_reference(t):
    lines=[np.array(e['xyz_m']) for e in t['edges']]
    edges=np.vstack([path_edges(line) for line in lines])
    ends=np.array([t['nodes'][k] for k in t['terminals']])
    ref=dict(truth=t,ends=ends,lines=lines,edges=edges,clipped=clip(edges,ends,CFG['exclude_endpoint_m']))
    if t['case']=='V3':
        ref['deep']=lines[t['deep_edge']]
        ref['cycle_center']=area_center(np.vstack([path_edges(lines[t[k]]) for k in ('deep_edge','shallow_edge')]))
    return ref
