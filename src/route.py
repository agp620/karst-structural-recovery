"""Routing without a conduit reference. One budget unit generates one two-path network."""
import sys,time,gzip,csv
from concurrent.futures import ProcessPoolExecutor
from scipy.ndimage import gaussian_filter
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree,breadth_first_order
from skimage.graph import MCP_Geometric
from geology import *
from indicator import generate
def field(seed):
    w=np.random.default_rng(seed).standard_normal((160,80,80),dtype=np.float32)
    a=gaussian_filter(w,[6.,6.,3.],mode='reflect')
    a=a.reshape(80,2,40,2,40,2).mean(axis=(1,3,5))
    return old.P['noise_amplitude']*(a-a.mean())/a.std()

@lru_cache(1)
def lattice():
    """One copy of each undirected edge, in row/column order."""
    ids=np.arange(128000,dtype='i4').reshape(80,40,40)
    offsets=np.array(list(np.ndindex(3,3,3)))-1
    arcs=[]
    for d in offsets[14:]:
        src=ids[tuple(slice(max(-k,0),n-max(k,0)) for n,k in zip(ids.shape,d))].ravel()
        dst=src+d @ np.array([1600,40,1],dtype='i4')
        arcs.append((src,dst,np.full(len(src),np.linalg.norm(d*[25.,25.,10.]))))
    a,b,l=[np.concatenate(t) for t in zip(*arcs)]
    idx=np.lexsort((b,a))
    return a[idx],b[idx].astype('i4'),l[idx]*.5,np.r_[0,np.bincount(a,minlength=ids.size).cumsum()].astype('i4')
def generate_paths(g,base,noise,tree):
    cost=np.maximum(base+noise,old.P['floor'])
    targets=g['ends']
    if not tree:
        lines=[]
        for a,env in zip(targets[:2],g['envelopes']):
            solver=MCP_Geometric(cost+env,fully_connected=True,sampling=tuple(g['step']))
            solver.find_costs([targets[2]],ends=[a])
            lines.append(np.asarray(solver.traceback(a)[::-1]))
        return lines
    c=(cost+(g['envelopes'][0]+g['envelopes'][1])*.5).ravel()
    i,j,w,p=lattice()
    m=csr_matrix(((c[i]+c[j])*w,j,p),shape=(len(c),len(c)))
    t=minimum_spanning_tree(m)
    assert t.nnz==len(c)-1
    u,v,o=np.ravel_multi_index(np.array(targets).T,cost.shape)
    _,parent=breadth_first_order(t,o,directed=False)
    paths=[]
    for node in (u,v):
        route=[node]
        while route[-1]!=o:
            x=parent[route[-1]]
            assert x>=0
            route.append(x)
        paths.append(np.array(np.unravel_index(route,cost.shape)).T)
    return paths

def screen(paths,low,g):
    edges=np.unique(np.sort(np.vstack([np.column_stack((np.ravel_multi_index(p[:-1].T,low.shape),
                                np.ravel_multi_index(p[1:].T,low.shape))) for p in paths]),axis=1),axis=0)
    lengths=np.linalg.norm(np.diff(np.stack(np.unravel_index(edges,low.shape),axis=2),axis=1)[:,0]*g['step'],axis=1)
    fraction=np.average(low.ravel()[edges].mean(axis=1),weights=lengths)
    vertical=False
    for k,p in enumerate(paths):
        assert tuple(p[0])==g['ends'][k] and tuple(p[-1])==g['ends'][2]
        assert np.all(abs(np.diff(p,axis=0)).max(axis=1)==1)
        z=np.diff(p[:,2])
        if z[z>0].sum()/abs(z).sum()>.25 or np.count_nonzero(np.diff(np.sign(z[z!=0])))>6:vertical=True
    degree=np.unique(edges,return_counts=True)[1]
    loops=len(edges)-len(degree)+1
    bad=[]
    if loops>3 or (degree>=3).sum()>8:bad.append('topology')
    if fraction>.30:bad.append('lithology')
    if vertical:bad.append('vertical')
    return int(not bad),'|'.join(bad)

def models(c,r,n,alloc=False):
    with np.load(D/(f'{c}_{r}_{n}'+('_allocation' if alloc else '')+'.npz')) as d:
        data={k:d[k] for k in d.files}
    for key,val in observations(c,r).items():np.testing.assert_allclose(data[key],val,atol=1e-9,rtol=0)
    return data
def run_group(job):
    batch,c,r,n=job
    t0=time.perf_counter()
    g=grid(c,False)
    out=HOME/f'data/paths/{batch}_{c}_{r}_{n}.jsonl.gz'
    data=models(c,r,n,batch=='allocation')
    if batch=='allocation':
        with (HOME/'evidence/s3_assignment.csv').open(encoding='utf-8-sig') as f:
            sched=sorted(set(('G2',int(x['member']),int(x['slot'])) for x in csv.DictReader(f) if int(x['rep'])==r))
    else:
        tags=['G1','G2']
        if batch=='exchange':
            tags=['G0','G2-I']+(['U1H2','U2H1'] if c=='V2' else [])
            maps=generate(data['x'],data['y'],data['obs'][:,:2],data['obs'][:,3],data['seed'])
        sched=[(k,0 if k in ('G1','G0') else j//4+1,j) for k in tags for j in range(32)]
    seed=seeds(c,r)[2]
    fields=[field(seed+j) for j in range(32)]
    lines=[]
    last=None
    for tag,m,j in sched:
        if (tag,m)!=last:
            if tag=='G0':u,h=g['top'],g['h']
            else:
                u,h,_=fitted(data,n,m)
                if tag=='G2-I':h=maps['base'][m-1]
                if tag=='U1H2':u=data['m0']
                if tag=='U2H1':h=fitted(data,n,0)[1]
            base,low=build(c,g,u,h)
            last=tag,m
        paths=generate_paths(g,base,fields[j],batch=='tree')
        accepted,reason=screen(paths,low,g)
        obj=dict(case=c,rep=r,n=n,scheme=tag,slot=j,member=m,seed=seed+j,field=hashlib.sha256(fields[j].tobytes()).hexdigest(),accepted=accepted,reason=reason,paths=[p.tolist() for p in paths])
        lines.append(json.dumps(obj,separators=(',',':')))
    out.write_bytes(gzip.compress(('\n'.join(lines)+'\n').encode(),compresslevel=5,mtime=0))
    return (batch,c,r,n,len(lines),round(time.perf_counter()-t0,2))
def check():
    test={}
    with gzip.open(HOME/'data/paths/primary.jsonl.gz') as f:
        for row in map(json.loads,f):
            if row['n'] in (6,12) and row['rep']==1 and row['slot']==17 and row['scheme'] in ('G1','G2'):
                c,i,n,m=row['case'],row['rep'],row['n'],row['member']
                g=grid(c,False)
                u,h,_=fitted(models(c,i,n),n,m)
                base,low=build(c,g,u,h)
                noise=field(seeds(c,i)[2]+17)
                assert hashlib.sha256(noise.tobytes()).hexdigest()==row['field'],c
                paths=generate_paths(g,base,noise,False)
                assert [p.tolist() for p in paths]==row['paths'],(c,n,m)
                assert screen(paths,low,g)[0]==row['accepted']
                test[c,n,m]=1
    assert len(test)==12
    print('Matched 12 controls in paths, noise and screening')
if __name__=='__main__':
    from multiprocessing import freeze_support
    freeze_support()
    if sys.argv[1]=='check':check()
    else:
        start=time.perf_counter()
        work=[(batch,*q) for batch in sys.argv[1].split(',') for q in jobs(batch)]
        with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as pool:
            for res in pool.map(run_group,work):
                print(*res,'elapsed',round(time.perf_counter()-start,1),flush=True)
