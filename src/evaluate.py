"""Score complete paired networks and disjoint allocation subsets, never pool paths for inference."""
from common import *
from geometry import as_reference,distance_stats,unique_edges
from topology import topology,events
from inputs import jobs,seeds
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import sys,time
P=HOME/'data/paths'
E=HOME/'evidence'
R=HOME/'results/tables'
VOL=(10,20,50,100)
def read(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def save(name,rows):
    with (R/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)
@lru_cache(None)
def reference(case):
    t=truth(case)
    ref=as_reference(t)
    xyz=(np.indices((80,40,40)).reshape(3,-1).T+.5)*CELL
    far=lambda x:np.all(((x[:,None]-ref['ends'])**2).sum(axis=2)>=100**2,axis=1)
    mask=far(xyz)
    weights=np.zeros((3,len(mask)))
    for j,curve in enumerate(ref['lines']):
        for a,b in zip(curve,curve[1:]):
            d=np.linalg.norm(b-a)
            m=int(np.ceil(d/2.5))
            mid=a+(np.arange(m)[:,None]+.5)*(b-a)/m
            ix=np.ravel_multi_index(np.floor(mid/CELL).astype(int).T,(80,40,40))
            ok=mask[ix]&far(mid)
            near=np.linalg.norm(mid-t['upper_crossing'],axis=1)<=60
            np.add.at(weights,(np.where(near[ok],0,1 if j<2 else 2),ix[ok]),d/m)
    return ref,mask,weights
def score(r,ref,mask):
    lines=[(np.asarray(p)+.5)*CELL for p in r['paths']]
    edges=unique_edges(lines)
    top=topology(edges,ref)
    geom=distance_stats(edges,ref)
    ev=events(lines,ref)
    idx=np.unique(np.ravel_multi_index(np.vstack(r['paths']).T,(80,40,40)))
    rec=dict(method=r['scheme'],member=r['member'],slot=r['slot'],seed=r['seed'],accepted=r['accepted'],**geom,**ev,**top)
    return rec,idx[mask[idx]]
def summary(block,mask,ws,detailed=True):
    ix,hits=np.unique(np.concatenate([x[1] for x in block]),return_counts=True)
    W=ws.sum(axis=0)
    freq=np.bincount(hits)
    q=dict(attempts=len(block),passed=sum(r['accepted'] for r,i in block),union_pct=100*len(ix)/mask.sum(),full_pct=100*W[ix].sum()/W.sum())
    selection=None
    for v in VOL if detailed else (20,):
        k=round(mask.sum()*v/10000)
        ranks=np.cumsum(freq[::-1])[::-1]-freq
        share=np.clip((k-ranks[hits])/freq[hits],0,1)
        q['coverage_'+str(v)]=100*(W[ix]@share)/W.sum()
        if v==20 and detailed:
            a=np.zeros(len(mask));a[ix]=share
            selection=(ix,a)
    for k in ['hit30','hit60','hit90','hit120','topology_located','topology_exact','loop_count_match','north','both','strict','deep_recovered','common_edge']:
        if k in block[0][0]:q[k+'_pct']=100*sum(int(x[k]) for x,i in block)/len(block)
    for k in ['precision60_pct','symmetric_p90_m','branch_hit60']:
        q['mean_'+k]=np.mean([x[k] for x,i in block])
    if detailed:
        q['integral_pct']=np.trapezoid([q['coverage_'+str(k)] for k in VOL],x=VOL)/90
    return q,selection

@lru_cache(None)
def schedule():
    data=defaultdict(list)
    for r in read(E/'s3_assignment.csv'):
        data[int(r['rep']),int(r['subset']),int(r['offset']),int(r['members'])].append((int(r['member']),int(r['slot']),int(r['in_C'])))
    return data
def assess(job):
    batch,c,i,n=job
    ref,mask,ws=reference(c)
    info=dict(batch=batch,case=c,layout='O1' if n==6 else 'O2',rep=i)
    groups=[];net=[];comp=[]
    def load(b):
        with gzip.open(P/f'{b}_{c}_{i}_{n}.jsonl.gz') as f:return list(map(json.loads,f))
    store=defaultdict(dict)
    samples=load(batch)
    if batch=='allocation':samples.extend(x for x in load('initial') if x['scheme']=='G1')
    for r in samples:
        assert r['seed']==seeds(c,i)[2]+r['slot']
        x,occ=score(r,ref,mask)
        net.append(dict(info,**x))
        k=r['member'] if batch=='allocation' else r['scheme']
        store[k][r['slot']]=x,occ
    if batch=='allocation':
        for (rep,subset,offset,m),keys in schedule().items():
            if rep!=i:continue
            for kind in 'BC':
                b=[store[key][slot] for key,slot,use in keys if use or kind=='B']
                assert len(b)==(32 if kind=='B' else 4*m)
                q,_=summary(b,mask,ws,False)
                groups.append(dict(info,method=kind+str(m.bit_length()),scope='all',subset=subset,offset=offset,**q))
    else:
        slots=set(range(32))
        for k in store:assert set(store[k])==slots
        joint=sorted(j for j in slots if all(store[k][j][0]['accepted'] for k in store))
        for scope in (['all'] if batch=='exchange' else ['all','joint','own']):
            selections={}
            for k,records in store.items():
                ids=sorted(slots) if scope=='all' else joint if scope=='joint' else sorted(j for j in slots if records[j][0]['accepted'])
                if not ids:continue
                q,sel=summary([records[j] for j in ids],mask,ws)
                selections[k]=sel
                if ref['truth']['branches']:q['branch_recall60_pct']=100*q['mean_branch_hit60']/len(ref['truth']['branches'])
                groups.append(dict(info,method=k,scope=scope,**q))
            if scope=='all' and batch!='exchange':
                (ix,a),(iy,b)=selections['G1'],selections['G2']
                mul=(b-a)*ws
                total=mul.sum()
                shared=mul[:,np.intersect1d(ix,iy)].sum()
                comp.append(dict(info,total=total,shared=shared,net_unique=total-shared,near=mul[0].sum(),upstream=mul[1].sum(),other=mul[2].sum()))
    return groups,net,comp
def compare():
    """Check every archived primary path, its noise digest and screen."""
    archive={}
    with gzip.open(P/'primary.jsonl.gz') as f:
        for r in map(json.loads,f):
            if r['scheme'] in ('G1','G2'):archive[r['case'],r['rep'],r['n'],r['scheme'],r['slot']]=r
    assert len(archive)==4608
    for c,i,n in jobs('initial'):
        with gzip.open(P/f'initial_{c}_{i}_{n}.jsonl.gz') as f:
            for x in map(json.loads,f):
                y=archive.pop((c,i,n,x['scheme'],x['slot']))
                assert all(x[k]==y[k] for k in ('paths','field','accepted','seed','member')),(c,i,n,x['slot'])
    assert not archive
if __name__=='__main__':
    batches=sys.argv[1].split(',')
    if 'initial' in batches:compare()
    with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as pool:
        for b in batches:
            t=time.perf_counter()
            q=list(pool.map(assess,[(b,*j) for j in jobs(b)]))
            for name,vals in zip(('groups','networks','partition'),zip(*q)):
                rows=[x for block in vals for x in block]
                if rows:save(b+'_'+name,rows)
            print(b,'networks',sum(len(z[1]) for z in q),'seconds',round(time.perf_counter()-t,1),flush=True)
