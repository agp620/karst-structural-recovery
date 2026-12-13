"""Optional, standalone component timing. Use one fresh Python process for each argument."""
import os,sys,json,time,tempfile,gzip,platform
from pathlib import Path
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[var]='1'
H=Path(__file__).absolute().parents[1]
sys.path.insert(0,str(H/'src'))
import numpy as np
from inputs import observations,seeds
def peak():
    if os.name=='nt':
        import ctypes as ct
        class Counters(ct.Structure):
            _fields_=[('size',ct.c_uint32),('faults',ct.c_uint32)]+[(name,ct.c_size_t) for name in
                         ('peak','current','pool1','pool2','pool3','pool4','pages','peak_pages')]
        record=Counters()
        record.size=ct.sizeof(record)
        me=ct.windll.kernel32.GetCurrentProcess
        me.restype=ct.c_void_p
        if not ct.windll.psapi.GetProcessMemoryInfo(ct.c_void_p(me()),ct.byref(record),record.size):raise OSError('No process memory counters')
        return record.peak/2**20
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(2**20 if sys.platform=='darwin' else 1024)
def run(mode):
    assert mode in ['fit','a1','tree']
    times=[]
    c,i,n='V2',1,12
    if mode=='fit':
        from implicit import fit
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            np.savez(folder/'V2_1.npz',**observations(c,i))
            with np.load(H/'data/geology/V2_1_12.npz') as z:
                for m in [0]+list(range(9)):
                    t=time.perf_counter()
                    fit((folder,c,i,n,m))
                    times.append(time.perf_counter()-t)
                    v=np.load(folder/f'V2_1_12_{m}.npy')
                    np.testing.assert_allclose(v,z[f'm{m}'],rtol=0,atol=1e-6)
    else:
        from route import grid,models,fitted,build,field,generate_paths
        is_tree=mode=='tree'
        g=grid(c,False)
        data=models(c,i,n)
        top,h,_=fitted(data,n,0)
        base,_=build(c,g,top,h)
        tag='tree' if is_tree else 'initial'
        with gzip.open(H/f'data/paths/{tag}_V2_1_12.jsonl.gz') as f:
            refs={r['slot']:r['paths'] for r in map(json.loads,f) if r['scheme']=='G1'}
        for slot in [0]+list(range(32)):
            random=field(seeds(c,i)[2]+slot)
            t=time.perf_counter()
            p=generate_paths(g,base,random,is_tree)
            times.append(time.perf_counter()-t)
            assert [l.tolist() for l in p]==refs[slot]
    x=np.array(times[1:])*1000
    out=dict(component=mode,case='V2 O2',group=1,python=platform.python_version(),os=platform.system(),
        machine=platform.machine(),n=len(x),warmup_ms=1000*times[0],median_ms=float(np.median(x)),
        q1_ms=float(np.quantile(x,.25)),q3_ms=float(np.quantile(x,.75)),peak_MiB=peak(),timed_ms=x.tolist())
    print({k:v for k,v in out.items() if k!='timed_ms'})
    p=H/'results/profiling'
    p.mkdir(exist_ok=True,parents=True)
    (p/(mode+'.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run(sys.argv[1])
