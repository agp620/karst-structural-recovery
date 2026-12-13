"""Regenerate upper surfaces with GemPy. Per-job workspaces prevent cross-talk."""
from inputs import *
import sys,tempfile,time
from concurrent.futures import ProcessPoolExecutor
def fit_group(job):
    c,i,n,alloc=job
    from implicit import fit
    r=observations(c,i)
    name=f'{c}_{i}_{n}'+('_allocation' if alloc else '')
    with tempfile.TemporaryDirectory() as tmp:
        f=Path(tmp)
        np.savez(f/f'{c}_{i}.npz',**r)
        for k in (range(9,49) if alloc else range(9)):
            fit((f,c,i,n,k))
            r['m'+str(k)]=np.load(f/f'{c}_{i}_{n}_{k}.npy')
    np.savez_compressed(D/(name+'.npz'),**r)
    return name
if __name__=='__main__':
    batch=sys.argv[1]
    start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as pool:
        for name in pool.map(fit_group,[(*q,batch=='allocation') for q in jobs(batch)]):
            print(name,round(time.perf_counter()-start,1),flush=True)
