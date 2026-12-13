"""Rebuild paired scores and plots locally. Reads no external project or network services."""
from pathlib import Path
import argparse, os, subprocess, sys
H=Path(__file__).absolute().parent
BATCHES="initial,fresh,tree,exchange,allocation"
def run(script,*args,python=sys.executable):
    print("Running",script,*args,flush=True)
    subprocess.run([str(python),"-B","-u",str(H/script),*map(str,args)],check=True,cwd=H)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--synthetic',action='store_true',help='recompute the synthetic benchmarks (default)')
    p.add_argument('--reroute',action='store_true',help='regenerate all synthetic path caches')
    p.add_argument('--refit',metavar='GEMPY_PYTHON',help='regenerate upper surfaces before rerouting, using the specified interpreter')
    p.add_argument('--jobs',type=int,default=4)
    args=p.parse_args()
    if args.jobs<1:p.error('Use a positive integer for --jobs.')
    if not __debug__:raise RuntimeError('Disable Python optimization to retain verification checks.')
    for d in ('data/paths','results/tables','source/figures','tmp/mpl','tmp/numba'):
        (H/d).mkdir(exist_ok=True,parents=True)
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
                      PYTHONHASHSEED='0',PYTHONUTF8='1',MPLCONFIGDIR=str(H/'tmp/mpl'),NUMBA_CACHE_DIR=str(H/'tmp/numba'))
    if args.refit:
        exe=Path(args.refit).absolute()
        if not exe.is_file():p.error('Supply a valid Python executable with GemPy installed.')
        for name in ['initial','fresh','allocation']:run('src/fit.py',name,args.jobs,python=exe)
    run('src/route.py','check')
    if args.reroute or args.refit:run('src/route.py',BATCHES,args.jobs)
    run('src/evaluate.py',BATCHES,args.jobs)
    for f in ['src/analysis.py','scripts/charts.py','scripts/tables.py']:run(f,'--synthetic')
    print('Complete. See results/tables and source/figures.')
if __name__=='__main__':main()
