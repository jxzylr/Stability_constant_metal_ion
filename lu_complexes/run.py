"""Run or resume CREST searches and prune explicit water after conformer generation."""
import argparse,os,csv,json,subprocess,tempfile,shutil,fcntl,re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from geometry import write,frames

ROOT=Path(__file__).resolve().parent
XTB=os.environ.get('XTB_BIN',shutil.which('xtb') or '/workspace/lu-tools/xtb-dist/bin/xtb')
CREST=os.environ.get('CREST_BIN',shutil.which('crest') or '/workspace/lu-tools/crest/crest')
env=os.environ|dict(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_STACKSIZE='256M')
def command(cwd,args,log,marker):
    with (cwd/log).open('w') as f:
        p=subprocess.run(args,cwd=cwd,stdout=f,stderr=subprocess.STDOUT,env=env)
    text=(cwd/log).read_text(errors='replace')
    if p.returncode or marker.lower() not in text.lower():raise ValueError('failed '+log+': '+text[-350:])
    return text

def optimize(cwd,e,x,q):
    write(cwd/'in.xyz',e,x,'GFN2-xTB ALPB water')
    log=command(cwd,[XTB,'in.xyz','--gfn','2','--alpb','water','--chrg',str(q),'--uhf','0','--opt','tight'],'xtb.log','GEOMETRY OPTIMIZATION CONVERGED')
    symbols,coords,_=next(frames(cwd/'xtbopt.xyz'))
    if symbols!=e:raise ValueError('atom order changed')
    energy=float(re.findall(r'TOTAL ENERGY\s+([-\d.]+)\s+Eh',log)[-1])
    return coords,energy

def owners(e,x):
    heavy=np.array([i for i,s in enumerate(e) if s not in ('H','Lu')]); hyd=[i for i,s in enumerate(e) if s=='H']
    return heavy[np.linalg.norm(x[hyd,None]-x[heavy],axis=2).argmin(axis=1)]

def validate(e,x,end,model,seed):
    if not np.isfinite(x).all():raise ValueError('nonfinite geometry')
    if not np.array_equal(owners(e,x),owners(e,seed)):raise ValueError('H connectivity changed')
    for donors in model['donors']:
        if not any(np.linalg.norm(x[i]-x[0]) <= (3.25 if e[i] in ('S','Cl') else 3.0) for i in donors):
            raise ValueError('ligand detached')
    for o in range(end,len(e),3):
        if e[o:o+3]!=['O','H','H'] or max(np.linalg.norm(x[o+1:o+3]-x[o],axis=1))>1.22:raise ValueError('water identity changed')

def run(job):
    p=ROOT/'jobs'/job; model=json.loads((p/'model.json').read_text());end=model['ligand_end'];q=model['charge']
    lock=(p/'run.lock').open('a')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:return
    if (p/'summary.json').exists():return
    try:
        e0,x0,_=next(frames(p/'seed.xyz'))
        log=p/'crest.log'
        done=log.exists() and 'terminated normally' in log.read_text(errors='replace').lower() and (p/'crest_conformers.xyz').exists()
        if not done:
            with tempfile.TemporaryDirectory(prefix='lu_crest_') as tmp:
                work=Path(tmp)
                x,_=optimize(work,e0,x0,q)
                validate(e0,x,end,model,x0)
                write(work/'input.xyz',e0,x,'preoptimized hydrated complex')
                try:
                    command(work,[CREST,'input.xyz','--gfn2','--alpb','water','--chrg',str(q),'--uhf','0','--quick','-T','1'],'crest.log','terminated normally')
                finally:
                    if (work/'crest.log').exists():shutil.copyfile(work/'crest.log',log)
                shutil.copyfile(work/'crest_conformers.xyz',p/'crest_conformers.xyz')
        result=[];best={}
        for i,(e,x,comment) in enumerate(frames(p/'crest_conformers.xyz'),1):
            try:
                if e!=e0:raise ValueError('unexpected CREST atom order')
                seed=x0.copy()
                validate(e,x,end,model,seed)
                with tempfile.TemporaryDirectory(prefix='lu_post_') as tmp:
                    while True:
                        keep=list(range(end))
                        for o in range(end,len(e),3):
                            if np.linalg.norm(x[o]-x[0])<=3.0:keep.extend(range(o,o+3))
                        e=[e[idx] for idx in keep];seed=seed[keep]
                        x,energy=optimize(Path(tmp),e,x[keep],q)
                        validate(e,x,end,model,seed)
                        if all(np.linalg.norm(x[o]-x[0])<=3.0 for o in range(end,len(e),3)):break
                n=(len(e)-end)//3
                if n not in best or energy<best[n]:
                    best[n]=energy;write(p/f'lowest_nwater_{n}.xyz',e,x,f'{energy:.12f} Eh; conformer {i}; charge {q}')
                result.append([i,'accepted',n,energy])
            except (ValueError,IndexError) as ex:result.append([i,str(ex),'',''])
        with (p/'ranking.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['crest_frame','status','nwater','energy_Eh']);w.writerows(result)
        (p/'summary.json').write_text(json.dumps(dict(frames=len(result),accepted=sum(r[1]=='accepted' for r in result),lowest_Eh_by_water_count=best),indent=2))
    except (ValueError,OSError,IndexError) as ex:(p/'failure.txt').write_text(str(ex))
    finally:lock.close()

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('jobs',nargs='*');ap.add_argument('--workers',type=int,default=3);args=ap.parse_args()
    jobs=args.jobs or [p.name for p in sorted((ROOT/'jobs').glob('*'),key=lambda p:(p/'seed.xyz').stat().st_size)]
    with ThreadPoolExecutor(max_workers=args.workers) as exe:list(exe.map(run,jobs))
