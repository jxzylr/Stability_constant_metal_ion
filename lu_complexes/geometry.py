from pathlib import Path
import numpy as np

def directions(n):
    k=np.arange(n)
    z=1-2*(k+.5)/n
    phi=k*np.pi*(3-np.sqrt(5))
    return np.column_stack((np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z))

def hydrate(elements,coords,n):
    elements=list(elements)
    xyz=list(coords)
    candidates=directions(300)*2.38
    for _ in range(n):
        distances=np.linalg.norm(candidates[:,None]-np.array(xyz)[None,1:],axis=2)
        index=np.argmax(distances.min(axis=1))
        o=candidates[index]
        if min(distances[index])<2.05: break
        u=o/np.linalg.norm(o)
        v=np.cross(u,[0,0,1]);v/=np.linalg.norm(v)
        xyz.extend([o,o+.59*u+.759*v,o+.59*u-.759*v])
        elements.extend(['O','H','H'])
    return elements,np.array(xyz)

def write(path,e,x,comment):
    Path(path).write_text(f'{len(e)}\n{comment}\n'+''.join(f'{s} {a:.8f} {b:.8f} {c:.8f}\n' for s,(a,b,c) in zip(e,x)))

def frames(path):
    with open(path) as f:
        for n in f:
            if not n.strip(): continue
            comment=next(f).strip()
            atoms=[next(f).split() for _ in range(int(n))]
            yield [a[0] for a in atoms],np.array([a[1:4] for a in atoms],float),comment
