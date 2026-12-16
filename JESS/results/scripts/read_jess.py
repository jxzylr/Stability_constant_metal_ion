"""Read the JESS v8.9 PDF tables, preserving original lines and physical page numbers."""
from collections import Counter,defaultdict
from pathlib import Path
import re,hashlib,subprocess,json,sys,zipfile
from concurrent.futures import ThreadPoolExecutor
import gzip

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
TXT=root/'txt'
PDF=root/'pdf'
def init(zipname):
    TXT.mkdir(exist_ok=True,parents=True)
    PDF.mkdir(exist_ok=True)
    hashes=json.loads((Path(__file__).parent/'sha256.json').read_text())
    with zipfile.ZipFile(zipname) as z:
        for name,h in hashes.items():
            b=z.read(name)
            assert hashlib.sha256(b).hexdigest()==h
            (PDF/name).write_bytes(b)
    def render(name):
        subprocess.run(['pdftotext','-layout',str(PDF/name),str(TXT/(name+'.txt'))],check=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(render,hashes))
if len(sys.argv)>2:init(sys.argv[2])
assert len(list(TXT.glob('*.PDF.txt')))==259
def body(f):
    for p,pg in enumerate(f.read_text().split('\f'),1):
        for line in pg.splitlines():
            t=' '.join(line.split())
            if t and t!='mass' and not t.startswith(('JESS Thermodynamic Database','doi: 10.5281','– Page ','24-Jan-23','Chemical species in reactions','Charge CAS Count')):
                yield p,t

rx={};data={};ref={};specs={};cnt=Counter();err=defaultdict(list)
value=re.compile(r'(\d+) (.*?)lgK:([^ ]+) (\d) (\w+)(?: (\d+))?$')
srow=re.compile(r'(-?\d+) (\S+) (\d+) (\S+) ([.\d]+)$')
for f in sorted(TXT.glob('*.PDF.txt')):
    src=f.stem
    if src.endswith('S.PDF'):
        parts=[]
        for p,s in body(f):
            m=srow.fullmatch(s)
            if not m:
                parts.append((p,s))
                continue
            if not parts:err['spec'].append((src,p,s));continue
            q,key=parts[0]
            names=' '.join(t for _,t in parts[1:])
            charge,cas,count,formula,mass=m.groups()
            obj=(charge,cas,formula,mass,names,src,q,p)
            old=specs.get(key)
            if old and old[:4]!=obj[:4]:err['conflict_s'].append((key,old,obj))
            if not old or len(names)>len(old[4]):specs[key]=obj
            parts=[]
        continue
    mode='start'; rid=None; refid=None;note=None
    for p,s in body(f):
        if s=='Data Assessment':mode='after';note=None
        if s.startswith('Reference No.'):
            m=re.match(r'Reference No\.: *(\d+)(.*)',s)
            if not m:err['ref'].append(s);continue
            refid=int(m[1]);ref.setdefault(refid,[m[2],src,p,'']);mode='ref';continue
        if mode=='ref':
            if ref[refid][1]==src:ref[refid][3]+=' '+s
            continue
        if s.startswith('Reaction No.'):
            rid=int(s.split()[-1]);eq=[];mode='rx';note=None;cnt['rx']+=1;continue
        if mode=='rx':
            if 'I-Str' in s:
                equation=' '.join(eq)
                if rx.setdefault(rid,equation).split(' Note')[0].replace(' ','')!=equation.split(' Note')[0].replace(' ',''):err['conflict_rx'].append((rid,equation,rx[rid]))
                if ' = ' not in equation:err['eq'].append((src,p,rid,equation))
                mode='data'
            else:eq.append(s)
            continue
        if mode!='data':continue
        if s.startswith('Note'):
            m=re.match(r'Note \((\d+)\): *(.*)',s)
            if m:
                note=(rid,int(m[1]))
                if note in data and data[note][0]==src:data[note][-1]=m[2]
            else:note=None
            continue
        if re.match(r'^\d+ ',s):note=None
        elif note in data and data[note][0]==src:data[note][-1]+=' '+s
        if 'lgK:' not in s:continue
        cnt['lgK']+=1
        m=value.fullmatch(s)
        if not m:err['bad'].append((src,p,rid,s));continue
        n,left,v,w,t,r=m.groups();key=(rid,int(n))
        row=[src,p,left.strip(),v,int(w),t,r or '',s,'']
        if key in data and data[key][7]!=s:
            err['conflict_d'].append((key,data[key][7],s))
        data.setdefault(key,row)
print(cnt,len(rx),len(data),len(ref),len(specs),sum(' ' in k for k in specs),flush=True)
for k,v in err.items():print(k,len(v),v[:3])
print('missing refs',Counter(r[6] for r in data.values() if r[6] and int(r[6]) not in ref).most_common(8))
print('bad eq',len(set(r for r,i in data if r not in rx)))
assert not err, err.keys()
assert (len(rx),len(data),cnt['lgK'])==(81597,231755,435814)
with gzip.open(root/'parsed.json.gz','wt',compresslevel=2) as f:
    json.dump((rx,[[a,b,*row] for (a,b),row in data.items()],ref,specs,cnt),f)
