"""Verify H stoichiometry, balance, references and source lines against read_jess.py's cache."""
import csv,json,gzip,sqlite3,sys
from pathlib import Path
p=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(Path(sys.argv[2])/'scripts'))
import extract_jess as e
with gzip.open(Path(sys.argv[1])/'parsed.json.gz','rt') as f:rx,raw,ref,e.sp,_=json.load(f)
q=sqlite3.connect(p/'stability.sqlite').execute
uids={f'JESS:{n}:{i}':(pdf,page,line) for n,i,pdf,page,_,_,_,_,_,line,_ in raw}
used=set();bad=set()
for uid,eq,pdf,page,line,r in q('select uid,equation,pdf,page,source_line,ref_id from Protonation'):
    assert uids[uid]==(pdf,page,line) and eq==rx[uid.split(':')[1]].split(' Note')[0]
    if not e.balanced(*map(e.side,eq.split(' = '))):bad.add(eq)
    if r:used.add(r)
print('Balance exceptions:',len(bad),list(bad)[:5],'missing refs',len(used-ref.keys()))
assert not bad
with open(p/'scripts/proton_refs.csv','w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(['ref_id','code','pdf','page','citation'])
    for r in sorted(used & ref.keys(),key=int):w.writerow([r,*ref[r][:3],ref[r][3].strip()])
