"""One row per remaining identity pair. Priority is a work order, not a probability."""
from identity import *
db=sqlite3.connect((ROOT/'stability.sqlite').as_uri()+'?mode=ro',uri=True)
db.row_factory=sqlite3.Row
q=db.execute
L=get(db,'Ligands','ligand_id')
count={k:n for k,n in q('select ligand_id,count(*) from Constants group by 1')}
targets={k:n for k,n in q("select ligand_id,count(*) from Constants where metal_id in ('Lu3+','Yb3+') group by 1")}
out=defaultdict(list)
for r in q('select * from ReviewQueue'):
    a,b=sorted((r['canonical_a'],r['canonical_b']))
    assert a!=b
    out[a,b].append(r)
def combine(g,f):return ' | '.join(sorted(set(r[f] for r in g)))
data=[]
for (a,b),g in out.items():
    signals=set(s for r in g for s in r['signals'].split(' | '))
    rank='A' if 'cas' in signals or 'prior_CAS_conflict' in signals or 'prior_ambiguous' in signals else 'B' if 'name' in signals else 'C'
    data.append(dict(priority=rank,ligand_a=a,name_a=L[a]['name'],ligand_b=b,name_b=L[b]['name'],
      reasons=combine(g,'basis'),parent_CAS_a=L[a]['sc_cas'] or L[a]['parent_cas'],
      parent_CAS_b=L[b]['sc_cas'] or L[b]['parent_cas'],n_values_a=count[a],n_values_b=count[b],
      Lu_Yb_rows=targets.get(a,0)+targets.get(b,0),original_pairs=len(g),signals=' | '.join(sorted(signals))))
data.sort(key=lambda x:(x['priority'],-x['Lu_Yb_rows'],-(x['n_values_a']+x['n_values_b']),x['ligand_a'],x['ligand_b']))
with open(ROOT/'20_review_by_identity.csv','w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=data[0],lineterminator='\n')
    w.writeheader();w.writerows(data)
stats=json.loads((ROOT/'validation.json').read_text())
assert len(data)==stats['held_canonical_pairs'] and sum(x['original_pairs'] for x in data)==stats['held_pairs']
print(Counter(x['priority'] for x in data))
