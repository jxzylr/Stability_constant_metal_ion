"""Read-only checks of source lineage, exports and the pair comparison view."""
import csv,sqlite3,sys,json,hashlib
from pathlib import Path
from collections import Counter
from decimal import Decimal as D
p=Path(__file__).resolve().parents[1]
db=sqlite3.connect((p/'stability.sqlite').as_uri()+'?mode=ro',uri=True)
q=db.execute
repo=Path(sys.argv[1] if len(sys.argv)>1 else p.parent)
j=Path(sys.argv[2] if len(sys.argv)>2 else repo/'JESS'/'results')
def read(f):
    with open(f,encoding='utf-8-sig',newline='') as stream:yield from csv.DictReader(stream)
def n(sql):return q(sql).fetchone()[0]
assert n('pragma integrity_check')=='ok' and not list(q('pragma foreign_key_check'))
for name,digest in json.loads((p/'inputs.json').read_text()).items():
    folder,file=name.split('/',1)
    f=(j if folder==j.name else repo/'datasets'/folder)/file
    assert hashlib.sha256(f.read_bytes()).hexdigest()==digest
C={u:(lig,m,label,v,t,i,unit,med,ids) for u,lig,m,label,v,t,i,unit,med,ids in q(
    'select uid,ligand_id,metal_id,constant_label,reported_logk,temperature_C,ionic_strength,unit,electrolyte,source_uids from Constants')}
orig={}
for r in read(j/'combined_unique_values.csv'):
    u=r['uid']
    assert C[u]==tuple(r[x] for x in 'ligand_key metal_ion constant_label logk temperature_C ionic_strength unit electrolyte source_uids'.split())
    assert len(r['source_uids'].split('|'))==int(r['count'])
    for k in r['source_uids'].split('|'):
        assert k not in orig
        orig[k]=u
assert len(C)==135171 and len(orig)==151627
assert orig==dict(q('select source_uid,uid from Evidence'))
for table in ['Raw_JESS','Raw_NIST','Raw_SC']:
    assert n(f'select count(*) from {table} x left join Evidence e using(source_uid) where e.uid is null')==0
assert sum(n('select count(*) from '+table) for table in ['Raw_JESS','Raw_NIST','Raw_SC'])==len(orig)
for name in ['02_by_ligand','04_by_metal']:
    ids=set()
    for r in read(p/(name+'.csv')):
        assert r['uid'] not in ids and C[r['uid']]==tuple(r[x] for x in 'ligand_id metal_id constant_label logK temperature_C ionic_strength unit electrolyte source_uids'.split())
        ids.add(r['uid'])
    assert ids==C.keys()
for name,table in [('01_ligands','Ligands'),('03_metals','Metals'),('05_pairs','PairIndex'),('06_protonation','Protonation'),('07_sources','Evidence'),('08_references','Bibliography'),('09_NIST_pair_refs','NIST_PairRefs')]:
    assert sum(1 for r in read(p/(name+'.csv')))==n('select count(*) from '+table)
assert n('select count(*) from Protonation join Evidence on Protonation.uid=Evidence.source_uid')==0
assert n('select count(*) from Protonation where h_after<=h_before or weight not between 1 and 9 or cast(ionic_strength as real) not between 0 and 1')==0
counts=Counter()
for r in read(p/'11_comparison_index.csv'):
    assert int(r['K1'])+int(r['beyond_K1'])==int(r['comparisons'])
    counts['metal_pairs']+=1;counts['comparison_rows']+=int(r['comparisons']);counts['non_K1_comparison_rows']+=int(r['beyond_K1'])
assert counts['comparison_rows']==n('select count(*) from Comparison where metal_A<metal_B')
for a,b in [('Lu3+','Yb3+'),('Cu2+','Ni2+'),('Ni2+','Zn2+')]:
    expected=set(q('select uid_A,uid_B from Comparison where metal_A=? and metal_B=?',(a,b)))
    for r in read(p/(a+'_'+b+'.csv')):
        expected.remove((r['uid_A'],r['uid_B']))
        assert abs(D(r['log_A'])-D(r['log_B'])-D(r['delta_A_minus_B']))<D('1e-9')
        x,y=C[r['uid_A']],C[r['uid_B']]
        assert x[0]==y[0] and x[1]==a and y[1]==b and x[2]==y[2] and D(x[4])==D(y[4]) and D(x[5])==D(y[5])
        assert ('mol/kg' in x[6])==('mol/kg' in y[6])
        assert (x[7]==y[7] and x[7] not in ('','none')) or (D(x[5])==0 and {x[7],y[7]}<={'','none','Inf. Dilution'})
    assert not expected
report=dict(result='PASS',sources=len(orig),constants=len(C),K1=n("select count(*) from Constants where constant_label='K1'"),
        metals=n('select count(*) from Metals'),elements=n('select count(distinct element) from Metals'),
        ligands=n('select count(*) from Ligands'),metal_ligand_pairs=n('select count(*) from PairIndex'),
        reactions_by_family=dict(q('select family,count(*) from Constants group by family')),
        protonation=n('select count(*) from Protonation'),protonation_ligands=n('select count(distinct ligand_id) from Protonation'),
        protonation_no_ref=n("select count(*) from Protonation where ref_id=''"),
        protonation_ref_not_linked=n("select count(*) from Protonation where ref_id!='' and 'JESS:'||ref_id not in (select ref_key from Bibliography)"),**counts)
(p/'validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print(report)
