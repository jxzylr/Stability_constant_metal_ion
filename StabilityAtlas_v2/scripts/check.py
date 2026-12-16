"""Test source identity lineage and separation of inconsistent chemical species."""
from identity import *
p=ROOT
db=sqlite3.connect((p/'stability.sqlite').as_uri()+'?mode=ro',uri=True)
q=db.execute
def single(sql):return q(sql).fetchone()[0]
def rows(name):
    with open(p/(name+'.csv'),encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
assert single('pragma integrity_check')=='ok' and not list(q('pragma foreign_key_check'))
link=dict(q('select old_id,canonical_id from LigandMap'))
sources=dict(q('select source_id,canonical_id from SourceLigandMap'))
assert len(sources)==8635 and len(link)==7168 and set(link.values())==set(k for k, in q('select ligand_id from Ligands'))
for k,new in link.items():
    assert sources[k]==new and link[new]==new
assert not list(q("""select canonical_id from LigandMap where group_size>1 group by canonical_id
having count(distinct normalized_formula)>1 or min(normalized_formula)='' or count(distinct reference_form)>1 or count(*)!=max(group_size)"""))
assert not list(q("""select canonical_id from (select canonical_id,sc_cas c from LigandMap where sc_cas!=''
 union select canonical_id,jess_parent_cas c from LigandMap where jess_parent_cas!='') group by canonical_id having count(distinct c)>1"""))
for a,b in [('SC:56','SC:972'),('SC:119','SC:2333'),('SC:3504','SC:694'),('SC:1655','SC:923'),('SC:252','SC:3879'),
            ('SC:82','NIST:8641'),('SC:40','NIST:5917'),('SC:723','SC:755'),('SC:1742','SC:3992'),('JESS:Malic-2','SC:393')]:
    assert sources[a]!=sources[b],(a,b)
for a,b in [('SC:349','NIST:6342'),('JESS:EGTA-4','SC:349'),('SC:119','JESS:12BisCOOMeAmEthan-2'),
             ('SC:447','NIST:7285'),('SC:86','NIST:5761'),('SC:21','NIST:5802')]:
    assert sources[a]==sources[b],(a,b)
assert single("select count(*) from IdentityAudit where (verdict='归并')!=(canonical_a=canonical_b)")==0
base={r[0]:r[1:] for r in q('select uid,ligand_id,metal_id,constant_label,reported_logk,temperature_C,ionic_strength,unit,electrolyte,source_uids from V1_Constants')}
dest=dict(q('select old_uid,uid from ValueMap'))
assert set(dest)==set(base) and len(base)==135171
def signature(t):
    l,m,lab,v,temp,i,u,s,_=t
    if Decimal(i)==0 and s in ('','none','Inf. Dilution'):s='I=0'
    assert s and s!='none'
    return link[l],m,lab,Decimal(v),Decimal(temp),Decimal(i),'mol/kg' in u,s
expected={};control=defaultdict(set)
for uid,t in base.items():
    dst=dest[uid]
    assert link[t[0]]==link[base[dst][0]]
    if uid!=dst:assert signature(t)==signature(base[dst])
    for source in t[-1].split('|'):
        assert source not in expected
        expected[source]=dst
        control[dst].add(source)
assert len(expected)==151627
for source,uid,src,x,k in q('select e.source_uid,e.uid,e.source,e.source_ligand,c.ligand_id from Evidence e join Constants c using(uid)'):
    assert expected.pop(source)==uid and sources[src+':'+x]==k
assert not expected
assert not list(q('select uid from Constants where uid not in (select uid from ValueMap)'))
for uid,lid,ids,n in q('select uid,ligand_id,source_uids,source_count from Constants'):
    assert set(ids.split('|'))==control[uid] and n==len(control[uid]) and lid==link[base[uid][0]]
for uid,lid,s in q('select uid,ligand_id,symbol from Protonation'):
    assert sources['JESS:'+s]==lid
assert single('select count(*) from Protonation')==23847
seen=set()
for r in rows('19_all_values_by_identity'):
    u=r['old_uid']
    assert u not in seen and r['grouped_uid']==dest[u] and r['ligand_id']==link[base[u][0]]
    assert tuple(r[k] for k in 'old_ligand metal_id constant_label logK temperature_C ionic_strength unit electrolyte source_uids'.split())==base[u]
    seen.add(u)
assert seen==set(base)
for fn in ['02_by_ligand','04_by_metal']:
    wanted=set(dest.values())
    for r in rows(fn):
        wanted.remove(r['uid'])
        assert r['ligand_id']==link[base[r['uid']][0]]
    assert not wanted
for a,b in [('Cu2+','Ni2+'),('Ni2+','Zn2+'),('Lu3+','Yb3+')]:
    pairs=set(q('select uid_A,uid_B from Comparison where metal_A=? and metal_B=?',(a,b)))
    for r in rows(a+'_'+b):
        x,y=r['uid_A'],r['uid_B'];pairs.remove((x,y))
        s,t=signature(base[x]),signature(base[y])
        assert (s[0],s[2],*s[4:])==(t[0],t[2],*t[4:])
        assert abs(s[3]-t[3]-Decimal(r['delta_A_minus_B']))<Decimal('1e-9')
    assert not pairs
report={'result':'PASS','source_ids':len(sources),'previous_ids':len(link),'canonical_ids':len(set(link.values())),
        'groups':single('select count(*) from IdentityGroups'),'group_sizes':dict(q('select old_ligands,count(*) from IdentityGroups group by 1')),
        'old_values':len(base),'grouped_values':len(control),'K1_grouped':single("select count(*) from Constants where family='K1'"),
        'new_value_groups':single('select count(distinct uid) from ValueMap where merged_values>1'),
        'new_value_groups_unit_uncertain':single("select count(distinct uid) from ValueMap where merged_values>1 and unit_check='单位待核'"),
        'raw_evidence':single('select count(*) from Evidence'),'free_protonation':single('select count(*) from Protonation'),
        'ligand_metal_pairs':single('select count(*) from PairIndex'),'shared_cas':sum(1 for _ in rows('18_shared_CAS')),
        'held_pairs':single('select count(*) from ReviewQueue'),
        'held_canonical_pairs':single('select count(*) from (select distinct min(canonical_a,canonical_b),max(canonical_a,canonical_b) from ReviewQueue)'),
        'held_reasons':dict(q('select basis,count(*) from ReviewQueue group by 1')),
        'comparison_groups':sum(int(r['comparisons']) for r in rows('11_comparison_index')),
        'source_sha256':single('select base_sha256 from VersionInfo')}
assert report['comparison_groups']==single("select count(*) from Comparison where metal_A<metal_B")
print(report)
(p/'validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
