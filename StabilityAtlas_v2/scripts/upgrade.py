"""Create a new database from the immutable December 2026 V1 atlas. All links are reversible."""
from identity import *
import sys,finish

def run(path):
    def dump(name,rows):
        rows=q(rows)
        with open(ROOT/(name+'.csv'),'w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow([x[0] for x in rows.description]);w.writerows(rows)
    old=sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)
    reg=Registry(old)
    groups,accepted,reasons=resolve(reg)
    L=reg.L
    dbfile=ROOT/'stability.sqlite'
    if dbfile.exists():raise SystemExit('Choose a new output folder for this release.')
    db=sqlite3.connect(dbfile)
    old.backup(db)
    q=db.execute
    db.executescript("""
    PRAGMA foreign_keys=ON;
    PRAGMA cache_size=-220000;
    PRAGMA temp_store=MEMORY;
    CREATE TABLE V1_Ligands AS SELECT * FROM Ligands;
    CREATE UNIQUE INDEX vl ON V1_Ligands(ligand_id);
    CREATE TABLE V1_Constants AS SELECT * FROM Constants;
    CREATE UNIQUE INDEX vc ON V1_Constants(uid);
    CREATE TABLE LigandMap(old_id TEXT PRIMARY KEY REFERENCES V1_Ligands(ligand_id),
      canonical_id TEXT REFERENCES Ligands(ligand_id),old_name TEXT,canonical_name TEXT,
      old_count INTEGER,group_size INTEGER,normalized_formula TEXT,reference_form TEXT,
      sc_cas TEXT,jess_parent_cas TEXT,source_ids TEXT,basis TEXT);
    CREATE TABLE SourceLigandMap(source_id TEXT PRIMARY KEY,source_name TEXT,old_id TEXT REFERENCES LigandMap(old_id),
      canonical_id TEXT REFERENCES Ligands(ligand_id),canonical_name TEXT);
    CREATE INDEX slc ON SourceLigandMap(canonical_id);
    CREATE TABLE IdentityAudit(old_a TEXT,old_b TEXT,canonical_a TEXT,canonical_b TEXT,
      name_a TEXT,name_b TEXT,formula_a TEXT,formula_b TEXT,form_a TEXT,form_b TEXT,cas_a TEXT,cas_b TEXT,
      verdict TEXT,basis TEXT,matched_alias TEXT,signals TEXT,coincident_values INTEGER,coincident_metals INTEGER,
      rows_a INTEGER,rows_b INTEGER,PRIMARY KEY(old_a,old_b));
    CREATE TABLE ValueMap(old_uid TEXT PRIMARY KEY REFERENCES V1_Constants(uid),uid TEXT REFERENCES Constants(uid),
      old_ligand TEXT REFERENCES LigandMap(old_id),ligand_id TEXT REFERENCES Ligands(ligand_id),
      merged_values INTEGER,unit_check TEXT);
    CREATE INDEX vmu ON ValueMap(uid);
    CREATE TABLE VersionInfo(base_sha256 TEXT);
    """)
    q('insert into VersionInfo values(?)',(hashlib.sha256(path.read_bytes()).hexdigest(),))
    def rank(k):
        src,id_=k.split(':',1)
        return (['SC','NIST','JESS'].index(src),int(id_) if id_.isdigit() else 0,k)
    clusters={min(s,key=rank):sorted(s,key=rank) for s in groups.values()}
    mapping={k:rep for rep,g in clusters.items() for k in g}
    for rep,g in sorted(clusters.items()):
        assert len(g)==1 or (all(reg.compatible(rep,z) for z in g) and len(set.union(*(reg.regs[z] for z in g)))<=1)
        members=sorted(set.union(*(sources(reg,z) for z in g)),key=rank)
        js=[z for z in g if L[z]['jess_symbol']]
        assert len(js)<=1 or (rep=="SC:119" and set(js)=={"SC:119","JESS:12BisCOOMeAmEthan-2"})
        for k in g:
            ev=set(accepted[p] for p in accepted if k in p and p[0] in g)
            text=' | '.join(sorted(ev)) or '沿用原编号'
            if k in RESTORED:text+=' | SC 描述明确标示 '+RESTORED[k]
            q('insert into LigandMap values(?,?,?,?,?,?,?,?,?,?,?,?)',(k,rep,L[k]['name'],L[rep]['name'],reg.count[k],len(g),
                *reg.F[k],L[k]['sc_cas'],L[k]['parent_cas'],' | '.join(sorted(sources(reg,k),key=rank)),text))
            for m in sorted(sources(reg,k)):
                origin,i=m.split(':',1)
                title={'SC':L[k]['name'],'NIST':reg.N.get(i,{}).get('nist_name'),'JESS':reg.J.get(i,{}).get('ligand_name')}[origin]
                q('insert into SourceLigandMap values(?,?,?,?,?)',(m,title,k,rep,L[rep]['name']))
        base=L[rep].copy()
        if js:
            for field in ['jess_symbol','binding_formula','binding_cas','parent_formula','parent_cas']:
                base[field]=L[js[0]][field]
        nids=[m[5:] for m in members if m.startswith('NIST:')]
        if nids:base['nist_id']=nids[0]
        if rep in RESTORED:base['parent_notation']=RESTORED[rep]
        aliases=[m for m in members if m!=rep]
        for k in g:aliases.extend([L[k]['name'],*L[k]['aliases'].split(' | ')])
        base['aliases']=' | '.join(dict.fromkeys(z for z in aliases if z and z!=base['name']))
        if len(g)>1:base['match_status']='本轮归并 · '+' / '.join(g)
        q('update Ligands set '+','.join(field+'=?' for field in base if field!='ligand_id')+' where ligand_id=?',
          tuple(v for k,v in base.items() if k!='ligand_id')+(rep,))
    for (a,b),signals in sorted(reg.pairs.items()):
        eq=mapping[a]==mapping[b]
        shared=sorted(reg.names[a]&reg.names[b],key=lambda n:(-len(n),n))
        basis=accepted.get((a,b),'同组证据链' if eq else reasons.get((a,b),'待核'))
        q('insert into IdentityAudit values('+','.join('?'*20)+')',(a,b,mapping[a],mapping[b],reg.title[a],reg.title[b],
          reg.F[a][0],reg.F[b][0],reg.F[a][1],reg.F[b][1],'|'.join(sorted(reg.regs[a])),'|'.join(sorted(reg.regs[b])),
          '归并' if eq else '保持分开',basis,' | '.join(shared),' | '.join(sorted(signals)),reg.hits[a,b],len(reg.metals[a,b]),reg.count[a],reg.count[b]))
    # Preserve V1 condition equivalence including dilution and molality boundaries.
    # A value key is a search group, not an experimental identity.
    groups_by_value=defaultdict(list);condition={}
    for row in old.execute('SELECT * FROM Constants ORDER BY rowid'):
        r=dict(row);k=mapping[r['ligand_id']]
        if r['condition_id'] is None:
            groups_by_value[r['uid']].append(r);continue
        salt=r['electrolyte'];i=Decimal(r['ionic_strength'])
        if i==0 and salt in ('','none','Inf. Dilution'):salt='I=0'
        ck=(k,r['constant_label'],Decimal(r['temperature_C']),i,'mol/kg' in r['unit'],salt)
        r['condition_id']=condition.setdefault(ck,len(condition)+1)
        groups_by_value[r['condition_id'],r['metal_id'],Decimal(r['reported_logk'])].append(r)
    print('Ligands',len(clusters),'Values',len(groups_by_value),flush=True)
    q('UPDATE Protonation SET ligand_id=(SELECT canonical_id FROM LigandMap WHERE old_id=Protonation.ligand_id)')
    for values in groups_by_value.values():
        v=values[0]
        k=mapping[v['ligand_id']];u=v['uid']
        assert len({r['ligand_id'] for r in values})==len(values)
        if len(values)>1:
            assert all(r['condition_id'] is not None for r in values)
            mixed=set(s for r in values for s in r['source'].split('+'))
            origin='+'.join(s for s in ('SC','NIST','JESS') if s in mixed)
            ids='|'.join(r['source_uids'] for r in values)
            refs='|'.join(dict.fromkeys(z for r in values for z in r['ref_keys'].split('|') if z))
            w='|'.join(r['jess_weights'] for r in values if r['jess_weights'])
            if any(r['compare_status']=='单位待核' for r in values):v['compare_status']='单位待核'
            q('UPDATE Constants SET source=?,source_uids=?,source_count=?,ref_keys=?,jess_weights=?,compare_status=? WHERE uid=?',
                (origin,ids,len(ids.split('|')),refs,w,v['compare_status'],u))
            for r in values[1:]:
                q('UPDATE Evidence SET uid=? WHERE uid=?',(u,r['uid']))
                q('DELETE FROM Constants WHERE uid=?',(r['uid'],))
        q('UPDATE Constants SET ligand_id=?,condition_id=? WHERE uid=?',(k,v['condition_id'],u))
        for r in values:
            q('INSERT INTO ValueMap VALUES(?,?,?,?,?,?)',(r['uid'],u,r['ligand_id'],k,len(values),v['compare_status']))
    q('DELETE FROM Ligands WHERE ligand_id NOT IN (SELECT canonical_id FROM LigandMap)')
    db.commit()
    db.executescript("""
    CREATE VIEW IdentityGroups AS
      SELECT m.canonical_id,m.canonical_name,group_concat(m.old_id,' | ') AS old_ids,
        count(*) old_ligands,sum(m.old_count) AS before_values,t.n AS after_values,sum(m.old_count)-t.n AS collapsed_values,
        m.normalized_formula,m.reference_form,l.sc_cas,l.parent_cas,l.aliases
      FROM LigandMap m JOIN (SELECT ligand_id,count(*) AS n FROM Constants GROUP BY ligand_id) t ON m.canonical_id=t.ligand_id
      JOIN Ligands l ON l.ligand_id=m.canonical_id WHERE m.group_size>1 GROUP BY m.canonical_id;
    CREATE VIEW ReviewQueue AS SELECT * FROM IdentityAudit WHERE verdict='保持分开';
    CREATE VIEW ValueLineage AS SELECT m.old_uid,m.uid,m.old_ligand,m.ligand_id,m.merged_values,m.unit_check,
      v.metal_id,v.constant_label,v.reported_logk,v.temperature_C,v.ionic_strength,v.unit,v.electrolyte,v.source_uids
      FROM ValueMap m JOIN V1_Constants v ON v.uid=m.old_uid;
    """)
    dump('12_ligand_map','select * from LigandMap order by group_size desc,canonical_id,old_id')
    dump('13_merged_ligands','select * from IdentityGroups order by before_values desc,canonical_id')
    dump('14_review_queue','select * from ReviewQueue order by coincident_metals desc,coincident_values desc,old_a,old_b')
    dump('15_source_ligands','select * from SourceLigandMap order by canonical_id,source_id')
    dump('16_collapsed_values','select * from ValueLineage where merged_values>1 order by uid,old_uid')
    dump('17_accepted_links',"select * from IdentityAudit where verdict='归并' order by canonical_a,old_a,old_b")
    dump('18_shared_CAS',"""select x.cas, count(distinct x.ligand_id) distinct_ids,
      group_concat(x.ligand_id||' · '||l.name,' | ') entries from
       (select ligand_id,sc_cas cas from Ligands where sc_cas!='' union select ligand_id,parent_cas from Ligands where parent_cas!='') x
       join Ligands l using(ligand_id) group by x.cas having count(distinct x.ligand_id)>1 order by x.cas""")
    q("""CREATE VIEW AllValuesByIdentity AS SELECT m.ligand_id,l.name,l.formula,
      v.metal_id,v.family,v.constant_label,v.reported_logk AS logK,v.temperature_C,v.ionic_strength,v.unit,
      v.electrolyte,v.source,v.uid AS old_uid,v.ligand_id AS old_ligand,t.name AS old_name,v.source_uids,v.ref_keys,
      v.jess_weights,m.uid AS grouped_uid,m.merged_values,m.unit_check FROM ValueMap m
      JOIN V1_Constants v ON v.uid=m.old_uid JOIN V1_Ligands t ON t.ligand_id=m.old_ligand
      JOIN Ligands l ON l.ligand_id=m.ligand_id""")
    db.commit()
    dump('19_all_values_by_identity','select * from AllValuesByIdentity order by ligand_id,metal_id,constant_label,old_uid')
    finish.publish(ROOT,db)
if __name__=='__main__':run(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT.parent/'StabilityAtlas/stability.sqlite')
