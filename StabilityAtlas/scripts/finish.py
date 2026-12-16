from pathlib import Path
import csv,json,sqlite3,sys

def publish(out,db):
    q=db.execute
    def dump(name,sql):
        data=q(sql)
        with open(out/(name+'.csv'),'w',newline='',encoding='utf-8-sig') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow([col[0] for col in data.description]);w.writerows(data)
    with open(out/'scripts/proton_refs.csv',encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            q("insert or ignore into Bibliography values(?,?,?,?,?,?,?)",('JESS:'+r['ref_id'],'JESS',r['code'],r['citation'],r['pdf'],r['page'],'record'))
    db.executescript("""
    UPDATE Constants SET family='定义待核',compare_status='需核对反应',condition_id=NULL
      WHERE uid like 'SC:Ca:1:2617:%' AND ligand_id='SC:3527' AND constant_label GLOB 'K1[1-9]';
    CREATE INDEX cl ON Constants(ligand_id,metal_id,constant_label);
    CREATE INDEX cm ON Constants(metal_id,ligand_id,constant_label);
    CREATE INDEX cc ON Constants(condition_id,metal_id);
    CREATE INDEX cf ON Constants(family,constant_label);
    CREATE INDEX eu ON Evidence(uid);
    CREATE INDEX ep ON Evidence(source,source_ligand,source_metal);
    CREATE INDEX pr ON Protonation(ligand_id,h_after);
    CREATE INDEX nb ON NIST_PairRefs(ligand_id,metal_id);
    CREATE UNIQUE INDEX sr ON Raw_SC(source_uid);
    CREATE UNIQUE INDEX nr ON Raw_NIST(source_uid);
    CREATE UNIQUE INDEX jr ON Raw_JESS(source_uid);
    CREATE VIEW ByLigand AS
      SELECT c.ligand_id,l.name,l.formula,c.metal_id,m.element,c.family,c.constant_label,c.reported_logk AS logK,
      c.temperature_C,c.ionic_strength,c.unit,c.electrolyte,c.source,c.uid,c.ref_keys,c.jess_weights,
      c.compare_status,c.source_count,c.source_uids,c.condition_id
      FROM Constants c JOIN Ligands l USING(ligand_id) JOIN Metals m USING(metal_id);
    CREATE VIEW ByMetal AS
      SELECT metal_id,element,ligand_id,name,formula,family,constant_label,logK,temperature_C,ionic_strength,
      unit,electrolyte,source,uid,ref_keys,jess_weights,compare_status,source_count,source_uids,condition_id FROM ByLigand;
    CREATE VIEW LigandIndex AS
      SELECT l.ligand_id,l.name,l.formula,count(distinct c.metal_id) AS metals,count(*) AS n_values,
        sum(c.constant_label='K1') AS K1,sum(c.constant_label!='K1') AS beyond_K1,
        (SELECT count(*) FROM Protonation p WHERE p.ligand_id=l.ligand_id) AS free_protonation,
        group_concat(distinct c.metal_id) AS metal_list,l.sc_cas,l.jess_symbol,l.nist_id,l.binding_formula,l.binding_cas,
        l.parent_formula,l.parent_cas,l.parent_notation,l.match_status,l.aliases,l.formula_source
      FROM Ligands l JOIN Constants c USING(ligand_id) GROUP BY l.ligand_id;
    CREATE VIEW MetalIndex AS
      SELECT m.metal_id,m.element,m.charge,count(distinct c.ligand_id) AS ligands,count(*) AS n_values,
       sum(c.constant_label='K1') AS K1,sum(c.constant_label!='K1') AS beyond_K1
      FROM Metals m JOIN Constants c USING(metal_id) GROUP BY m.metal_id;
    CREATE VIEW PairIndex AS
      SELECT c.ligand_id,l.name,c.metal_id,count(*) AS n_values,sum(c.constant_label='K1') AS K1,
        sum(c.constant_label!='K1') AS beyond_K1,group_concat(distinct c.constant_label) AS labels
      FROM Constants c JOIN Ligands l USING(ligand_id) GROUP BY c.ligand_id,c.metal_id;
    CREATE VIEW EvidenceIndex AS
      SELECT e.*, b.code,b.citation FROM Evidence e LEFT JOIN Bibliography b USING(ref_key);
    CREATE VIEW NIST_Citations AS
      SELECT p.ligand_id,p.metal_id,p.source_not_used,p.ref_key,b.code,b.citation FROM NIST_PairRefs p JOIN Bibliography b USING(ref_key);
    CREATE VIEW Comparison AS
      SELECT a.ligand_id,l.name,a.family,a.constant_label,a.metal_id AS metal_A,b.metal_id AS metal_B,
        a.reported_logk AS log_A,b.reported_logk AS log_B,round(a.logk-b.logk,10) AS delta_A_minus_B,
        a.temperature_C,a.ionic_strength,a.unit AS unit_A,b.unit AS unit_B,a.electrolyte AS medium_A,
        b.electrolyte AS medium_B,CASE WHEN a.compare_status='单位明确' AND b.compare_status='单位明确'
        THEN '单位明确' ELSE '单位待核' END AS unit_status,
        a.source AS source_A,b.source AS source_B,a.uid AS uid_A,b.uid AS uid_B,a.ref_keys AS refs_A,b.ref_keys AS refs_B,
        a.jess_weights AS jess_W_A,b.jess_weights AS jess_W_B,a.condition_id
      FROM Constants a JOIN Constants b ON b.condition_id=a.condition_id AND a.metal_id!=b.metal_id
      JOIN Ligands l ON a.ligand_id=l.ligand_id;
    """)
    db.commit()
    dump('01_ligands','select * from LigandIndex order by metals desc,n_values desc,ligand_id')
    dump('02_by_ligand','select * from ByLigand order by ligand_id,metal_id,constant_label,cast(temperature_C as real),cast(ionic_strength as real),uid')
    dump('03_metals','select * from MetalIndex order by ligands desc,metal_id')
    dump('04_by_metal','select * from ByMetal order by metal_id,ligand_id,constant_label,cast(temperature_C as real),cast(ionic_strength as real),uid')
    dump('05_pairs','select * from PairIndex order by ligand_id,metal_id')
    dump('06_protonation',"""select p.ligand_id,l.name,p.symbol,p.family,p.h_before,p.h_after,p.reported_logk AS logK,
          p.temperature_C,p.ionic_strength,p.unit,p.electrolyte,p.equation,p.weight,p.technique,p.ref_id,b.code,
          p.uid,p.pdf,p.page,p.source_line,p.notes from Protonation p join Ligands l using(ligand_id)
          left join Bibliography b on b.ref_key='JESS:'||p.ref_id order by p.ligand_id,p.h_after,p.h_before,p.uid""")
    dump('07_sources','select * from Evidence order by uid,source_uid')
    dump('08_references','select * from Bibliography order by ref_key')
    dump('09_NIST_pair_refs','select * from NIST_PairRefs order by ligand_id,metal_id')
    dump('10_families',"""select family,count(*) as n_values,count(distinct ligand_id) as ligands,
            count(distinct metal_id) as metals,count(condition_id) as eligible from Constants group by family order by n_values desc""")
    dump('11_comparison_index',"""select metal_A,metal_B,count(distinct ligand_id) as ligands,count(*) as comparisons,
        sum(constant_label='K1') as K1,sum(constant_label!='K1') as beyond_K1,
        sum(unit_status='单位明确') as explicit_units from Comparison where metal_A<metal_B
        group by metal_A,metal_B order by ligands desc,metal_A,metal_B""")
    for a,b in [('Lu3+','Yb3+'),('Cu2+','Ni2+'),('Ni2+','Zn2+')]:
        dump(a+'_'+b,f"""select * from Comparison where metal_A='{a}' and metal_B='{b}'
               order by ligand_id,constant_label,condition_id,uid_A,uid_B""")
    ready=q("select count(distinct ref_id),count(*) from Protonation where ref_id!='' and 'JESS:'||ref_id not in (select ref_key from Bibliography)").fetchone()
    print('Unlinked proton refs',ready)
    print(q('select count(*),count(distinct ligand_id),sum(constant_label!="K1") from Comparison where metal_A="Lu3+" and metal_B="Yb3+"').fetchall())
    db.close()
if __name__=='__main__':
    out=Path(__file__).resolve().parents[1]
    publish(out,sqlite3.connect(out/'stability.sqlite'))
