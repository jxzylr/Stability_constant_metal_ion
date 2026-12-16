from pathlib import Path
import csv,json,sqlite3,sys

def publish(out,db):
    q=db.execute
    def dump(name,sql):
        data=q(sql)
        with open(out/(name+'.csv'),'w',newline='',encoding='utf-8-sig') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow([col[0] for col in data.description]);w.writerows(data)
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
