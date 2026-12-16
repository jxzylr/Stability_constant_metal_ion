from pathlib import Path
import json,sqlite3,base64,gzip
p=Path(__file__).resolve().parents[1]
db=sqlite3.connect(p/'stability.sqlite')
def rows(sql):return list(db.execute(sql))
def indexed(sql):return {t[0]:t[1:] for t in rows(sql)}
stuff=dict(I=rows('select source_id,canonical_id from SourceLigandMap order by source_id'),
A=rows('select old_id,canonical_id,old_name,group_size,basis from LigandMap where group_size>1 order by old_id'),
U=rows('select source_uids,old_ligand,unit from ValueLineage where merged_values>1'),
L=indexed("select ligand_id,name,formula,sc_cas,nist_id,jess_symbol,binding_cas,parent_cas,aliases,match_status from Ligands order by name collate nocase"),
M=[x[0] for x in rows('select metal_id from Metals order by element,metal_id')],
C=rows("""select ligand_id,metal_id,family,constant_label,reported_logk,temperature_C,ionic_strength,unit,electrolyte,source,source_uids,
condition_id,compare_status from Constants order by ligand_id,metal_id,constant_label,cast(temperature_C as real),cast(ionic_strength as real),uid"""),
P=rows("""select ligand_id,'H+',family,h_before||' → '||h_after,reported_logk,temperature_C,ionic_strength,unit,electrolyte,
'JESS',uid,null,'',equation,weight,ref_id,pdf,page,notes,technique from Protonation order by ligand_id,h_after,h_before"""),
E=indexed("select source_uid,definition,ref_key,pdf,page,weight,method,source_ligand,source_metal,source_type from Evidence"),
B=indexed("select ref_key,code,citation from Bibliography where source='JESS'"))
data=base64.b64encode(gzip.compress(json.dumps(stuff,ensure_ascii=False,separators=(',',':')).encode(),compresslevel=4,mtime=0)).decode()
(p/'atlas.html').write_text((p/'scripts/template.html').read_text().replace('__DATA__',data))
