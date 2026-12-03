#!/usr/bin/env python3
"""Check selected constants against physical PDF pages and audit accounting."""
from pathlib import Path
import csv, re, subprocess, json, collections, hashlib
root=Path(__file__).resolve().parents[1]
out=root/'datasets'
def read(name):
    with (out/name).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
rows=read('yb_lu_aqueous_I_le_1.csv')
audit=read('yb_lu_experiment_audit.csv')
assert len(audit)==1409
for pdf,n in [('Yb.pdf',791),('Lu.pdf',618)]:
    seq=[int(x['experiment_no']) for x in audit if x['pdf']==pdf]
    assert seq==list(range(1,n+1)),(pdf,seq)
pages={pdf:subprocess.check_output(['pdftotext','-layout',str(root/'origin_pdf'/pdf),'-'],text=True).split('\f') for pdf in ['Yb.pdf','Lu.pdf']}
compact=lambda s: re.sub(r'\s+','',s)
seen=set()
for r in rows:
    assert r['metal_ion'] in ['Yb3+','Lu3+']
    assert 0<=float(r['ionic_strength'])<=1
    assert r['medium'] not in ['non-aq','alc/w','diox/w']
    assert r['ligand_name'] and r['chemical_formula'] and r['protonation_state']
    assert r['constant_label'].startswith(('K','B')) and 'Kso' not in r['constant_label']
    assert compact(r['source_constant_text']) in compact(pages[r['source_pdf']][int(r['pdf_page'])-1]),r
    assert float(r['source_constant_text'].split('=')[-1])==float(r['logk']),r
    key=(r['source_pdf'],r['experiment_no'],r['constant_label'])
    assert key not in seen,key
    seen.add(key)
    e=next(x for x in audit if x['pdf']==r['source_pdf'] and x['experiment_no']==r['experiment_no'])
    assert e['status']=='include' and e['ligand_id']==r['ligand_database_id']
    if r['cas']:
        digits=r['cas'].replace('-','')
        assert sum(int(v)*i for i,v in enumerate(reversed(digits[:-1]),1))%10==int(digits[-1])
assert read('yb3_aqueous_I_le_1.csv')==[x for x in rows if x['metal_ion']=='Yb3+']
assert read('lu3_aqueous_I_le_1.csv')==[x for x in rows if x['metal_ion']=='Lu3+']
assert read('yb_lu_K1_only.csv')==[x for x in rows if x['constant_label']=='K1']
# Independent spot checks from the source, including boundaries, cumulative and protonated species.
for pdf,expt,label,value in [('Yb.pdf','10','K1','6.08'),('Yb.pdf','10','K(Yb+HCO3=YbHCO3)','1.48'),('Lu.pdf','4','K1','6.03'),('Yb.pdf','128','B2','6.43'),('Yb.pdf','485','K1','19.67'),('Lu.pdf','369','K1','19.99'),('Yb.pdf','637','K1','22.59'),('Lu.pdf','490','K1','22.44')]:
    found=[r for r in rows if r['source_pdf']==pdf and r['experiment_no']==expt and r['constant_label']==label]
    assert len(found)==1 and found[0]['logk']==value,(pdf,expt,label)
summary={
 'status':'PASS','all_source_experiments_accounted_for':1409,
 'main_rows_checked_against_pdf_page_text':len(rows),
 'manual_source_spotchecks':8,'selected_constant_keys_unique':True,
 'ionic_strength_and_metal_filters_pass':True,'split_csvs_match_combined':True,
 'nonblank_CAS_checksum_pass':True,
 'source_pdf_sha256':{pdf:hashlib.sha256((root/'origin_pdf'/pdf).read_bytes()).hexdigest() for pdf in pages}}
(out/'validation_results.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
