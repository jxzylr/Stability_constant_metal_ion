"""Join the Cu, Ni and Zn first-step candidates to their cited literature for manual review."""
from collections import Counter
from merge_jess import OUT,read,write

refs={r['ref_id']:r for r in read(OUT/'references.csv')}
candidates=[]
for r in read(OUT/'Cu_Ni_Zn_candidates.csv'):
    if r['constant_label']=='K1' and r['ref_id'] and int(r['weight'])>=5:
        ref=refs[r['ref_id']]
        fields=('metal_ion','ligand_name','ligand_key','ligand_symbol','logk','temperature_C',
                'ionic_strength','unit','electrolyte','weight','technique','sc_audit_match',
                'equation','uid','pdf','page','ref_id','reference_code')
        candidates.append({k:r[k] for k in fields}|dict(citation=ref['citation'],reference_pdf=ref['pdf'],
            reference_page=ref['page'],entry_note=r['entry_note'],reaction_note=r['reaction_note']))
write('Cu_Ni_Zn_K1_referenced_W5plus.csv',sorted(candidates,key=lambda r:(r['metal_ion'],r['ligand_symbol'],-int(r['weight']))))
print(len(candidates),Counter(r['metal_ion'] for r in candidates),
      len({(r['metal_ion'],r['ligand_key']) for r in candidates}),Counter(r['sc_audit_match'] for r in candidates))
