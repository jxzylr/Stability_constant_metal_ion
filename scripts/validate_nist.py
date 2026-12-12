"""Verify the generated data against SQLite, the SC tables and each other."""
from collections import Counter, defaultdict
from decimal import Decimal
import json
from pathlib import Path
import sys

from extract_nist import OUT, database, read, save, plain
from compare_nist_sc import SC, NAME, comparison_key, nist_data, sc_data, relation


def check(db):
    audit = {int(r['record_id']):r for r in read(OUT/'K_audit.csv')}
    ids = set()
    for row in db.execute("""
        SELECT v.*, l.name_ligand, l.formula, b.name_beta_definition, s.name_solvent
        FROM verkn_ligand_metal v JOIN constanttyp c ON c.constanttypID=v.constanttypNr
        LEFT JOIN liganden l ON l.ligandenID=v.ligandenNr
        LEFT JOIN beta_definition b ON b.beta_definitionID=v.beta_definitionNr
        LEFT JOIN solvent s ON s.solventID=v.solventNr WHERE c.name_constanttyp='K'"""):
        rid=row['verkn_ligand_metalID']
        ids.add(rid)
        r=audit[rid]
        for k,col in [('metal_id','metalNr'),('ligand_id','ligandenNr'),('definition_id','beta_definitionNr'),
                      ('temperature_C','temperature'),('ionic_strength','ionicstrength'),
                      ('source_value','constant'),('source_error','error')]:
            assert r[k]==str(row[col]), (rid,k)
        assert r['ligand_name']==plain(row['name_ligand'])
        assert r['chemical_formula']==plain(row['formula'])
        assert r['quotient']==plain(row['name_beta_definition'])
        if r['status']=='selected':
            assert r['category']=='metal' and r['element'] not in ('','H','N','B','As','Sb','Si','Te','Ge')
            assert r['solvent']==plain(row['name_solvent'])=='H2O'
            assert 0<=Decimal(r['ionic_strength'])<=1
            assert r['ligand_id'] not in {'6361','6362','6363','6364'}
            assert not any(c in r['ligand_name'] for c in '\t\r\n')
            assert r['ligand_name'] and r['constant_label'] and r['logk']==row['constant']
            assert Decimal(r['logk']).is_finite()
            assert '[M' in r['quotient'] and '(s)' not in r['quotient']
            assert (r['constant_label']=='K1') == (r['quotient']=='[ML]/[M][L]')
    assert ids==audit.keys() and len(ids)==60540
    nist=list(read(OUT/NAME))
    assert nist==[r for r in audit.values() if r['status']=='selected']
    assert list(read(OUT/'metalloids_aqueous_I_le_1.csv'))==[
        r for r in audit.values() if r['status']=='separate_metalloid']
    assert list(read(OUT/'metals_K1_only.csv'))==[r for r in nist if r['definition_id']=='812']
    # Independent SQL checks for the three ions, including I=1.
    for mid in (41,112,208):
        expected={str(t[0]) for t in db.execute("""
          SELECT verkn_ligand_metalID FROM verkn_ligand_metal
          JOIN liganden ON ligandenID=ligandenNr
          WHERE instr(name_ligand,char(9))=0 AND metalNr=? AND beta_definitionNr=812 AND constanttypNr=3
          AND CAST(ionicstrength AS REAL) BETWEEN 0 AND 1 AND constant NOT LIKE '(%'""",(mid,))}
        assert expected=={r['record_id'] for r in nist if r['metal_id']==str(mid) and r['constant_label']=='K1'}
    for ion,value in [('Cu2+','18.78'),('Ni2+','18.4'),('Zn2+','16.5')]:
        assert [r['logk'] for r in nist if r['metal_ion']==ion and r['ligand_id']=='6277'
                and r['temperature_C']=='25' and r['ionic_strength']=='0.1' and r['constant_label']=='K1']==[value]
    elements=defaultdict(list)
    for r in nist:
        elements[r['element']].append(r)
    for element,rows in elements.items():
        assert rows==list(read(OUT/'by_element'/f'{element}.csv'))
    links={r['nist_ligand_id']:r['sc_ligand_id'] for r in read(OUT/'ligand_crosswalk.csv') if r['sc_ligand_id']}
    assert len(links)==len(set(links.values())) and links['6277']=='120'
    rows=[sc_data(r) for r in read(SC/NAME)]+[nist_data(r,links) for r in nist]
    original={r['uid']:r for r in rows}
    assert len(original)==len(rows)==62137+len(nist)
    combined=list(read(OUT/'combined_unique_values.csv'))
    assert list(read(OUT/'combined_K1.csv'))==[r for r in combined if r['constant_label']=='K1']
    seen=set()
    for r in combined:
        members=r['source_uids'].split('|')
        assert len(members)==int(r['count']) and r['uid']==members[0]
        assert (r['source']=='SC+NIST')==(len({x.split(':')[0] for x in members})==2)
        for uid in members:
            assert uid not in seen
            seen.add(uid)
            x=original[uid]
            assert all(r[k]==x[k] for k in ('metal_ion','ligand_key','constant_label'))
            assert Decimal(r['logk'])==Decimal(x['logk']) and comparison_key(r)==comparison_key(x)
            if r['source']=='SC+NIST':
                assert relation(r,x)=='same_medium'
    assert seen==original.keys()
    comparisons=list(read(OUT/'comparison.csv'))
    for r in comparisons:
        a,b=original[r['sc_uid']],original[r['nist_uid']]
        assert comparison_key(a)==comparison_key(b) and a['ligand_key'].startswith('SC:')
        assert relation(a,b)==r['medium_check']
        d=Decimal(b['logk'])-Decimal(a['logk'])
        assert d==Decimal(r['delta_nist_minus_sc']) and abs(d)==Decimal(r['abs_delta'])
    assert list(read(OUT/'review_large_deltas.csv'))==sorted(
        [r for r in comparisons if r['medium_check']=='same_medium' and Decimal(r['abs_delta'])>Decimal('0.5')],
        key=lambda r:-Decimal(r['abs_delta']))
    pairs={(r['metal_ion'],r['ligand_key']) for r in rows if r['source']=='SC'}
    new=list(read(OUT/'supplement_candidates.csv'))
    assert all(r['ligand_key'].startswith('SC:') and (r['metal_ion'],r['ligand_key']) not in pairs for r in new)
    focus=list(read(OUT/'Cu_Ni_Zn_candidates.csv'))
    assert focus==[r for r in new if r['metal_ion'] in ('Cu2+','Ni2+','Zn2+')]
    raw={(r['metal'],'SC:'+r['ligand_id']) for r in read(SC/'experiment_audit.csv')}
    for r in focus:
        assert (r['sc_audit_match']=='yes')==((r['element']+'++',r['ligand_key']) in raw)
    assert any(r['uid']=='NIST:108604' and r['sc_audit_match']=='no' for r in focus)
    summary=json.loads((OUT/'comparison_summary.json').read_text())
    assert len(combined)==summary['combined_values']
    assert Counter(r['source'] for r in combined)==summary['combined_sources']
    result=dict(status='PASS',sqlite_integrity='ok',K_rows_checked=len(ids),selected_checked=len(nist),
                element_tables_checked=len(elements),comparison_pairs_checked=len(comparisons),
                unique_source_ids_in_merge=len(seen),merged_values=len(combined),
                Cu_Ni_Zn_candidates_checked=len(focus),EDTA_K1_checks=3)
    save('validation.json',result)
    print(result)


if __name__=='__main__':
    check(database(Path(sys.argv[1]) if len(sys.argv)>1 else Path('NIST_SRD_46_ported.db')))
