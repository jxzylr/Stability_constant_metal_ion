"""Check the source text locations and the lossless mapping of input IDs to output groups."""
from pathlib import Path
from collections import Counter
import csv,gzip,json,re,sys,hashlib
from decimal import Decimal as D
from merge_jess import read,OUT,key

def ids(name):return [r['uid'] for r in read(OUT/name)]

def validate(root,repo):
    hashes=json.loads((OUT/'scripts/sha256.json').read_text())
    for name,sha in hashes.items():assert hashlib.sha256((root/'pdf'/name).read_bytes()).hexdigest()==sha
    with gzip.open(OUT/'logK_audit.csv.gz','rt',encoding='utf-8-sig') as f:
        audit={r['uid']:(r['pdf'],int(r['page']),r['source_line'],r['status']) for r in csv.DictReader(f)}
    found=set()
    rx=set()
    n=0
    for file in sorted((root/'txt').glob('*.PDF.txt')):
        if file.stem.endswith('S.PDF'):continue
        rid=None
        for p,text in enumerate(file.read_text().split('\f'),1):
            for line in text.splitlines():
                if line.lstrip().startswith('Reaction No.'):
                    rid=line.split()[-1]
                    rx.add(rid)
                if 'lgK:' not in line:continue
                n+=1
                line=' '.join(line.split())
                uid='JESS:'+rid+':'+line.split()[0]
                pdf,pg,source,status=audit[uid]
                assert source==line,(file,p,line)
                if pdf==file.stem and pg==p:found.add(uid)
    assert found==audit.keys()
    assert (len(rx),len(audit),n)==(81597,231755,435814)
    refs={r['ref_id']:r['code'] for r in read(OUT/'references.csv')}
    main={};k1=[];preferred=[];elements=Counter()
    for r in read(OUT/'metals_aqueous_I_le_1.csv'):
        uid=r['uid']
        assert audit[uid]==(r['pdf'],int(r['page']),r['source_line'],'selected')
        assert 0<=D(r['ionic_strength'])<=1 and D(r['logk']).is_finite()
        assert 1<=int(r['weight'])<=9 and not r['value_suffix']
        assert not r['ref_id'] or refs[r['ref_id']]==r['reference_code']
        assert uid not in main
        main[uid]=r
        elements[r['element']]+=1
        if r['constant_label']=='K1':
            assert r['complex_H_relative_to_L']=='0' and r['metals_in_product']==r['ligands_in_product']=='1'
            assert set(r['equation'].split(' = ')[0].split(' + '))=={r['metal_symbol'],r['ligand_symbol']}
            k1.append(uid)
            if r['ref_id'] and int(r['weight'])>=5:preferred.append(uid)
    assert main.keys()=={k for k,v in audit.items() if v[3]=='selected'}
    assert k1==ids('metals_K1_only.csv') and preferred==ids('K1_referenced_W5plus.csv')
    assert elements=={r['element']:int(r['rows']) for r in read(OUT/'coverage.csv')}
    for el in elements:
        assert ids('by_element/'+el+'.csv')==[uid for uid,r in main.items() if r['element']==el]
    control=main['JESS:170:15']
    assert [control[k] for k in ('metal_ion','ligand_symbol','logk','temperature_C','ionic_strength','electrolyte','weight')]==['Cu2+','EDTA-4','18.87','25','0.1','KNO3','6']
    assert 'JESS:140:1' not in main
    base=repo/'datasets/nist46/combined_unique_values.csv'
    expected=Counter(uid for r in read(base) for uid in r['source_uids'].split('|'))
    expected.update(main.keys())
    status={r['uid']:r for r in read(OUT/'match_status.csv')}
    assert status.keys()==main.keys()
    seen=Counter()
    merged_k1=[]
    groups=set()
    for r in read(OUT/'combined_unique_values.csv'):
        uids=r['source_uids'].split('|')
        assert int(r['count'])==len(uids)
        assert r['uid']==uids[0] and r['uid'] not in groups
        groups.add(r['uid'])
        seen.update(uids)
        if r['constant_label']=='K1':merged_k1.append(r['uid'])
        for uid in uids:
            if uid.startswith('JESS:'):
                assert status[uid]['combined_uid']==r['uid']
                x=main[uid]|dict(ligand_key=status[uid]['ligand_key'])
                assert key(r)==key(x) and D(r['logk'])==D(x['logk'])
    assert seen==expected and set(seen.values())=={1}
    assert merged_k1==ids('combined_K1.csv')
    candidates={r['uid'] for r in status.values() if r['status']=='candidate_pair'}
    assert set(ids('supplement_candidates.csv'))==candidates
    assert set(ids('Cu_Ni_Zn_candidates.csv'))=={i for i in candidates if main[i]['metal_ion'] in ('Cu2+','Ni2+','Zn2+')}
    stats=dict(pdf_sha256=len(hashes),verified_occurrences=n,verified_source_pages_and_lines=len(found),
        selection=len(main),elements=len(elements),K1=len(k1),K1_referenced_W5plus=len(preferred),
        verified_source_ids=len(seen),combined=len(groups),combined_K1=len(merged_k1),
        baseline_sha256=hashlib.sha256(base.read_bytes()).hexdigest(),result='PASS')
    (OUT/'validation.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(stats)

if __name__=='__main__':validate(Path(sys.argv[1]),Path(sys.argv[2]))
