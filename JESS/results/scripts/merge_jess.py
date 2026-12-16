"""Reconcile JESS and a frozen SC + NIST export. Preserve all underlying source IDs."""
from collections import Counter,defaultdict
from decimal import Decimal as D
from statistics import median
import csv,sys,re,json
from pathlib import Path
from extract_jess import OUT, write, cas

INORGANIC={'OH-1':57,'F-1':201,'Cl-1':50,'Br-1':19,'I-1':20,'NO3-1':288,
            'SO4-2':15,'SCN-1':106,'PO4-3':176,'CO3-2':268,'CN-1':230,'NO2-1':635,'NH3':414,
            'IO3-1':1257,'BrO3-1':6017,'AsO4-3':1557,'SeO4-2':459,'N3-1':441,
            'SO3-2':801,'S2O3-2':177,'B(OH)4-1':991,'P2O7-4':198,'P3O10-5':1001}
# Curated structural synonyms. Do not infer identities from molecular formulas alone.
REVIEWED={'Citric-3':95,'Malonic-2':79,'Glycolic-1':33,'Salicylic-2':14,'Succinic-2':112,
          'Glutaric-2':420,'[14]N4:Acet*4-4':1019,'MeThymolBlue-6':428,'EDDPrDA-4':3388}

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)

def formula(s):
    if not re.fullmatch(r'(?:[A-Z][a-z]?\d*)+',s):return None
    return tuple(sorted((e,int(n or 1)) for e,n in re.findall(r'([A-Z][a-z]?)(\d*)',s)))

def clean(name):
    return re.sub(r'\s+', '',name.replace('′',"'").replace('’',"'"))

def link(repo,lig):
    sc={r['ligand_database_id']:r for r in read(repo/'sc_database/metals_aqueous_I_le_1.csv')}
    nist=list(read(repo/'nist46/ligand_crosswalk.csv'))
    index=defaultdict(set)
    meta={}
    def add(k,f,p,names,reg=''):
        meta.setdefault(k,(names[0],f,p,reg))
        if not formula(f):return
        if cas(reg):index[formula(f),p,'cas',reg].add(k)
        for name in names:
            if len(clean(name))>=3:index[formula(f),p,'name',clean(name)].add(k)
    for i,r in sc.items():
        add('SC:'+i,r['chemical_formula'],r['ligand_parent_notation'],
            [r['ligand_name'],r['ligand_description'].split(';')[0]],r['cas'])
    for r in nist:
        k='SC:'+r['sc_ligand_id'] if r['sc_ligand_id'] else 'NIST:'+r['nist_ligand_id']
        add(k,r['nist_formula'],r['nist_parent'],[r['nist_name']])
    options={}
    for s,r in lig.items():
        n=-int(r['ligand_charge'])
        p='H'+(str(n) if n>1 else '')+'L' if n else 'L'
        f=formula(r['parent_formula'])
        reg=r['parent_cas']
        opts={}
        if s in INORGANIC:
            k='SC:'+str(INORGANIC[s])
            assert meta[k][2]==p and formula(meta[k][1].rstrip('-'))==formula(r['binding_formula'])
            opts[k]='checked_binding_species'
        elif f and n>=0:
            if s in REVIEWED:
                k='SC:'+str(REVIEWED[s])
                assert meta[k][2]==p and formula(meta[k][1])==f
                opts[k]='checked_synonym'
            for alias in r['parent_names'].split(';'):
                for k in index[f,p,'name',clean(alias)]:
                    opts[k]='formula_parent_name'
            for k in index[f,p,'cas',reg]:opts[k]='formula_parent_CAS'
        options[s]=opts
    rev=Counter(k for opts in options.values() for k in opts)
    table=[];links={}
    for s,opts in options.items():
        k=next(iter(opts)) if len(opts)==1 else ''
        decision='ambiguous' if opts else 'unresolved'
        if k and rev[k]==1:
            if lig[s]['parent_cas'] and cas(meta[k][3]) and lig[s]['parent_cas']!=meta[k][3]:
                decision='CAS_conflict'
            else:
                links[s]=k
                decision=opts[k]
        matched=links.get(s,'')
        name,f,p,reg=meta.get(k,('','','',''))
        table.append(dict(ligand_symbol=s,parent_formula=lig[s]['parent_formula'],parent_cas=lig[s]['parent_cas'],
            ligand_key=matched,decision=decision,candidates='|'.join(sorted(opts)),candidate_name=name,
            candidate_formula=f,candidate_parent=p,candidate_cas=reg))
    write('ligand_crosswalk.csv',table)
    return links,Counter(r['decision'] for r in table)

def key(r):
    t=r['temperature_C']
    if not re.fullmatch(r'-?\d+(?:\.\d+)?',t):return
    i=D(r['ionic_strength'])
    salt=r['electrolyte']
    if i==0 and salt in ('','none','Inf. Dilution'):salt='I=0'
    if not salt or salt=='none':return
    return (r['metal_ion'],r['ligand_key'],r['constant_label'],D(t),i,'mol/kg' in r['unit'],salt)

def main(repo):
    lig={r['ligand_symbol']:r for r in read(OUT/'ligands.csv')}
    links,decisions=link(repo,lig)
    sys.path.insert(0,str(repo.parent/'scripts'))
    from extract_sc import species
    audit_pairs={(species(r),'SC:'+r['ligand_id']) for r in read(repo/'sc_database/experiment_audit.csv')}
    baseline=list(read(repo/'nist46/combined_unique_values.csv'))
    assert len(baseline)==88252
    groups={};idx=defaultdict(list);pairs=set()
    for r in baseline:
        pairs.add((r['metal_ion'],r['ligand_key']))
        k=key(r)
        if k:idx[k].append(r)
        g=(k,D(r['logk'])) if k else r['uid']
        assert g not in groups
        groups[g]=r.copy()
    extra=[];comparisons=[];states=[];focus={'Cu2+','Ni2+','Zn2+'}
    for x in read(OUT/'metals_aqueous_I_le_1.csv'):
        s=x['ligand_symbol'];lk=links.get(s,'JESS:'+s)
        r=dict(uid=x['uid'],source='JESS',element=x['element'],metal_ion=x['metal_ion'],
               ligand_key=lk,ligand_name=x['ligand_name'],chemical_formula=x['binding_formula'],
               constant_label=x['constant_label'],logk=x['logk'],temperature_C=x['temperature_C'],
               ionic_strength=x['ionic_strength'],unit=x['unit'],electrolyte=x['electrolyte'],
               reference=x['reference_code'],source_record=x['reaction_id']+'#'+x['entry_no'],
               source_uids=x['uid'],count='1')
        k=key(r)
        g=(k,D(x['logk'])) if k else x['uid']
        state='unresolved_ligand'
        if s in links:
            if (r['metal_ion'],lk) not in pairs:
                state='candidate_pair'
                audit='not_linked_to_SC' if not lk.startswith('SC:') else ('yes' if (r['metal_ion'],lk) in audit_pairs else 'no')
                extra.append(x|dict(ligand_key=lk,sc_audit_match=audit))
            elif not idx.get(k):state='no_same_conditions'
            else:
                state='different_value'
                for old in idx[k]:
                    delta=abs(D(r['logk'])-D(old['logk']))
                    if not delta:state='equal_value'
                    comparisons.append(dict(jess_uid=x['uid'],baseline_uid=old['uid'],baseline_source=old['source'],
                        metal_ion=r['metal_ion'],ligand_key=lk,ligand_symbol=s,constant_label=x['constant_label'],
                        temperature_C=x['temperature_C'],ionic_strength=x['ionic_strength'],unit=x['unit'],
                        baseline_unit=old['unit'],electrolyte=x['electrolyte'],logk_jess=x['logk'],
                        logk_baseline=old['logk'],abs_delta=str(delta),weight=x['weight'],ref_id=x['ref_id']))
        if g in groups:
            target=groups[g]
            if 'JESS' not in target['source']:target['source']+='+JESS'
            target['source_uids']+='|'+r['uid']
            target['count']=str(int(target['count'])+1)
        else:groups[g]=r
        states.append(dict(uid=x['uid'],metal_ion=x['metal_ion'],ligand_key=lk,status=state,combined_uid=groups[g]['uid']))
    merged=list(groups.values())
    k1=[r for r in merged if r['constant_label']=='K1']
    delta=[D(r['abs_delta']) for r in comparisons]
    review=[r for r in comparisons if D(r['abs_delta'])>D('0.5')]
    write('combined_unique_values.csv',merged)
    write('combined_K1.csv',k1)
    write('supplement_candidates.csv',extra)
    write('Cu_Ni_Zn_candidates.csv',[r for r in extra if r['metal_ion'] in focus])
    write('match_status.csv',states)
    write('comparison.csv.gz',comparisons)
    write('review_large_deltas.csv',review)
    stats=dict(baseline=len(baseline),links=len(links),decisions=decisions,status=Counter(r['status'] for r in states),
               combined_values=len(merged),combined_K1=len(k1),combined_elements=len(set(r['element'] for r in merged)),
               combined_sources=Counter(r['source'] for r in merged),candidate_rows=len(extra),
               candidate_pairs=len(set((r['metal_ion'],r['ligand_key']) for r in extra)),
               focus_rows=Counter(r['metal_ion'] for r in extra if r['metal_ion'] in focus),
               focus_audit=Counter(r['sc_audit_match'] for r in extra if r['metal_ion'] in focus),
               comparisons=len(delta),median_abs_delta=str(median(delta)),delta_gt_0_5=len(review))
    (OUT/'comparison_summary.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(stats)
if __name__=='__main__':main(Path(sys.argv[1])/'datasets')
