"""Compare SRD 46 and SC without equating unknown media or averaging measurements."""
from collections import Counter, defaultdict
from decimal import Decimal
import re
from statistics import median

from extract_nist import ROOT, OUT, read, write, save
from extract_sc import species

SC = ROOT/'datasets/sc_database'
NAME = 'metals_aqueous_I_le_1.csv'
# Checked by the binding form L, since some headers describe the neutral acid.
INORGANIC = {
    10076:57, 10079:2382, 10080:443, 10090:230, 10092:106, 10096:268,
    10106:441, 10108:635, 10109:288, 10113:176, 10114:198, 10116:199,
    10117:1001, 10119:1102, 10144:705, 10147:801, 10148:15, 10149:177,
    10162:201, 10163:50, 10166:971, 10168:19, 10170:6017, 10171:20, 10173:1257
}


# Individually reviewed synonyms with identical formulas and L definitions.
SYNONYMS = {
    6204:192, 6774:418, 9284:399, 6301:200, 8667:2365, 8998:140, 8766:596,
    9048:1620, 8558:34, 8126:504, 6793:967, 6794:1880, 6249:3184, 6372:54,
    9873:2766, 5983:4537, 6222:3171, 8961:1733, 6314:921, 7212:584,
    8874:816, 6154:966, 8986:242, 8889:482, 9054:1621, 6333:431, 8877:480,
    6760:1879, 6337:1593, 8893:485
}


def formula(s):
    if not re.fullmatch(r'(?:[A-Z][a-z]?\d*)+', s):
        return None
    return tuple(sorted((e,int(n or 1)) for e,n in re.findall(r'([A-Z][a-z]?)(\d*)',s)))


def clean(s):
    # Keep stereochemistry, locants, punctuation and case-sensitive chemical prefixes.
    return re.sub(r'\s+', '', s.replace('′',"'").replace('’',"'").strip())


def aliases(name):
    yield name
    part = re.fullmatch(r'(.+) \(([^()]+)\)',name)
    if part:
        yield part[1]
        if not re.search(r'^(?:DL|D|L|cis|trans|meso|rac|allo|\([RS]\))[- ]',name,re.I):
            yield part[2]


def crosswalk(sc,nist):
    sdata = {r['ligand_database_id']:r for r in sc}
    ndata = {r['ligand_id']:r for r in nist}
    names = defaultdict(set)
    for sid,s in sdata.items():
        f = formula(s['chemical_formula'])
        if not f:
            continue
        for name in [s['ligand_name'],s['ligand_description'].split(';')[0]]:
            if len(clean(name))>=3:
                names[f,s['ligand_parent_notation'],clean(name)].add(sid)
    choices = {}
    for nid,n in ndata.items():
        if int(nid) in INORGANIC:
            choices[nid] = {str(INORGANIC[int(nid)])} & sdata.keys()
        elif int(nid) in SYNONYMS:
            sid = str(SYNONYMS[int(nid)])
            assert formula(sdata[sid]['chemical_formula']) == formula(n['chemical_formula'])
            assert sdata[sid]['ligand_parent_notation']==n['parent']
            choices[nid] = {sid}
        else:
            choices[nid] = set().union(*(names[formula(n['chemical_formula']),n['parent'],clean(a)]
                                        for a in aliases(n['ligand_name'])))
    reverse = Counter(sid for options in choices.values() for sid in options)
    mapped, rows = {}, []
    for nid,n in ndata.items():
        options = choices[nid]
        sid = next(iter(options)) if len(options)==1 else ''
        if sid and reverse[sid]==1:
            mapped[nid] = sid
            reason = 'inorganic_L' if int(nid) in INORGANIC else 'formula_parent_name'
            if int(nid) in SYNONYMS:
                reason = 'reviewed_synonym'
        else:
            reason = 'ambiguous' if options else 'unresolved'
            sid = ''
        s = sdata.get(sid,{})
        rows.append(dict(nist_ligand_id=nid,nist_name=n['ligand_name'],nist_formula=n['chemical_formula'],
                         nist_parent=n['parent'],link=reason,sc_ligand_id=sid,
                         sc_name=s.get('ligand_name',''),sc_formula=s.get('chemical_formula',''),
                         sc_parent=s.get('ligand_parent_notation',''),candidate_ids='|'.join(sorted(options))))
    write('ligand_crosswalk.csv',rows)
    return mapped


def sc_label(r):
    label = r['constant_label']
    if r['constant_basis']!='source_definition':
        return 'conditional:'+label
    if re.fullmatch(r'[KB]\d+',label):
        return label
    # Only replace the metal token, never the H or L of the reaction.
    symbol = r['source_metal'].rstrip('+').split('(')[0]
    if symbol != r['element'] or r['source_metal'].endswith(')'):
        return 'SC:'+label
    return re.sub(r'(?<=[(=])'+re.escape(symbol), 'M',label)


def sc_data(r):
    uid = ':'.join(r[k] for k in ('element','section','experiment_no','constant_no'))
    salt = r['medium']
    if salt in ('oth/un','R4N.X'):
        salt = r['aqueous_evidence'].split(': ')[-1] if ': ' in r['aqueous_evidence'] else ''
    return dict(uid='SC:'+uid, source='SC', element=r['element'], metal_ion=r['metal_ion'],
                ligand_key='SC:'+r['ligand_database_id'], ligand_name=r['ligand_name'],
                chemical_formula=r['chemical_formula'], constant_label=sc_label(r),
                logk=r['logk'], temperature_C=r['temperature'].removesuffix('°C'),
                ionic_strength=r['ionic_strength'], unit=r['ionic_strength_unit'],
                electrolyte=salt, reference=r['reference_code'], source_record=r['database_record_id'])


def nist_data(r,links):
    lid = r['ligand_id']
    key = 'SC:'+links[lid] if lid in links else 'NIST:'+lid
    return dict(uid='NIST:'+r['record_id'], source='NIST',element=r['element'],metal_ion=r['metal_ion'],
                ligand_key=key, ligand_name=r['ligand_name'],chemical_formula=r['chemical_formula'],
                constant_label=r['constant_label'], logk=r['logk'], temperature_C=r['temperature_C'],
                ionic_strength=r['ionic_strength'],unit=r['ionic_strength_unit'],
                electrolyte=r['electrolyte'], reference='', source_record=r['record_id'])


def comparison_key(r):
    t = r['temperature_C']
    if not re.fullmatch(r'-?\d+(?:\.\d+)?',t):
        return None
    return (r['metal_ion'],r['ligand_key'],r['constant_label'],Decimal(t),Decimal(r['ionic_strength']))


def salt(r):
    if Decimal(r['ionic_strength'])==0 and r['electrolyte'] in ('none',''):
        return 'I=0'
    return r['electrolyte']


def relation(s,n):
    if ('mol/kg' in s['unit']) != ('mol/kg' in n['unit']):
        return 'unit_uncertain'
    if not salt(s) or not salt(n):
        return 'unspecified_salt'
    return 'same_medium' if salt(s)==salt(n) else 'different_medium'


def compare(sc,nist):
    idx = defaultdict(list)
    pairs = {(r['metal_ion'],r['ligand_key']) for r in sc}
    for s in sc:
        key = comparison_key(s)
        if key:
            idx[key].append(s)
    comparisons, new_pairs, statuses = [], [], {}
    for n in nist:
        linked = n['ligand_key'].startswith('SC:')
        pair = (n['metal_ion'],n['ligand_key'])
        matches = idx.get(comparison_key(n),[])
        status = 'unresolved_ligand'
        if linked and pair not in pairs:
            status = 'absent_from_SC_selection'
            new_pairs.append(n)
        elif linked:
            status = 'different_condition_or_reaction'
        if matches:
            status = 'same_T_I_only'
        for s in matches:
            medium = relation(s,n)
            delta = Decimal(n['logk'])-Decimal(s['logk'])
            if medium=='same_medium' and status!='equal_value_medium':
                status = 'equal_value_medium' if delta==0 else 'same_medium_different_value'
            comparisons.append(dict(nist_uid=n['uid'],sc_uid=s['uid'],metal_ion=n['metal_ion'],
                ligand_key=n['ligand_key'],sc_ligand_name=s['ligand_name'],nist_ligand_name=n['ligand_name'],
                constant_label=n['constant_label'],temperature_C=n['temperature_C'],
                ionic_strength=n['ionic_strength'],medium_check=medium,
                nist_electrolyte=n['electrolyte'],sc_electrolyte=s['electrolyte'],
                nist_logk=n['logk'],sc_logk=s['logk'],delta_nist_minus_sc=str(delta),
                abs_delta=str(abs(delta)),sc_reference=s['reference']))
        statuses[n['uid']] = status
    write('comparison.csv',comparisons)
    raw_pairs = {(species(e), 'SC:'+e['ligand_id']) for e in read(SC/'experiment_audit.csv')}
    new_pairs = [n | dict(sc_audit_match='yes' if (n['metal_ion'],n['ligand_key']) in raw_pairs
                          else 'no') for n in new_pairs]
    write('supplement_candidates.csv',new_pairs)
    write('Cu_Ni_Zn_candidates.csv',[r for r in new_pairs if r['metal_ion'] in ('Cu2+','Ni2+','Zn2+')])
    flagged = [c for c in comparisons if c['medium_check']=='same_medium' and Decimal(c['abs_delta'])>Decimal('0.5')]
    write('review_large_deltas.csv',sorted(flagged,key=lambda c:-Decimal(c['abs_delta'])))
    write('match_status.csv',[dict(nist_uid=r['uid'],metal_ion=r['metal_ion'],
          ligand_key=r['ligand_key'],status=statuses[r['uid']]) for r in nist])
    return comparisons, new_pairs, statuses


def merge(sc,nist,raw):
    groups = {}
    for r in sc+nist:
        key = comparison_key(r)
        if key and salt(r):
            group = (*key, 'mol/kg' in r['unit'], salt(r), Decimal(r['logk']))
        elif r['source']=='NIST':
            # Only collapse fully identical NIST rows when the medium is unknown.
            group = tuple((k,v) for k,v in raw[r['uid']].items() if k!='record_id')
        else:
            group = r['uid']
        if group not in groups:
            groups[group] = r | dict(source_uids=[],count=0)
        representative = groups[group]
        representative['source_uids'].append(r['uid'])
        representative['count'] += 1
        if representative['source']!=r['source']:
            representative['source']='SC+NIST'
    rows = list(groups.values())
    for row in rows:
        row['source_uids']='|'.join(row['source_uids'])
    write('combined_unique_values.csv',rows)
    write('combined_K1.csv',[r for r in rows if r['constant_label']=='K1'])
    return rows


def main():
    sraw = list(read(SC/NAME))
    nraw = list(read(OUT/NAME))
    links = crosswalk(sraw,nraw)
    sc = [sc_data(r) for r in sraw]
    nist = [nist_data(r,links) for r in nraw]
    comparisons, new, states = compare(sc,nist)
    combined = merge(sc,nist,{'NIST:'+r['record_id']:r for r in nraw})
    same = [Decimal(c['abs_delta']) for c in comparisons if c['medium_check']=='same_medium']
    stats = dict(sc_rows=len(sc),nist_rows=len(nist),linked_ligands=len(links),
                 nist_status=Counter(states.values()),comparison_pairs=len(comparisons),
                 media=Counter(c['medium_check'] for c in comparisons),
                 same_medium_median_abs_delta=str(median(same)),
                 review_abs_delta_over_0_5=sum(d>Decimal('0.5') for d in same),
                 candidate_pairs=len({(r['metal_ion'],r['ligand_key']) for r in new}),
                 combined_values=len(combined),combined_K1=sum(r['constant_label']=='K1' for r in combined),
                 combined_sources=Counter(r['source'] for r in combined),
                 combined_elements=len({r['element'] for r in combined}))
    counts=[]
    for ion in sorted({n['metal_ion'] for n in nist}):
        group=[n for n in nist if n['metal_ion']==ion]
        candidates=[n for n in new if n['metal_ion']==ion]
        counts.append(dict(metal_ion=ion,nist=len(group),K1=sum(n['constant_label']=='K1' for n in group),
            mapped=sum(n['ligand_key'].startswith('SC:') for n in group),
            supplement_candidate_rows=len(candidates),
            supplement_ligand_count=len({r['ligand_key'] for r in candidates}),
            no_audit_match_rows=sum(r['sc_audit_match']=='no' for r in candidates),
            no_audit_match_ligands=len({r['ligand_key'] for r in candidates if r['sc_audit_match']=='no'}),
            equal_value_medium=sum(states[n['uid']]=='equal_value_medium' for n in group)))
    write('match_by_ion.csv',counts)
    save('comparison_summary.json',stats)
    print(stats)


if __name__=='__main__':
    main()
