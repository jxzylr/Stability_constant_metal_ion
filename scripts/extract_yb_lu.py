#!/usr/bin/env python3
"""Extract table constants, preserving experimental provenance; requires pdftotext."""
from pathlib import Path
import csv, re, subprocess, json, collections
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'datasets'
NUM = r'[-+]?\d+(?:\.\d*)?'
CONST = re.compile(r'(?<![\w])(?P<label>K\d+(?:eff|\(eff\))?|B\d+(?:eff)?|[KB](?:so)?\((?:[^()]|\([^()]*\))*\)(?:eff)?|Kso)\s*=\s*(?P<qual>[<>~≤≥]?)\s*(?P<value>'+NUM+r')')
META = re.compile(r'^(Yb\+{2,3}|Lu\+{3})\s+(\S+)\s+(\S+)\s+(\S+)\s+(\?|var|dil|[\d.]+\s*[Mm%]?|)\s*(?:([CU])\s+)?(.*)$')
REF = re.compile(r'\s+(\d{4}[A-Za-z]+)\s+\((\d+)\)\s+(\d+)\s*$')
HEADER = re.compile(r'^(\S+)\s+(H\d*L|L)\s+(.*?)\s*\((\d+)\)\s*$')

def clean(lines):
    return [x for x in lines if x.strip() and not re.match(r'^[-*]{10,}',x.strip()) and not x.startswith('Metal ') ]

def environment(e):
    if e['metal'] not in ('Yb+++','Lu+++'): return 'exclude','metal_not_trivalent',''
    if e['formula']=='e-': return 'exclude','electron_redox',''
    medium,notes=e['medium'],e['notes']
    if re.search(r'definitions wrong|incorrect definition',notes,re.I): return 'review','source_warns_constant_definition_uncertain',''
    if medium in ('non-aq','alc/w','diox/w'): return 'exclude','non_aqueous_or_mixed_solvent',''
    # Extraction into an organic phase does not make the aqueous-phase formation constant nonaqueous.
    # Known mixed solvent codes are excluded above. Other organic solvent mentions need review.
    organic = re.search(r'\b(?:DMSO|DMF|MeOH|EtOH|MeCN|CH3CN|methanol|ethanol|dioxan\w*|dimethylformamide|acetonitrile|acetone)\b',notes,re.I)
    if organic: return 'review','organic_solvent_mentioned_check_phase',''
    match=re.fullmatch(r'\s*(\d+(?:\.\d+)?)\s*(M|m)?\s*',e['concentration'])
    if not match: return 'review','ionic_strength_unknown_or_variable',''
    strength=float(match[1])
    if strength>1: return 'exclude','ionic_strength_above_1',''
    basis='reported_1_to_1_electrolyte_concentration'
    salts=('NaClO4','NaCl','NaNO3','KCl','KNO3')
    if medium in salts:
        basis='aqueous_salt_medium_code; '+basis
    elif medium=='none' and strength==0:
        basis='no_background_electrolyte_I_0_limit_assumed_aqueous'
    elif medium in ('oth/un','R4N.X','mixed'):
        # Require explicit evidence of an aqueous salt medium, rather than guessing from an unknown code.
        salt_note = re.search(r'(?:Medium|Media)\s*:\s*[^.\n]*(?:NaClO4|KCl|KNO3|NaCl|NaNO3|NH4NO3|HNO3|HClO4|Me4NI)', notes, re.I)
        aqueous_note = re.search(r'(?:aqueous|\bwater\b|\bH2O\b)',notes,re.I)
        if salt_note and not re.search(r'hexane|chloroform|CHCl3|benzene|toluene|TBP|tributyl',salt_note[0],re.I):
            basis='aqueous_salt_medium_from_notes; '+basis
        elif aqueous_note and medium!='mixed':
            basis='aqueous_explicit_in_notes; '+basis
        else: return 'review','aqueous_medium_not_confirmed',''
    else: return 'review','aqueous_medium_not_confirmed',''
    return 'include','',basis

def classify(label,metal):
    if re.fullmatch(r'K\d+',label):
        n=int(label[1:]); return 'stepwise', 'L', ('ML' if n==2 else 'ML'+str(n-1)) + f' + L = ML{n}' if n>1 else 'M + L = ML', 'L', 0
    if re.fullmatch(r'B\d+',label):
        n=int(label[1:]); return 'cumulative','L',f'M + {n}L = ML{n}','L',0
    if label.startswith('Kso'): return None
    if re.fullmatch(r'K\('+metal+r'\+HCO3='+metal+r'HCO3\)',label):
        return 'explicit_ligand_addition','HL (HCO3-) ',label[2:-1],'HL',1
    # Explicit binary addition of the ligand in a stated protonation state.
    m=re.fullmatch(r'K\('+metal+r'(L\d*|H\d*L\d*)?\+(\d*)(H\d*L|L)(?:='+metal+r'[^=]+)?\)',label)
    if m:
        # Reactions that explicitly release H are proton-coupled, not simple binding of HL.
        coupled = '=' in label and bool(re.search(r'\+\d*H\)?$',label))
        spec=m[3]; h=re.match(r'H(\d*)L',spec)
        count=int(h[1] or 1) if h else 0
        return ('proton_coupled_formation' if coupled else 'explicit_ligand_addition'),spec,label[2:-1],spec,count
    # Overall formation of a binary protonated/deprotonated or polynuclear complex.
    m=re.fullmatch(r'B\('+metal+r'(\d*)(H(-?\d*)?)?L(\d*)\)',label)
    if m:
        h=0
        if m[2]:
            raw=m[3]; h=1 if raw=='' else int(raw)
        nlig=int(m[4] or 1)
        spec='L' if h==0 else ('HL' if h==1 else f'H{h}L')
        proton_state=spec if nlig==1 else f'complex H{h}L{nlig}; per-ligand proton distribution unspecified'
        return 'cumulative_explicit_complex',proton_state,'Source notation: '+label,spec,h
    return None

experiments=[]
for metal,expected in [('Yb',791),('Lu',618)]:
    text=subprocess.check_output(['pdftotext','-layout',str(ROOT/'origin_pdf'/f'{metal}.pdf'),'-'],text=True)
    # Keep one-based PDF page numbers for every line.
    indexed=[]
    for page,body in enumerate(text.split('\f'),1):
        indexed.extend((page,line) for line in body.splitlines())
    header_positions=set()
    for j,(_,line) in enumerate(indexed):
        if re.match(r'^\*{20,}',line):
            q=j+1
            while q<len(indexed) and not indexed[q][1].strip(): q+=1
            header_positions.add(q)
    current=None
    starts=[]
    for i,(page,line) in enumerate(indexed):
        h=HEADER.match(line)
        if i in header_positions:
            if h:
                formula,parent,namepart,lid=h.groups()
            else:
                fallback=re.match(r'^(\S+)\s+(.*?)\s*\((\d+)\)\s*$',line)
                assert fallback,line
                formula,namepart,lid=fallback.groups()
                parent='not_reported'
                unusual=re.match(r'^(HHL|10L)\s+(.*)$',namepart)
                if unusual: parent,namepart=unusual.groups()
            cas=re.search(r'\bCAS\s+(\d+-\d+-\d+)\b',namepart)
            short=re.sub(r'\s*CAS\s+\d+-\d+-\d+','',namepart).strip()
            desc=[]
            for _,l in indexed[i+1:]:
                if re.match(r'^-{10,}',l): break
                desc.append(l.strip())
            description=' '.join(desc).strip()
            current={'formula':formula,'parent':parent,'ligand_name':short or description.split(';')[0].strip(),
                     'cas':cas[1] if cas else '', 'ligand_id':lid,'ligand_description':description}
        if re.match(r'^(Yb|Lu)\+{2,3}\s',line):
            assert current,(page,line)
            starts.append((i,page,line,current.copy()))
    assert len(starts)==expected,(metal,len(starts))
    for k,(i,page,line,ligand) in enumerate(starts):
        r=REF.search(line); assert r,line
        meta=META.match(line[:r.start()]); assert meta,line
        ion,method,medium,temp,conc,cal,flagsvalues=meta.groups()
        cfirst=CONST.search(flagsvalues)
        flags=flagsvalues[:cfirst.start()].strip() if cfirst else flagsvalues.strip()
        valfirst=flagsvalues[cfirst.start():] if cfirst else ''
        # A new ligand header ends the experiment as well as a new experiment row.
        end=starts[k+1][0] if k+1<len(starts) else len(indexed)
        body=[]
        for p,l in indexed[i+1:end]:
            if re.match(r'^\*{10,}',l) or l.strip()=='REFERENCES': break
            body.append((p,l))
        table=[(page,valfirst)]
        note=[]
        for p,l in body:
            if re.match(r'^\s{30,}[KB]',l) and CONST.search(l): table.append((p,l.strip()))
            elif l.strip() and not re.match(r'^-{10,}',l) and not l.startswith('Metal '):note.append(l.strip())
        e=ligand|{'metal':ion,'method':method,'medium':medium,'temperature':temp,'concentration':conc.strip(),
                  'cal':cal,'flags':flags,'reference':r[1],'record_id':r[2],'experiment_no':r[3],
                  'pdf':f'{metal}.pdf','page':page,'notes':' '.join(note),'raw_table':' | '.join(v for _,v in table)}
        e['status'],e['reason'],e['aqueous_basis']=environment(e)
        e['constants']=[{'label':m['label'],'qualifier':m['qual'],'logk':m['value'],'constant_page':p,'source_constant_text':m[0]} for p,t in table for m in CONST.finditer(t)]
        experiments.append(e)

rows=[]; deferred=[]; audit=[]
for e in experiments:
    audit.append({k:v for k,v in e.items() if k!='constants'}|{'constant_count':len(e['constants'])})
    for c in e['constants']:
        base={k:v for k,v in e.items() if k not in ('constants','raw_table')}
        base.update(c)
        cl=classify(c['label'],e['metal'].rstrip('+'))
        if e['status']!='include' or not cl or c['qualifier']:
            reason=e['reason'] or ('not_simple_binary_formation_constant' if not cl else 'qualified_value')
            deferred.append(base|{'constant_exclusion_reason':reason})
            continue
        kind,proton,reaction,species,h=cl
        if e['parent'] in ('not_reported','HHL','10L'):
            proton += ' (source L/parent definition missing or nonstandard; check PDF)'
        cas=e['cas']
        cas_check='not_reported'
        if cas:
            digits=cas.replace('-','')
            cas_check='checksum_valid' if sum(int(v)*i for i,v in enumerate(reversed(digits[:-1]),1))%10==int(digits[-1]) else 'source_CAS_checksum_invalid'
        conditional=bool(re.search(r'conditional constants|in terms of total',e['notes'],re.I))
        if conditional: proton='total analytical ligand pool; individual protonation unspecified'
        rows.append({
            'metal_ion':e['metal'].rstrip('+')+'3+', 'ligand_name':e['ligand_name'],
            'chemical_formula':e['formula'],'cas':cas if cas_check=='checksum_valid' else '', 'source_cas':cas,'protonation_state':proton.strip(),
            'logk':c['logk'],'constant_type':kind,'constant_basis':'conditional_total_ligand' if conditional else 'source_definition', 'cas_validation':cas_check,'constant_label':c['label'],
            'reaction_or_source_notation':reaction,'ligand_parent_notation':e['parent'],
            'proton_count_relative_to_L':h,'proton_count_basis':'total_in_complex' if kind=='cumulative_explicit_complex' else 'per_added_ligand', 'formula_basis':'verbatim_PDF_ligand_header',
            'cas_basis':'verbatim_PDF_parent_entry_not_necessarily_binding_ion' if e['cas'] else 'not_reported',
            'ionic_strength':float(re.match(r'\d+(?:\.\d+)?',e['concentration'])[0]),
            'ionic_strength_unit':'mol/kg (notes)' if re.search(r'\b0\.\d+\s+m[ .]',e['notes']) else 'mol/L_or_source_unspecified',
            'source_concentration':e['concentration'],'aqueous_evidence':e['aqueous_basis'],
            'medium':e['medium'],'temperature':e['temperature'],'method':e['method'],'source_flags':e['flags'],
            'source_pdf':e['pdf'],'pdf_page':c['constant_page'],'experiment_no':e['experiment_no'],
            'database_record_id':e['record_id'],'ligand_database_id':e['ligand_id'],
            'reference_code':e['reference'],'ligand_description':e['ligand_description'],
            'experiment_notes':e['notes'],'source_constant_text':c['source_constant_text']})

def write(name,data):
    fields=list(dict.fromkeys(k for r in data for k in r))
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(data)
write('yb_lu_aqueous_I_le_1.csv',rows)
write('yb3_aqueous_I_le_1.csv',[r for r in rows if r['metal_ion']=='Yb3+'])
write('lu3_aqueous_I_le_1.csv',[r for r in rows if r['metal_ion']=='Lu3+'])
write('yb_lu_K1_only.csv',[r for r in rows if r['constant_label']=='K1'])
write('yb_lu_experiment_audit.csv',audit)
write('yb_lu_excluded_or_review_constants.csv',deferred)
stats={'experiments':len(experiments),'experiment_status_counts':dict(collections.Counter(e['status'] for e in experiments)),
 'main_rows_by_metal':dict(collections.Counter(r['metal_ion'] for r in rows)),
 'unique_ligands_by_metal':{m:len({r['ligand_database_id'] for r in rows if r['metal_ion']==m}) for m in ['Yb3+','Lu3+']},
 'main_constant_types':dict(collections.Counter(r['constant_type'] for r in rows)),
 'missing_cas_rows':sum(not r['cas'] for r in rows), 'source_CAS_not_reported_rows':sum(not r['source_cas'] for r in rows), 'source_CAS_invalid_rows':sum(r['cas_validation']=='source_CAS_checksum_invalid' for r in rows), 'K1_only_rows':sum(r['constant_label']=='K1' for r in rows),'deferred_constants':len(deferred),
 'experiment_reasons':dict(collections.Counter(e['reason'] for e in experiments if e['reason']))}
(OUT/'extraction_summary.json').write_text(json.dumps(stats,indent=2)+'\n')
print(json.dumps(stats,indent=2))
