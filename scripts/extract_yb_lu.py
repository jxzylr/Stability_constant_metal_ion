#!/usr/bin/env python3
"""Extract table constants, preserving experimental provenance; requires pdftotext."""
from pathlib import Path
import csv, re, subprocess, json, collections
from sc_rules import classify, environment as select_environment, main_row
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
    return select_environment(e)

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
        rows.append(main_row(e, c, cl, e['metal'].rstrip('+')+'3+'))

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
