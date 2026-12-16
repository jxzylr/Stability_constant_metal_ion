"""Classify explicit binary formation reactions using JESS primitive species and atom balances."""
import csv,gzip,json,re,sys
from collections import Counter,defaultdict
from pathlib import Path
from functools import lru_cache

OUT=Path(__file__).resolve().parents[1]
METALS=set('Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split())
SALTS=re.compile(r'(?:(?:Li|Na|K|Rb|Cs|NH4|H|Me4N|Et4N|Pr4N|Bu4N)(?:ClO4|Cl|NO3|Br|I|CF3SO3|F)|Na2SO4|K2SO4|NaClO3|CaCl2|MgCl2|NaNO2|NaSCN)')
BADNOTE=re.compile(r'artefact|artifact|in error|incorrect|inconsistent|unreliable|suspect|non-aqueous|dioxan|ethanol|methanol|DMSO|acetonitrile|acetone|D2O',re.I)
VAL=re.compile(r'([+-]?[.\d]+(?:E[+-]?\d+)?)\(([^)]+)\)(w?)')
def write(name,rows):
    p=OUT/name
    p.parent.mkdir(exist_ok=True,parents=True)
    op=gzip.open if name.endswith('.gz') else open
    with op(p,'wt',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def clean_formula(s):
    return re.sub(r'\((\d+)\)',lambda m:'' if m[1]=='1' else m[1],s)

def cas(s):
    if not re.fullmatch(r'\d{2,7}-\d\d-\d',s):return ''
    d=s.replace('-','')
    return s if sum(i*int(x) for i,x in enumerate(d[-2::-1],1))%10==int(d[-1]) else ''

def metal(s):
    m=re.fullmatch(r'([A-Z][a-z]?)(O\d?|2)?\+(\d)',s)
    if not m or m[1] not in METALS:return None
    if m[2]=='2' and m[1]!='Hg':return None
    ion=m[1]+(m[2]+'('+m[3]+'+)' if m[2] else ('' if m[3]=='1' else m[3])+'+')
    return m[1],ion

def side(text):
    result=Counter()
    for term in text.split(' + '):
        m=re.fullmatch(r'(\d+)<([^<>]+)>',term)
        if m:result[m[2]]+=int(m[1])
        elif not re.search(r'[<> ]',term):result[term]+=1
        else:return Counter()
    return result

def components(token):
    c=Counter()
    for part in token.split('_'):
        m=re.fullmatch(r'(.+?)\((-?\d+)\)',part)
        if m and m[1] in sp:c[m[1]]+=int(m[2])
        else:c[part]+=1
    return c

@lru_cache(None)
def atoms(symbol):
    charge,_,formula=sp[symbol][:3]
    if not re.fullmatch(r'(?:[A-Z][a-z]?\(\d+\))+',formula):return None
    return dict(re.findall(r'([A-Z][a-z]?)\((\d+)\)',formula),charge=charge)

def balanced(left,right):
    delta=Counter()
    for coeff,parts in [(1,left),(-1,right)]:
        for s,n in parts.items():
            if s not in sp or atoms(s) is None:return False
            for a,k in atoms(s).items():delta[a]+=coeff*n*int(k)
    return not any(delta.values())

def classify(eq):
    if eq.count(' = ')!=1:
        return 'phase_or_redox'
    if re.search(r'\((?:[^()]*,)?[slg]\)|\be-1\b',eq):return 'phase_or_redox'
    left,right=map(side,eq.split(' = '))
    products=[s for s in right if s!='H+1']
    if not left or len(products)!=1 or right[products[0]]!=1:return 'other_reaction'
    product=products[0]
    c=components(product)
    metals=[k for k in c if metal(k)]
    if len(metals)!=1:return 'no_single_metal_center_type'
    m=metals[0]
    ligands=[k for k in c if k not in (m,'H+1')]
    if len(ligands)!=1:return 'mixed_or_unresolved_components'
    l=ligands[0]
    if l in ('H2O','e-1','H2','O2') or l not in sp or m not in sp:return 'unresolved_species'
    if not atoms(l) or METALS.intersection(atoms(l)):return 'metal_containing_or_unclear_ligand'
    if not balanced(left,right):return 'balance_or_definition_review'
    nm,n,h=c[m],c[l],c['H+1']
    if min(nm,n)<1:return 'nonpositive_stoichiometry'
    if h==0 and left==Counter({m:nm,l:n}) and len(right)==1:
        if nm==1:
            typ,label=('stepwise','K1') if n==1 else ('cumulative','B'+str(n))
        else:
            label=f'B(M{nm}L{n if n>1 else ""})'
            typ='cumulative_polynuclear'
    elif nm==1 and h==0 and n>1 and len(right)==1 and left==Counter({m+'_'+l+('('+str(n-1)+')' if n>2 else ''):1,l:1}):
        label,typ='K'+str(n),'stepwise'
    elif left[m]==nm and left[l]==n and h>0 and left['H+1']==h and len(left)==3 and len(right)==1:
        label='B(M'+(str(nm) if nm>1 else '')+'H'+(str(h) if h>1 else '')+'L'+(str(n) if n>1 else '')+')'
        typ='cumulative_protonated_complex'
    elif nm==1 and n==1 and len(left)==2 and left[m]==1:
        other=next(k for k in left if k!=m)
        d=components(other)
        if set(d)-{l,'H+1'} or d[l]!=1 or left[other]!=1 or d['H+1']<0 or d['H+1']!=h+right['H+1']:
            return 'other_binary_definition'
        src='H'+(str(d['H+1']) if d['H+1']>1 else '')+'L' if d['H+1'] else 'L'
        if right['H+1']:
            label='JESS:'+eq
            typ='proton_coupled_formation'
        elif d['H+1']:
            label='K(M+'+src+')'
            typ='explicit_ligand_addition'
        else:return 'other_binary_definition'
    else:return 'other_binary_definition'
    el,ion=metal(m)
    return dict(element=el,metal_ion=ion,metal_symbol=m,ligand_symbol=l,complex_symbol=product,
                constant_label=label,constant_type=typ,metals_in_product=nm,ligands_in_product=n,complex_H_relative_to_L=h)

def info(l):
    charge,reg,f,_,names,src,p,q=sp[l]
    # Use the neutral protonated species as a candidate parent only if explicitly tabulated.
    n=-int(charge)
    par=('H+1'+('('+str(n)+')' if n>1 else '')+'_'+l) if n>0 else l
    if par not in sp or sp[par][0]!='0' or not balanced({l:1,'H+1':n} if n>0 else {l:1},{par:1}):par=''
    neutral=sp[par] if par else ['','','','','','','','']
    return dict(ligand_symbol=l,ligand_name=names.split(';')[0] or l,ligand_charge=charge,
                binding_formula=clean_formula(f),binding_cas=cas(reg),names=names,
                species_pdf=src,species_page=p,formula_page=q,parent_symbol=par,
                parent_names=neutral[4],parent_formula=clean_formula(neutral[2]),
                parent_cas=cas(neutral[1]),parent_pdf=neutral[5],parent_page=neutral[6])

def select(classification,w,medium,I,note,suffix):
    if isinstance(classification,str):return classification
    if not re.fullmatch(r'\d+(?:\.\d+)?',I):return 'unknown_or_variable_I'
    if float(I)>1:return 'I_above_1'
    if medium=='Inf. Dilution' and float(I)!=0:return 'check_dilution'
    if not (medium=='Inf. Dilution' or SALTS.fullmatch(medium)):return 'medium_not_selected'
    if w==0:return 'weight_zero'
    if BADNOTE.search(note):return 'check_notes'
    if suffix:return 'check_value_suffix'
    return 'selected'

def main(root):
    global sp
    with gzip.open(root/'parsed.json.gz','rt') as f:rx,raw,ref,sp,counts=json.load(f)
    classes={k:classify(v.split(' Note')[0]) for k,v in rx.items()}
    notes={k:v.partition(' Note')[2].lstrip(': ') for k,v in rx.items()}
    audit=[];main=[];ligands={};by_el=defaultdict(list);refids=set()
    for rid,num,pdf,page,conds,value,w,tech,ridref,line,comment in sorted(raw):
        cls=classes[str(rid)]
        terms=conds.split()
        t=terms.pop(0) if terms and re.fullmatch('[-.0-9:]+',terms[0]) else ''
        strength=terms.pop(0) if terms and re.fullmatch('[-.0-9:]+',terms[0]) else ''
        reported=' '.join(terms)
        medium=reported.removesuffix('/m')
        unit='mol/kg' if reported.endswith('/m') else 'mol/L'
        logk,dev,suffix=VAL.fullmatch(value).groups()
        note=notes[str(rid)]
        status=select(cls,w,medium,strength,note+' '+comment,suffix)
        row=dict(uid=f'JESS:{rid}:{num}',reaction_id=rid,entry_no=num,logk=logk,temperature_C=t,
                 ionic_strength=strength,unit=unit,electrolyte=medium,weight=w,technique=tech,
                 ref_id=ridref,precision=dev,value_suffix=suffix,pdf=pdf,page=page)
        audit.append(row|dict(status=status,source_line=line,entry_note=comment))
        if status!='selected':continue
        l=cls['ligand_symbol']
        if l not in ligands:ligands[l]=info(l)
        d=ligands[l]
        if ridref:refids.add(ridref)
        item=cls|{k:d[k] for k in ('ligand_name','ligand_charge','binding_formula','binding_cas','parent_symbol','parent_formula','parent_cas')}|row|dict(
            equation=rx[str(rid)].split(' Note')[0],reaction_note=note,entry_note=comment,
            reference_code=ref.get(ridref,[''])[0],source_line=line)
        main.append(item)
        by_el[item['element']].append(item)
    write('logK_audit.csv.gz',audit)
    write('reactions.csv.gz',[dict(reaction_id=k,equation=v.split(' Note')[0],note=notes[k]) for k,v in rx.items()])
    write('metals_aqueous_I_le_1.csv',main)
    k1=[r for r in main if r['constant_label']=='K1']
    write('metals_K1_only.csv',k1)
    preferred=[r for r in k1 if r['weight']>=5 and r['ref_id']]
    write('K1_referenced_W5plus.csv',preferred)
    write('ligands.csv',list(ligands.values()))
    write('references.csv',[dict(ref_id=i,code=ref[i][0],pdf=ref[i][1],page=ref[i][2],citation=ref[i][3].strip()) for i in sorted(refids,key=int) if i in ref])
    for sym,rows in sorted(by_el.items()):write('by_element/'+sym+'.csv',rows)
    write('coverage.csv',[dict(element=s,rows=len(g),K1=sum(r['constant_label']=='K1' for r in g),
           ligands=len(set(r['ligand_symbol'] for r in g)),ions=' | '.join(sorted(set(r['metal_ion'] for r in g))))
           for s,g in sorted(by_el.items())])
    stats=dict(pdf_files=262,table_occurrences=counts,unique_reactions=len(rx),unique_logK=len(raw),
               elements=len(by_el),ions=len(set(r['metal_ion'] for r in main)),ligands=len(ligands),
               selected=len(main),K1=len(k1),K1_referenced_W5plus=len(preferred),reasons=Counter(r['status'] for r in audit),
               weights=Counter(r['weight'] for r in main),types=Counter(r['constant_type'] for r in main),
               no_ref=sum(not r['ref_id'] for r in main),
               ref_unresolved=sum(bool(r['ref_id']) and r['ref_id'] not in ref for r in main))
    (OUT/'summary.json').write_text(json.dumps(stats,indent=2)+'\n')
    print(stats)
if __name__=='__main__':main(Path(sys.argv[1]))
