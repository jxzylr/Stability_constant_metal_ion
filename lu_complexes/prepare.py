"""Prepare hydrated mononuclear Lu species from the SC-Database product stoichiometry."""
import csv,json,re
from collections import Counter
from pathlib import Path
from itertools import combinations
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolDescriptors
from scipy.spatial.transform import Rotation
from geometry import directions,hydrate,write
root=Path(__file__).resolve().parent
names=json.loads((root/'opsin_names.json').read_text())
a='CC(=O)O'
def iminodiacetate(bridge):
    return f'O=C(O)CN({a}){bridge}N({a}){a}'
manual={'120':iminodiacetate('CC'),'238':iminodiacetate('CCN(CC(=O)O)CC'),'349':iminodiacetate('CCOCCOCC'),'920':iminodiacetate('CCCCCC'),'923':iminodiacetate('CCC'),'922':iminodiacetate('CCCC'),'921':iminodiacetate('CCCCC'),'431':iminodiacetate('CC(O)C'),'2112':iminodiacetate('CCOCC'),'3394':iminodiacetate('CCSCC'),'1655':iminodiacetate('CC(C)'),'4935':iminodiacetate('CC(CC)'),'694':iminodiacetate('CCN(CC(=O)O)CCN(CC(=O)O)CC'),'392':'OCCN(CC(=O)O)CCN(CC(=O)O)CC(=O)O','1017':'O=C(O)CN1CCN(CC(=O)O)CCN(CC(=O)O)CCN(CC(=O)O)CC1','119':'O=C(O)CNCCNCC(=O)O','1025':'O=C(O)CN N CC(=O)O'.replace(' ',''),'5717':'CN(CC(=O)O)CCN(CC(=O)O)CC(=O)O','2827':'OCCN(CCO)C(CO)(CO)CO','707':'Oc1ccc(N=Nc2nccs2)c(O)c1','399':'O=C(O)c1cc(S(=O)(=O)O)ccc1O','1100':'O=C(O)CC(C(=O)O)NCCNC(CC(=O)O)C(=O)O','2608':'O=C(O)CC(C(=O)O)NC(CC(=O)O)C(=O)O','4537':'O=C(O)C(C(=O)O)NCCNC(C(=O)O)C(=O)O','5710':'O=C(O)c1ccc(F)cc1'}
from structures import structures
manual.update(structures)
local_cas=json.loads((root/'cas_lookup.json').read_text())
rows=list(csv.DictReader((root.parent/'datasets/lu3_aqueous_I_le_1.csv').open(encoding='utf-8-sig')))
def counts(formula):
    return Counter({e:int(n or 1) for e,n in re.findall(r'([A-Z][a-z]?)(\d*)',formula)})
def species(label):
    if re.fullmatch('[KB][0-9]+',label):return [0]*int(label[1:])
    if label=='B(LuHL2)':return [0,1]  # one candidate microscopic distribution
    if label=='K(Lu+HCO3=LuHCO3)':return [1]
    if label.startswith('K(Lu+'): 
        if '=' in label:
            product=label.split('=')[1].split('+')[0].rstrip(')')
            m=re.fullmatch(r'Lu(?:H(\d*))?L(\d*)',product)
            if m:return [int(m[1] or 1) if 'H' in product else 0]*int(m[2] or 1)
        m=re.fullmatch(r'K\(Lu\+H(\d*)L\)',label)
        if m:return [int(m[1] or 1)]
    m=re.fullmatch(r'K\(Lu(H?)L\+H(\d*)L\)',label)
    if m:return [int(bool(m[1])),int(m[2] or 1)]
    m=re.fullmatch(r'B\(LuH(\d*)L\)',label)
    if m:return [int(m[1] or 1)]
    raise ValueError('review metal stoichiometry or proton distribution')
def ligand(r,h):
    id=r['ligand_database_id']
    if id=='2491':raise ValueError('Fe(III) ferricyanide needs open-shell model')
    candidates=[manual.get(id),names.get(r['ligand_name']),names.get(r['ligand_description'].split(';')[0].strip()),local_cas.get(r['cas'],{}).get('smiles')]
    candidates=[s for s in candidates if s]
    if not candidates:raise ValueError('unresolved ligand connectivity')
    for s in candidates:
        m=Chem.MolFromSmiles(s)
        if m and counts(rdMolDescriptors.CalcMolFormula(m))==counts(r['chemical_formula']):break
    else:raise ValueError('parent formula mismatch')
    p=r['ligand_parent_notation']
    if id=='349':p='H4L'
    if not re.fullmatch(r'(H\d*)?L',p):raise ValueError('unknown parent protonation')
    acid=int(p[1:-1] or 1) if p.startswith('H') else 0
    target=h-acid
    sites=[]
    for pat in ['[O;H1]-[S,P,C,As](=O)','[S;H1]','[O;H1]-[c]','[O;H1]-[C]=[C]']:
        for hit in m.GetSubstructMatches(Chem.MolFromSmarts(pat)):
            if hit[0] not in sites: sites.append(hit[0])
    delta=Chem.GetFormalCharge(m)-target
    if delta<0: # protonated forms of tabulated inorganic anions
        neg=[at.GetIdx() for at in m.GetAtoms() if at.GetFormalCharge()==-1]
        if len(neg)<-delta:raise ValueError('protonation site unresolved')
        for i in neg[:-delta]:
            at=m.GetAtomWithIdx(i);at.SetFormalCharge(0);at.SetNumExplicitHs(1)
    else:
        if len(sites)<delta:raise ValueError('deprotonation site unresolved')
        for i in sites[:delta]:
            at=m.GetAtomWithIdx(i);at.SetFormalCharge(-1);at.SetNumExplicitHs(0);at.SetNoImplicit(True)
    Chem.SanitizeMol(m)
    assert Chem.GetFormalCharge(m)==target
    return m

def build(r,hs,key):
    dest=root/'jobs'/key
    if (dest/'model.json').exists():return
    elements=['Lu'];xyz=np.zeros((1,3));groups=[];charge=3;smiles=[];polar_contacts=0
    for j,h in enumerate(hs):
        mol=ligand(r,h);smiles.append(Chem.MolToSmiles(mol));charge+=Chem.GetFormalCharge(mol)
        mol=Chem.AddHs(mol)
        if AllChem.EmbedMolecule(mol,randomSeed=71+j,useRandomCoords=True)!=0:raise ValueError('3D embedding failed')
        if AllChem.UFFHasAllMoleculeParams(mol):AllChem.UFFOptimizeMolecule(mol,maxIters=250)
        local=mol.GetConformer().GetPositions();els=[at.GetSymbol() for at in mol.GetAtoms()]
        donors=[i for i,at in enumerate(mol.GetAtoms()) if at.GetSymbol() in ('O','N','S','F','Cl') and at.GetFormalCharge()<=0 and not (at.GetSymbol() in ('F','Cl') and at.GetDegree())]
        if not donors:raise ValueError('no donor identified')
        # Accessible metal positions contacting one or more donor atoms.
        sites=np.concatenate([local[i]+directions(50)*(2.65 if els[i] in ('Cl','S') else 2.36) for i in donors])
        d=np.linalg.norm(sites[:,None]-local[None,:],axis=2)
        score=np.sum(np.exp(-((d[:,donors]-2.42)/.35)**2),axis=1)-30*np.sum(np.maximum(2.2-d,0)**2,axis=1)
        lig=local-sites[score.argmax()]
        rotations=Rotation.random(72,random_state=200+j)
        if j:lig=max((rot.apply(lig) for rot in rotations),key=lambda v:np.linalg.norm(v[:,None]-xyz[None,1:],axis=2).min())
        groups.append([len(elements)+i for i in donors]);polar_contacts+=sum(np.linalg.norm(lig[i])<2.9 for i in donors)
        elements+=els;xyz=np.vstack((xyz,lig))
    end=len(elements);elements,xyz=hydrate(elements,xyz,max(1,8-polar_contacts))
    # Include one outer-shell water as an explicit solvent candidate.
    outer=directions(100)*4.5
    o=max(outer,key=lambda t:np.linalg.norm(xyz-t,axis=1).min());u=o/np.linalg.norm(o);v=np.cross(u,[0,0,1]);v/=np.linalg.norm(v)
    elements+=['O','H','H'];xyz=np.vstack((xyz,o,o+.59*u+.759*v,o+.59*u-.759*v))
    dest.mkdir(parents=True,exist_ok=True)
    write(dest/'seed.xyz',elements,xyz,key)
    (dest/'model.json').write_text(json.dumps(dict(id=key,charge=charge,ligand_end=end,donors=groups,smiles=smiles,protons=hs),indent=2))

cache={}; report=[]
for r in rows:
    key=''
    try:
        hs=species(r['constant_label']);key=r['ligand_database_id']+'_L'+str(len(hs))+('_H'+'-'.join(map(str,hs)) if any(hs) else '')
        if key not in cache:
            try:build(r,hs,key);cache[key]='seed_ready'
            except (ValueError,RuntimeError) as e:cache[key]=str(e)
        status=cache[key]
    except ValueError as e:status=str(e)
    report.append({k:r[k] for k in ('ligand_database_id','ligand_name','constant_label','experiment_no','logk')}|dict(job=key,status=status))
with (root/'coverage.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=report[0]);w.writeheader();w.writerows(report)
print(Counter(cache.values()))
