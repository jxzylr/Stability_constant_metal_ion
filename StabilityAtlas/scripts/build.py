"""Build the offline atlas using only the three existing, screened datasets."""
from pathlib import Path
from collections import Counter,defaultdict
from decimal import Decimal
import sys,sqlite3,csv,json,re,gzip,hashlib,shutil,base64

out=Path(__file__).resolve().parents[1]
repo=Path(sys.argv[1] if len(sys.argv)>1 else out.parent)
j=Path(sys.argv[2] if len(sys.argv)>2 else repo/'JESS'/'results')
sys.path.insert(0,str(j/'scripts'))
from extract_jess import select,cas
sc=repo/'datasets/sc_database'
ni=repo/'datasets/nist46'
main='metals_aqueous_I_le_1.csv'
manifest={}
def read(f):
    op=gzip.open if f.suffix=='.gz' else open
    manifest[f.parent.name+'/'+f.name]=hashlib.sha256(f.read_bytes()).hexdigest()
    with op(f,'rt',encoding='utf-8-sig',newline='') as stream:
        yield from csv.DictReader(stream)
def export(name,rows):
    with open(out/name,'w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow([col[0] for col in rows.description])
        w.writerows(rows)
dbfile=out/'stability.sqlite'
if dbfile.exists():raise SystemExit('Move the existing database before rebuilding.')
db=sqlite3.connect(dbfile)
q=db.execute
db.executescript("""
pragma foreign_keys=on;
pragma cache_size=-170000;
pragma temp_store=memory;
CREATE TABLE Ligands(ligand_id TEXT PRIMARY KEY,name TEXT,formula TEXT,formula_source TEXT,sc_cas TEXT,parent_notation TEXT,
 nist_id TEXT,jess_symbol TEXT,binding_formula TEXT,binding_cas TEXT,parent_formula TEXT,parent_cas TEXT,
 aliases TEXT,match_status TEXT);
CREATE TABLE Metals(metal_id TEXT PRIMARY KEY,element TEXT,charge INTEGER);
CREATE TABLE Constants(uid TEXT PRIMARY KEY,ligand_id TEXT REFERENCES Ligands,metal_id TEXT REFERENCES Metals,
 family TEXT,constant_label TEXT,logk REAL,reported_logk TEXT,temperature_C TEXT,ionic_strength TEXT,unit TEXT,
 electrolyte TEXT,source TEXT,source_uids TEXT,source_count INTEGER,condition_id INTEGER,
 compare_status TEXT,ref_keys TEXT,jess_weights TEXT);
CREATE TABLE Bibliography(ref_key TEXT PRIMARY KEY,source TEXT,code TEXT,citation TEXT,pdf TEXT,page TEXT,scope TEXT);
CREATE TABLE Evidence(source_uid TEXT PRIMARY KEY,uid TEXT REFERENCES Constants,source TEXT,
 source_ligand TEXT,source_metal TEXT,source_label TEXT,source_type TEXT,definition TEXT,ref_key TEXT REFERENCES Bibliography,
 pdf TEXT,page TEXT,weight INTEGER,method TEXT);
CREATE TABLE Protonation(uid TEXT PRIMARY KEY,ligand_id TEXT REFERENCES Ligands,symbol TEXT,
 family TEXT,h_before INTEGER,h_after INTEGER,logk REAL,reported_logk TEXT,temperature_C TEXT,ionic_strength TEXT,
 unit TEXT,electrolyte TEXT,equation TEXT,weight INTEGER,technique TEXT,ref_id TEXT,pdf TEXT,page INTEGER,source_line TEXT,notes TEXT);
""")
def insert(table,row):
    q('INSERT INTO '+table+' VALUES ('+','.join('?'*len(row))+')',row)
def raw(table,rows):
    for i,r in enumerate(rows):
        if not i:
            q('CREATE TABLE '+table+' ('+','.join('"'+k+'" TEXT' for k in r)+')')
        insert(table,tuple(r.values()))
def family(s):
    if s=='K1':return 'K1'
    if re.fullmatch(r'K\d+',s):return '逐级 K₂ 及以上'
    if re.fullmatch(r'B\d+',s):return '累积 βₙ'
    if s.startswith('conditional:'):return '条件常数'
    if s.startswith('SC:'):return 'SC 特定反应'
    if s.startswith('JESS:'):return '质子耦合'
    if s.startswith('K('):return '质子耦合' if '=' in s else '指定配体加成'
    if re.match(r'B\(M\d+',s):return '多核累积'
    if s.startswith('B(M('):return '质子化配体累积'
    if s.startswith('B(MH-'):return '负氢计量累积'
    if s.startswith('B(MH'):return '含氢配合物累积'
    return '其他显式累积'
def charge(m):
    symbolic=re.fullmatch(r'[A-Z][a-z]?(\d*)\+',m)
    grouped=re.search(r'\((\d+)\+\)$',m)
    if symbolic:return int(symbolic[1] or 1)
    if grouped:return int(grouped[1])
    return None
def cond(x):
    s=x['constant_label']
    if s.startswith(('SC:','JESS:','conditional:')):return None,'专用定义'
    if not re.fullmatch(r'(?:[KB]\d+|[KB]\(M[MHL0-9()+\-=]+\))',s):return None,'需核对反应'
    if not re.fullmatch(r'-?\d+(?:\.\d+)?',x['temperature_C']):return None,'温度不定'
    salt=x['electrolyte']
    i=Decimal(x['ionic_strength'])
    if i==0 and salt in ('','none','Inf. Dilution'):salt='I=0'
    if salt in ('','none'):return None,'介质不明'
    u=x['unit']
    units='mol/kg' if 'mol/kg' in u else 'nonmolal'
    return (x['ligand_key'],s,Decimal(x['temperature_C']),i,salt,units),('单位待核' if 'unspecified' in u else '单位明确')

def scid(r):return 'SC:'+':'.join(r[k] for k in ('element','section','experiment_no','constant_no'))
def nid(r):return 'NIST:'+r['record_id']
def jid(r):return r['uid']
crossN=list(read(ni/'ligand_crosswalk.csv'))
crossJ=list(read(j/'ligand_crosswalk.csv'))
raw('NIST_Links',crossN)
raw('JESS_Links',crossJ)
jk={r['ligand_symbol']:r['ligand_key'] or 'JESS:'+r['ligand_symbol'] for r in crossJ}
nk={r['nist_ligand_id']:('SC:'+r['sc_ligand_id'] if r['sc_ligand_id'] else 'NIST:'+r['nist_ligand_id']) for r in crossN}
js=list(read(j/'ligands.csv'))
raw('JESS_Species',js)
byJ={jk[r['ligand_symbol']]:r for r in js}
byN={nk[r['nist_ligand_id']]:r for r in crossN}
byS=defaultdict(list)
for r in read(sc/main):
    t=(r['ligand_name'],r['chemical_formula'],cas(r['cas']),r['ligand_parent_notation'],r['ligand_description'])
    k='SC:'+r['ligand_database_id']
    if t not in byS[k]:byS[k].append(t)
dec={jk[r['ligand_symbol']]:r['decision'] for r in crossJ}
for k in sorted(set(byS)|set(byN)|set(byJ)):
    s=byS.get(k,[]);n=byN.get(k,{});v=byJ.get(k,{})
    name,form,reg,p,_=s[0] if s else ('','','','','')
    name=name or n.get('nist_name') or v['ligand_name']
    form=form or n.get('nist_formula') or v.get('binding_formula','')
    aliases=list(dict.fromkeys([a for z in s for a in (z[0],z[4])] + [n.get('nist_name',''),v.get('names',''),v.get('parent_names','')]))
    status=' | '.join(filter(None,['SC' if s else '',('NIST '+n['link']) if n else '',('JESS '+dec[k]) if v else '']))
    insert('Ligands',(k,name,form,k.split(':')[0],reg,p or n.get('nist_parent',''),n.get('nist_ligand_id',''),
        v.get('ligand_symbol',''),v.get('binding_formula',''),v.get('binding_cas',''),v.get('parent_formula',''),
        v.get('parent_cas',''),' | '.join(a for a in aliases if a and a!=name),status))
def ref(k,src,code='',citation='',pdf='',page='',scope='record'):
    q('INSERT OR IGNORE INTO Bibliography VALUES (?,?,?,?,?,?,?)',(k,src,code,citation,pdf,page,scope))
for r in read(j/'references.csv'):ref('JESS:'+r['ref_id'],'JESS',r['code'],r['citation'],r['pdf'],r['page'])
def pairs():
    for r in read(ni/'pair_bibliography.csv'):
        key='NIST:'+r['reference_id']
        ref(key,'NIST',r['code'],r['citation'],scope='ligand_metal_pair')
        yield dict(ligand_id=r['ligand_id'],metal_id=r['metal_id'],ref_key=key,source_not_used=r['source_not_used'])
raw('NIST_PairRefs',pairs())
print('Imported ligand and reference lists',flush=True)
src={};metal={};combined=list(read(j/'combined_unique_values.csv'))
for r in combined:
    m=r['metal_ion'];el=r['element']
    if m not in metal:
        metal[m]=el;insert('Metals',(m,el,charge(m)))
    assert metal[m]==el
    for u in r['source_uids'].split('|'):
        assert u not in src
        src[u]=r
ev=[];refmap=defaultdict(list);weights=defaultdict(list)
def originals(path,system,idfn):
    for r in read(path):
        u=idfn(r);x=src[u]
        assert x['metal_ion']==r['metal_ion'] and Decimal(x['logk'])==Decimal(r['logk']),u
        assert Decimal(x['ionic_strength'])==Decimal(r['ionic_strength'])
        pdf=page=method='';weight=key=None
        if system=='SC':
            l=r['ligand_database_id'];m=r['source_metal'];lk='SC:'+l
            d=r['reaction_or_source_notation'];pdf=r['source_pdf'];page=r['pdf_page'];method=r['method']
            if r['reference_code']:
                key='SC:'+r['reference_code'];ref(key,'SC',r['reference_code'],scope='record_code')
        elif system=='NIST':
            l=r['ligand_id'];m=r['metal_id'];lk=nk[l];d=r['quotient']
        else:
            l=r['ligand_symbol'];m=r['metal_symbol'];lk=jk[l];d=r['equation']
            pdf=r['pdf'];page=r['page'];method=r['technique'];weight=int(r['weight'])
            weights[x['uid']].append(str(weight))
            if r['ref_id']:key='JESS:'+r['ref_id']
        assert lk==x['ligand_key'],(u,lk,x['ligand_key'])
        if key and key not in refmap[x['uid']]:refmap[x['uid']].append(key)
        ev.append((u,x['uid'],system,l,m,r['constant_label'],r['constant_type'],d,key,pdf,page,weight,method))
        yield dict(source_uid=u,**r)
for path,system,fn in [(sc/main,'SC',scid),(ni/main,'NIST',nid),(j/main,'JESS',jid)]:
    raw('Raw_'+system,originals(path,system,fn))
groups={}
for x in combined:
    u=x['uid'];key,status=cond(x)
    gid=groups.setdefault(key,len(groups)+1) if key else None
    insert('Constants',(u,x['ligand_key'],x['metal_ion'],family(x['constant_label']),x['constant_label'],
      float(x['logk']),x['logk'],x['temperature_C'],x['ionic_strength'],x['unit'],x['electrolyte'],x['source'],
      x['source_uids'],int(x['count']),gid,status,'|'.join(refmap[u]),'|'.join(weights[u])))
db.executemany('INSERT INTO Evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)',ev)
assert len(ev)==len(src)==151627
del ev,src,combined,groups
print('Imported all constants and supporting records',flush=True)
# Exact matching of H_nL + mH = H_(n+m)L using explicitly listed primitive ligand symbols.
def h(n):return 'H+1' if n==1 else f'H+1({n})'
def protonated(s,n):return h(n)+'_'+s if n else s
reactions={}
for r in read(j/'reactions.csv.gz'):
    eq=r['equation']
    if eq.count(' = ')!=1:continue
    left,prod=eq.split(' = ')
    match=re.fullmatch(r'H\+1(?:\((\d+)\))?_(.+)',prod)
    if not match or match[2] not in jk:continue
    end=int(match[1] or 1);s=match[2]
    for start in range(end):
        change=end-start
        if sorted(left.split(' + '))==sorted([protonated(s,start),'H+1' if change==1 else f'{change}<H+1>']):
            reactions[r['reaction_id']]=(s,start,end,eq,r['note'])
            break
for x in read(j/'logK_audit.csv.gz'):
    if x['reaction_id'] not in reactions:continue
    s,a,b,eq,note=reactions[x['reaction_id']]
    notes=' '.join([note,x['entry_note']]).strip()
    if select({},int(x['weight']),x['electrolyte'],x['ionic_strength'],notes,x['value_suffix'])!='selected':continue
    kind='逐级质子化' if b-a==1 else ('累积质子化' if a==0 else '多步质子化')
    insert('Protonation',(x['uid'],jk[s],s,kind,a,b,float(x['logk']),x['logk'],x['temperature_C'],
      x['ionic_strength'],x['unit'],x['electrolyte'],eq,int(x['weight']),x['technique'],x['ref_id'],
      x['pdf'],int(x['page']),x['source_line'],notes))
db.commit()
print('Protonation rows',q('SELECT count(*) FROM Protonation').fetchone(),flush=True)
(out/'inputs.json').write_text(json.dumps(manifest,indent=2))
shutil.copyfile(j/'03-Licence copyright and disclaimer.pdf',out/'03-Licence copyright and disclaimer.pdf')
import finish
finish.publish(out,db)
