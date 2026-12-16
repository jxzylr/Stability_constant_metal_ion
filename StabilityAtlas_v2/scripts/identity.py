"""Find ligand aliases while keeping the reference form L and original records explicit."""
import sqlite3,re,csv,unicodedata,itertools,hashlib,json
from collections import Counter,defaultdict
from decimal import Decimal
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def get(db,table,key):
    return {r[key]:dict(r) for r in db.execute('SELECT * FROM '+table)}
def formula(s):
    if not re.fullmatch(r'(?:[A-Z][a-z]?\d*)+',s):return ''
    atoms=Counter()
    for a,n in re.findall(r'([A-Z][a-z]?)(\d*)',s):
        atoms[a]+=int(n or 1)
    return ''.join(a+(str(n) if n!=1 else '') for a,n in sorted(atoms.items()))

def clean(s):
    s=unicodedata.normalize('NFKC',s).replace('’',"'").replace('′',"'").replace('"',"''")
    s=re.sub('[‐‑‒–−]','-',s)
    for a,b in zip('αβγδ','alpha beta gamma delta'.split()):s=s.replace(a,b)
    return re.sub(r'\s+','',s).lower()

def synonyms(s):
    yield s
    yield from s.split(';')
    for x in s.split(';'):
        if ', ' in x and not re.search(r', \d',x):yield from x.split(', ')
        m=re.fullmatch(r'(.+?)\s+\(([^()]{3,})\)',x.strip())
        if m:
            yield m[1]
            if not re.search(r'\b(?:[DL]|DL|cis|trans|rac|meso|allo|R|S)[- ,]|\([+-]\)',x,re.I):yield m[2]

def norm(s):
    s=clean(s)
    # Do not discard locants, primes or stereo information.
    return s.replace('ethanoicacid','aceticacid').replace('propionicacid','propanoicacid')

def cas_valid(s):
    if not re.fullmatch(r'\d{2,7}-\d\d-\d',s):return False
    t=s.replace('-','')
    return sum((i+1)*int(x) for i,x in enumerate(t[-2::-1]))%10==int(t[-1])

def tag(k):return k.replace('SC:','s').replace('NIST:','n').replace('JESS:','j')
def expand(s):return {'s':'SC:','n':'NIST:','j':'JESS:'}[s[0]]+s[1:]
RESTORED={'SC:349':'H4L','SC:447':'L','SC:1339':'H4L','SC:2123':'HL','SC:3107':'L',
          'SC:4303':'L','SC:4804':'L','SC:5246':'H3L'}
class Registry:
 def __init__(self,db):
    db.row_factory=sqlite3.Row
    self.db=db
    L=self.L=get(db,'Ligands','ligand_id')
    J=self.J=get(db,'JESS_Species','ligand_symbol')
    N=self.N=get(db,'NIST_Links','nist_ligand_id')
    self.jlinks=get(db,'JESS_Links','ligand_symbol')
    self.count={k:n for k,n in db.execute('select ligand_id,count(*) from Constants group by 1')}
    self.F={};self.names={};self.regs={};self.pairs=defaultdict(set)
    self.title={};self.conf=defaultdict(set)
    registry=defaultdict(set);aliases=defaultdict(set)
    for k,x in L.items():
        s=x['jess_symbol'];v=J.get(s,{})
        f=x['formula'];p=x['parent_notation']
        if k.startswith('JESS:'):
            f=x['parent_formula'];n=-int(v['ligand_charge'])
            p='L' if n==0 else 'HL' if n==1 else 'H'+str(n)+'L'
        if k in RESTORED:
            assert p=='not_reported' and x['aliases'].split(' | ')[0].rstrip().endswith(' '+RESTORED[k])
            p=RESTORED[k]
        self.F[k]=(formula(f),p)
        self.title[k]= (v.get('parent_names','').split(';')[0] or x['name']) if k.startswith('JESS:') else x['name']
        names=[self.title[k],x['name'],v.get('parent_names',''),N.get(x['nist_id'],{}).get('nist_name','')]
        if k.startswith('SC:'):names.append(x['aliases'].split(' | ')[0].split(';')[0])
        self.names[k]={norm(a) for text in names for a in synonyms(text) if len(norm(a))>=3 and re.search('[A-Za-z]',a)}
        self.regs[k]={r for r in (x['sc_cas'],x['parent_cas']) if r}
        assert all(cas_valid(r) for r in self.regs[k])
        for a in self.regs[k]:registry[a].add(k)
        for a in self.names[k]:aliases[a].add(k)
    for kind,d in [('cas',registry),('name',aliases)]:
        for value,ids in d.items():
            for a,b in itertools.combinations(sorted(ids),2):
                self.pairs[a,b].add(kind)
                if kind=='cas' and max(Counter(i.split(':')[0] for i in ids).values())>1:
                    self.conf[a].add(value);self.conf[b].add(value)
    for s,v in self.jlinks.items():
        k='JESS:'+s
        if k not in L:continue
        for t in filter(None,v['candidates'].split('|')):
            self.pairs[tuple(sorted((k,t)))].add('prior_'+v['decision'])
    # Coincident measurements only rank the manual review queue. Never use alone for a merge.
    sig=defaultdict(set);self.hits=Counter();self.metals=defaultdict(set)
    for k,m,s,t,i,v in db.execute('select ligand_id,metal_id,constant_label,temperature_C,ionic_strength,reported_logk from Constants'):
        if self.F[k][0] and re.fullmatch(r'-?\d+(\.\d+)?',t):
            sig[m,s,Decimal(t),Decimal(i),Decimal(v)].add(k)
    for (m,*rest),ks in sig.items():
        for pair in itertools.combinations(sorted(ks),2):
            self.hits[pair]+=1;self.metals[pair].add(m)
    for pair,n in self.hits.items():
        a,b=pair
        if self.F[a]==self.F[b] and n>=2 and len(self.metals[pair])>=2:
            self.pairs[pair].add('profile')
 def compatible(self,a,b):
    f,p=self.F[a]
    return bool(f and re.fullmatch('H[0-9]*L|L',p) and self.F[b]==(f,p))
 def describe(self,a,b):
    return ' '.join([tag(a),tag(b),str(self.hits[tuple(sorted([a,b]))]),self.title[a][:50],'/',
                     self.title[b][:50],str(sorted(self.regs[a]|self.regs[b]))])
# Explicit correspondences after comparison of names, positional labels, source registry
# and stoichiometry. Each group is checked again against F and all available parent CAS.
CURATED={
'核对 L 型氨基酸名与登记号或原库别名':"""
n5761 s86
n5802 s21
n5804 s22
n5765 s43
n5898 s1
n5930 s44
n5856 s96
n5863 s42
n5828 s49
n5777 s2
n5907 s3
n5767 s424
n5843 s17
n5829 s48
n5766 s47
n5887 s41
n5819 s4
n5844 s18
n5886 jOrn-1
n8953 jMalic-2
""",
'核对母体名称、取代位置及已有登记与立体标记':"""
s349 jEGTA-4 n6342
s447 jTriEtOlAm n7285
s2379 jDiEtThiourea n10009
s7412 jNAcHistamine n7856
s6100 jDTTAP-5 n6358
s5602 n6339
s694 jTTHA-6
s1655 jMeEDTA-4
s920 jHexMDTA-4 n6315
s1323 jPen-2
s1742 jdlBDTA-4
s2436 jEDDAbisMePhos-6
s84 jSmc-1 n5861
s53 jAlaAla-1 n6424
s55 jAlaGly-1 n6403
s56 jGlyAla-1 n6375
s255 jGlyLeu-1 n6382
s829 jGlyPhe-1
s2331 jGlySar-1
s74 jGlyGlyHis-1 n6575
s6981 jAlaPhe-1
s280 jGlyGlu-2
s1593 s5077
""",
'核对同义名、连接位置与母体定义':"""
n9153 n9156
s2036 j3OHMePyridine
s369 j35DiMePyrazole
s1901 j12PhenDTA-4 n6751
s2394 j12PhenDioxDiacet-2 n8985
s125 jNN'DiMeEtDiAm
s2748 j2(2AmEt)pyridine
s2661 jNNDiMeEtDiAm
s1258 j2PyridAldox-1
s2129 jGlyphosine-5
s3115 jN2AmEtMorpholine
s289 jFumaric-2
s3388 n6309
s1986 n8341
s1101 n5985 jEDDG-4
s2676 n9448
s438 n9015
s425 n6736
s2854 n8897
s1018 j[13]N4:Acet*4-4
s266 n6030 jDiMeEDDA-2
s6908 n6286 j11DiMeEDTA-4
s71 j[Pent]11DiCOO-2
s839 n8952
s119 j12BisCOOMeAmEthan-2
s3917 n6224
s1880 jN6Me2PyridMeAsp-2
s6514 n6081 j[12]N3:Acet*3-3
s1920 n6291 jmDiPhenEDTA-4
s2526 n9024 jThioBisEtThioAcet-2
s1308 n7161 jNMeEtDiAm
s122 j2MeImidazole n7800
s3094 j2OHMePyridine n7984
s382 jThiazole n7764
s1484 jPyridazine
s2384 n9126 jMeDiPhos-4
s421 n8653 j2OH2EtButan-1
s1215 n7010 j1Am3ThiaBu
s2433 n6193 jNPhosMeIDA-4
s353 n7803 j4MeImidazole
s354 n7796 j1MeImidazole
s1307 n7162 jNEtEtDiAm
s29 n8721 jMeoxAcet-1
s4225 n8630 jPhosAcet-3
s922 jTetMDTA-4
s816 jMeMalon-2
s4537 jEDDM-4
s3612 j2OH2MeButan-1
s93 n8955
s2461 n5862
s3315 n7348 jPenten
s2425 n6367
s1850 j222Dpa
jTriMDTA-4 n6311
""",
}
# Unsafe name intersections and shorthand collisions.
HOLD=set('s5392 s5974 s5977 n6187 jEpinephrine-2 jCysOMe-1 j1MeHis-1 j3MeHis-1 jamMeHis-1 j[12]225N3 j[13]226N3 jN2OHPrIDA-2 n6160 jNCOOMeSer-2 j2MeNTA-3 jEHPG-4 j2AmMePyridine jMandelic-1 jLactic-1 jSiH2O4-2'.split())
def prep(reg):
    accepted={}
    for reason,lines in CURATED.items():
        for line in lines.strip().splitlines():
            parts=[expand(x) for x in line.split()]
            for a,b in itertools.combinations(parts,2):
                assert reg.compatible(a,b) and len(reg.regs[a]|reg.regs[b])<=1,(a,b,reg.F[a],reg.F[b],reg.regs[a],reg.regs[b])
                pair=tuple(sorted([a,b]))
                accepted[pair]=reason
                reg.pairs[pair].add('curated')
    return accepted

def sources(reg,k):
    v=reg.L[k]
    return set(([k] if k.startswith('SC:') else [])+(['NIST:'+v['nist_id']] if v['nist_id'] else [])+(['JESS:'+v['jess_symbol']] if v['jess_symbol'] else []))
def st(s):
    return re.findall(r'(?<![a-zA-Z])(?:[DLRS]|DL|LD|cis|trans|rac|meso|allo|erythro|threo)[- ,)]|\([+\-±]\)',s)
def evaluate(reg,a,b):
    if not reg.compatible(a,b):
        return '',('母体分子式缺失或不符' if not reg.F[a][0] or reg.F[a][0]!=reg.F[b][0] else '配位基准或质子数不一致')
    if len(reg.regs[a]|reg.regs[b])>1:return '','登记号冲突'
    if {tag(a),tag(b)} & HOLD:return '','异构体、简称或命名需核对'
    if reg.conf[a] or reg.conf[b]:return '','登记号有多个归属'
    names=reg.names[a]&reg.names[b]
    if not names:return '','缺少独立名称证据'
    x,y=reg.title[a],reg.title[b]
    if norm(x)==norm(y) and len(norm(x))>=6:return '同名、分子式与配位基准一致',''
    if st(x) or st(y):
        if not any(len(n)>=10 and re.search(r'(^|[^a-z])(?:d|l|dl|cis|trans|meso|rac|erythro|threo)-',n) for n in names):
            return '','立体标记待核'
    if reg.regs[a]&reg.regs[b] and max(map(len,names))>=6:return '母体 CAS、名称、分子式与配位基准一致',''
    if max(map(len,names))<9:return '','短别名待核'
    if all(n.startswith('[') and ']ane' in n for n in names):return '','环位置待核'
    return '完整别名、分子式与配位基准一致',''

def resolve(reg):
    manual=prep(reg)
    assign={};groups={k:{k} for k in reg.L};reason={}
    def join(a,b):
        ids=groups[a]|groups[b]
        for x in ids:groups[x]=ids
    for (a,b),r in manual.items():join(a,b);assign[a,b]=r
    adj=defaultdict(set)
    for (a,b),ev in reg.pairs.items():
        if (a,b) in manual:continue
        allow,deny=evaluate(reg,a,b)
        if allow:
            adj[a].add(b);adj[b].add(a)
            assign[a,b]=allow
        else:reason[a,b]=deny
    for a in list(adj):
        pending=[a];region=set()
        while pending:
            k=pending.pop()
            if k in region:continue
            region.add(k);pending.extend((groups[k]|adj[k])-region)
        src=defaultdict(set)
        for k in region:
            for sid in sources(reg,k):src[sid.split(':')[0]].add(k)
        same=any(len({tuple(sorted(groups[z])) for z in g})>1 for g in src.values())
        multiple=len(set.union(*(reg.regs[k] for k in region)))>1
        if multiple or same:
            for p1,p2 in itertools.combinations(sorted(region),2):
                if (p1,p2) in assign and (p1,p2) not in manual:
                    reason[p1,p2]='候选簇多重归属或登记号冲突';del assign[p1,p2]
        else:
            for k in region:join(a,k)
    return groups,assign,reason
