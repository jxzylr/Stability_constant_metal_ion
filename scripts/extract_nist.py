"""Rebuild NIST SRD 46 tables from the checksum-pinned Hatada SQLite conversion."""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import html
import json
from pathlib import Path
import re
import sqlite3
import sys
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'datasets/nist46'
REV = '5188495b1eae8331291e33dd5ec2c2010f8c1b59'
URL = f'https://raw.githubusercontent.com/n-hatada/stability-constant-explorer/{REV}/NIST_SRD_46_ported.db'
SHA = '0a7c3cfe00e99b338b77076ed26c40882f7ac687bd33f1c2b7a16a3173486ec9'
SOURCE = 'NIST SRD 46 v8.0'
NONMETAL = {17, 23, 45, 48, 51, 54, 68, 89, 97, 111, 144}
METALLOID = {10, 11, 15, 66, 67, 69, 90, 98, 135, 167, 172, 182, 183}
# The prefix Pr in Pr2Sn denotes propyl, not praseodymium.
PREFIX = re.compile(r'^(?:Bu|Et|Me|Ph|Pr)\d*(?=[A-Z])')


def database(path):
    if not path.exists():
        with urllib.request.urlopen(URL, timeout=90) as response:
            data = response.read()
        if sha256(data).hexdigest() != SHA:
            raise ValueError("Unexpected upstream bytes")
        path.write_bytes(data)
    if sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Input checksum mismatch")
    db = sqlite3.connect(path.resolve().as_uri()+'?mode=ro&immutable=1', uri=True)
    db.execute("PRAGMA trusted_schema=OFF")
    assert db.execute("PRAGMA integrity_check").fetchone() == ('ok',)
    db.row_factory = sqlite3.Row
    return db


def write(name, rows):
    path = OUT/name
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)


def save(name, data):
    (OUT/name).write_text(json.dumps(data, indent=2, sort_keys=True, ensure_ascii=False)+'\n',
                          encoding='utf-8')


def plain(value):
    if value in (None, r'\N'):
        return ''
    value = re.sub(r'<sup>(.*?)</sup>', r'^\1', value)
    return html.unescape(re.sub(r'</?sub>', '', value)).strip()


def metal(mid, raw):
    species, _, charge = plain(raw).partition('^')
    if mid in NONMETAL:
        return '', species+charge, 'nonmetal'
    if mid in METALLOID:
        return {69:'Te', 90:'B', 98:'B', 135:'B'}.get(mid, species), species+charge, 'metalloid'
    if not re.fullmatch('[A-Z][a-z]?', species) and charge:
        charge = '('+('1' if charge in ('+','-') else '')+charge+')'
    element = re.match('[A-Z][a-z]?', PREFIX.sub('', species))[0]
    return element, species+charge, 'metal'


def factor(base, n):
    return '['+base+']'+('^'+str(n) if n > 1 else '')


def index(n):
    return str(n) if n > 1 else ''


def reactions():
    # Generate balanced patterns. Unknown quotients remain in the audit table.
    patterns = {}
    for m in range(1, 15):
        for n in range(1, 25):
            product = 'M'+index(m)+'L'+index(n)
            quotient = f'[{product}]/'+factor('M', m)+factor('L', n)
            if m > 1:
                patterns[quotient] = (f'B({product})', 'cumulative_polynuclear', 'L')
            elif n == 1:
                patterns[quotient] = ('K1', 'stepwise', 'L')
            else:
                patterns[quotient] = (f'B{n}', 'cumulative', 'L')
                patterns[f'[{product}]/[ML{index(n-1)}][L]'] = (f'K{n}', 'stepwise', 'L')
    for h in range(1, 10):
        hl = 'H'+index(h)+'L'
        patterns[f'[M{hl}]/[M][{hl}]'] = (f'K(M+{hl})', 'explicit_ligand_addition', hl)
        for n in range(1, 9):
            if n > 1:
                patterns[f'[M({hl}){n}]/[M]'+factor(hl,n)] = (
                    f'B(M({hl}){n})', 'cumulative_protonated_ligand', hl)
            prev = 'M' if n == 1 else 'ML'+index(n-1)
            for release in range(1,h+1):
                product = 'M'+('H'+index(h-release) if h>release else '')+'L'+index(n)
                quotient = f'[{product}]'+factor('H',release)+f'/[{prev}][{hl}]'
                patterns[quotient] = (f'K({prev}+{hl}={product}+{index(release)}H)',
                                      'proton_coupled_formation', hl)
    return patterns


REACTIONS = reactions()
SQL = """
 SELECT v.verkn_ligand_metalID rid, v.ligandenNr lid, v.metalNr mid, v.beta_definitionNr bid,
        v.temperature, v.ionicstrength, v.constant, v.error, v.footnoteNr fid,
        m.name_metal ion, l.name_ligand ligand, l.formula, l.figure_definition parent,
        b.name_beta_definition quotient, f.name_footnote note, s.name_solvent solvent
 FROM verkn_ligand_metal v
 LEFT JOIN metal m ON v.metalNr=m.metalID
 LEFT JOIN liganden l ON v.ligandenNr=l.ligandenID
 LEFT JOIN beta_definition b ON v.beta_definitionNr=b.beta_definitionID
 LEFT JOIN footnote f ON v.footnoteNr=f.footnoteID
 LEFT JOIN solvent s ON v.solventNr=s.solventID
 WHERE v.constanttypNr=3 ORDER BY rid
"""


def parse(r):
    element, ion, category = metal(r['mid'],r['ion'])
    quotient = plain(r['quotient'])
    label, kind, state = REACTIONS.get(quotient, ('','',''))
    value, note = r['constant'], plain(r['note'])
    electrolyte = re.search(r'([A-Z][A-Za-z0-9]*) used as background electrolyte\.', note)
    salt = electrolyte[1] if electrolyte else ''
    if r['fid'] in (22,23):
        salt = ''
    solvent = plain(r['solvent'])
    reason = ''
    if category=='nonmetal':
        reason = 'nonmetal_or_proton'
    elif r['ligand'] and re.search(r'[\t\r\n]', r['ligand']):
        reason = 'corrupt_ligand_field'
    elif not r['ligand'] or not quotient:
        reason = 'missing_ligand_or_definition'
    elif solvent!='H2O':
        reason = 'unconfirmed_water'
    elif not 0 <= float(r['ionicstrength']) <= 1:
        reason = 'ionic_strength_above_1'
    elif not label:
        reason = 'other_or_unresolved_reaction'
    elif not re.fullmatch(r'[+-]?\d+(?:\.\d+)?', value):
        reason = 'qualified_value'
    status = reason or ('selected' if category=='metal' else 'separate_metalloid')
    return dict(source=SOURCE, record_id=r['rid'], category=category, element=element,
                metal_ion=ion, metal_id=r['mid'], ligand_id=r['lid'], ligand_name=plain(r['ligand']),
                chemical_formula=plain(r['formula']), parent=plain(r['parent']),
                logk=value if not reason else '', constant_label=label, constant_type=kind,
                ligand_state=state, quotient=quotient, definition_id=r['bid'],
                temperature_C=r['temperature'], ionic_strength=r['ionicstrength'],
                ionic_strength_unit='mol/kg' if 'molal' in note.lower() else 'source_unspecified',
                solvent=solvent, electrolyte=salt, footnote_id='' if not note else r['fid'],
                footnote=note, source_error=r['error'], source_value=value, status=status)


def extract(db):
    all_rows = [parse(r) for r in db.execute(SQL)]
    assert len(all_rows)==60540
    metals = [r for r in all_rows if r['status']=='selected']
    k1 = [r for r in metals if r['constant_label']=='K1']
    extra = [r for r in all_rows if r['status']=='separate_metalloid']
    write('K_audit.csv', all_rows)
    write('metals_aqueous_I_le_1.csv', metals)
    write('metals_K1_only.csv', k1)
    write('metalloids_aqueous_I_le_1.csv', extra)
    groups = defaultdict(list)
    for r in metals:
        groups[r['element']].append(r)
    for element, rows in sorted(groups.items()):
        write('by_element/'+element+'.csv', rows)
    coverage = []
    for mid in sorted({r['metal_id'] for r in all_rows}):
        group = [r for r in all_rows if r['metal_id']==mid]
        chosen = [r for r in group if r['status']=='selected']
        coverage.append({k:group[0][k] for k in ('category','element','metal_ion','metal_id')} |
                        dict(source_K=len(group), selected_metal_rows=len(chosen),
                             K1=sum(r['constant_label']=='K1' for r in chosen),
                             ligands=len({r['ligand_id'] for r in chosen})))
    write('coverage.csv',coverage)
    # The primary bibliographic relation is keyed by ligand/metal, not by value.
    keys = {(r['ligand_id'],r['metal_id']) for r in metals}
    refs = [dict(r) for r in db.execute("""
      SELECT a.ligandenNr ligand_id, a.metalNr metal_id, a.literature_altNr reference_id,
             a.not_used source_not_used, b.literature_shortcut code, b.literature_alt citation
      FROM verkn_ligand_metal_literature a JOIN literature_alt b
        ON b.literature_altID=a.literature_altNr
      ORDER BY a.verkn_ligand_metal_literatureID""") if tuple(r)[:2] in keys]
    write('pair_bibliography.csv', refs)
    stats = dict(source=SOURCE, url=URL, sha256=SHA, source_K=len(all_rows),
                 selection=Counter(r['status'] for r in all_rows), selected_elements=len(groups),
                 selected_species=len({r['metal_id'] for r in metals}),
                 ligand_ids=len({r['ligand_id'] for r in metals}), K1=len(k1),
                 reaction_types=Counter(r['constant_type'] for r in metals),
                 bibliography_rows=len(refs))
    save('summary.json',stats)
    print(stats)


if __name__=='__main__':
    extract(database(Path(sys.argv[1]) if len(sys.argv)>1 else Path('NIST_SRD_46_ported.db')))
