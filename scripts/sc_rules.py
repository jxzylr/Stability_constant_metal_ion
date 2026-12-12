"""Common selection, reaction and output rules for SC-Database reports."""
import re

def environment(e):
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
    m=re.fullmatch(r'B\('+metal+r'(\d*)(H(-?\d+)?)?L(\d*)\)',label)
    if m:
        h=0
        if m[2]:
            h=int(m[3] or 1)
        nlig=int(m[4] or 1)
        spec='L' if h==0 else ('HL' if h==1 else f'H{h}L')
        proton_state=spec if nlig==1 else f'complex H{h}L{nlig}; per-ligand proton distribution unspecified'
        return 'cumulative_explicit_complex',proton_state,'Source notation: '+label,spec,h
    return None

def main_row(e, c, cl, metal_ion):
    kind,proton,reaction,species,h=cl
    if e['parent'] in ('not_reported','HHL','10L','15L','HnL'):
        proton += ' (source L/parent definition missing or nonstandard; check PDF)'
    cas=e['cas']
    cas_check='not_reported'
    if cas:
        digits=cas.replace('-','')
        cas_check='checksum_valid' if sum(int(v)*i for i,v in enumerate(reversed(digits[:-1]),1))%10==int(digits[-1]) else 'source_CAS_checksum_invalid'
    conditional=bool(re.search(r'conditional constants|in terms of total',e['notes'],re.I))
    if conditional: proton='total analytical ligand pool; individual protonation unspecified'
    return {
        'metal_ion':metal_ion, 'ligand_name':e['ligand_name'],
        'chemical_formula':e['formula'],'cas':cas if cas_check=='checksum_valid' else '', 'source_cas':cas,'protonation_state':proton.strip(),
        'logk':c['logk'],'constant_type':kind,'constant_basis':'conditional_total_ligand' if conditional else 'source_definition', 'cas_validation':cas_check,'constant_label':c['label'],
        'reaction_or_source_notation':reaction,'ligand_parent_notation':e['parent'],
        'proton_count_relative_to_L':h,'proton_count_basis':'total_in_complex' if kind=='cumulative_explicit_complex' else 'per_added_ligand', 'formula_basis':'verbatim_PDF_ligand_header',
        'cas_basis':'verbatim_PDF_parent_entry_not_necessarily_binding_ion' if e['cas'] else 'not_reported',
        'ionic_strength':float(e['concentration'].rstrip('Mm')),
        'ionic_strength_unit':'mol/kg (notes)' if re.search(r'\b0\.\d+\s+m[ .]',e['notes']) else 'mol/L_or_source_unspecified',
        'source_concentration':e['concentration'],'aqueous_evidence':e['aqueous_basis'],
        'medium':e['medium'],'temperature':e['temperature'],'method':e['method'],'source_flags':e['flags'],
        'source_pdf':e['pdf'],'pdf_page':c['constant_page'],'experiment_no':e['experiment_no'],
        'database_record_id':e['record_id'],'ligand_database_id':e['ligand_id'],
        'reference_code':e['reference'],'ligand_description':e['ligand_description'],
        'experiment_notes':e['notes'],'source_constant_text':c['source_constant_text']}
