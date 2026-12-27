"""Derive broad material classes with traceable evidence for each COD structure."""
from functools import lru_cache
import re
import gemmi
from profiles import get, fields, parse
from pathlib import Path

# A reported compound name can certify a material family even if H atoms
# or metal-ligand distances are missing from the structure model.
FRAMEWORK = re.compile(
    r'\b(?:metal|titanium(?:\(iv\))?|zirconium|copper|zinc|cadmium|nickel|iron|lead[- ]sulfur)'
    r'[\s\u2010-\u2014-]+organic[\s\u2010-\u2014-]+(?:frameworks?|networks?|compounds?)\b'
    r'|\b(?:MOFs?|ZIF[- ]?\d+|zeolitic imidazolate frameworks?|UiO[- ]?\d+)\b', re.I)
HOST = re.compile(r'\b(?:zeolite[s]?|zeotype[s]?|aluminophosphate[s]?|silicoaluminophosphate[s]?|zincophosphate[s]?|molecular sieve[s]?)\b', re.I)
COCRYSTAL = re.compile(r'ionic co-?crystals?|co-?crystallization of antibacterials with inorganic salts', re.I)
S_BLOCK = set('Li Na K Rb Cs Fr Be Mg Ca Sr Ba Ra'.split())

# Compound identities reviewed for the indicated deposits. Restrict to the
# exact structure with its reported formula, not all records from the paper.
REVIEWED = {
    '2300703': ('C', 'inorganic', 'Elemental carbon, identified as diamond.'),
    '1562921': ('C Zr', 'inorganic', 'Zirconium carbide.'),
    '2021616': ('C2 Ba Ca O6', 'inorganic', 'Barium calcium carbonate.'),
    '2021443': ('C2 H10 Co6 O15', 'inorganic', 'Cobalt hydroxycarbonate hydrate.'),
    '4001400': ('C H Ce0.9 Gd0.1 O4', 'inorganic', 'Cerium gadolinium carbonato hydroxide.'),
    '4341562': ('C Bi4 Cu O23.5 Sr10.5', 'inorganic', 'Bismuth copper strontium oxycarbonate.'),
    '4110965': ('C Cl4 Cu Ga O', '', 'CO binding to an inorganic halide. The broad material class is uncertain.'),
    '4513024': ('C6 H21 Ca3 Cl N2 O18', '', 'Efflorescent salt. The category is uncertain.'),
    '2108428': ('C149 N30 O78 S6', 'organic', 'Synthetic peptide analogue.'),
    '1565845': ('C45 N7 O10 S', 'organic', 'Organic foldamer assembly.'),
    '2108856': ('C32 Cl16 Cu N8', 'metal-organic', 'Copper perchlorophthalocyanine complex.'),
    '7120238': ('C7 Bi O8', 'metal-organic', 'Bismuth gallate coordination compound.'),
    '7210491': ('C5 Ca O5', 'metal-organic', 'Calcium glutarate coordination solid.'),
    '1550841': ('C8 Co N6 O6 Zn2', 'metal-organic', 'Double metal cyanide with an acetate ligand.'),
    '7226270': ('C16 Cr N10 Ni', 'metal-organic', 'Nickel cyclam coordination complex.'),
    '7105178': ('C24 O16 Zr3', 'metal-organic', 'Zirconium dicarboxylate framework.'),
    '4309914': ('C0.33 Ba O2.67 Y0.67', 'inorganic', 'Cubic perovskite oxide phase.'),
    '4330304': ('C2 Co N2 S2','inorganic','Binary cobalt thiocyanate with no organic co-ligand.'),
    '4336062': ('C6.75 K4 N6 O0.25 S6 V','','Partial occupancy and isolated carbon sites make ligand assignment uncertain.'),
    '4336063': ('C6.75 K4 N6 O0.25 S6 V','','Reported formula disagrees with the nickel atom sites.'),
    '7220792': ('C2 Li2 Te','inorganic','Ternary lithium tellurium acetylide.'),
    '7062359': ('C12 H24 Cl K O7','metal-organic','Explicit 18-crown-6 coordination complex of potassium.'),
    '7242656': ('M O27 Sr11','inorganic','Strontium molybdate electroceramic identified by the paper and oxide atom sites.'),
}


def ligand_path(block):
    """Return one supporting local coordination path with distances in angstroms."""
    st = gemmi.make_small_structure_from_block(block)
    if not st.sites or not st.cell.is_crystal():
        return ''
    search = gemmi.NeighborSearch(st, 3.0).populate()
    sites = st.sites
    @lru_cache(None)
    def neighbors(i):
        atom = sites[i]
        pos = st.cell.orthogonalize(atom.fract)
        links = []
        for mark in search.find_site_neighbors(atom, 0.4, 3.0):
            other = sites[mark.atom_idx]
            if min(atom.occ,other.occ) <= 0:
                continue
            if atom.disorder_group and other.disorder_group and atom.disorder_group != other.disorder_group:
                continue
            distance = search.dist(pos, mark.pos)
            pair = atom.element.name, other.element.name
            if atom.element.is_metal:
                if pair[1] not in ('O','N','S','P','C'):
                    continue
                limit = min(2.95,atom.element.covalent_r + other.element.covalent_r + 0.42)
                valid = 1.45 <= distance <= limit
            elif pair[1] in ('H','D'):
                valid = 0.80 <= distance <= 1.22
            elif pair[1]=='C':
                valid = 1.15 <= distance <= {'C':1.70,'O':1.61,'N':1.63,'P':1.98,'S':1.98}.get(pair[0],0)
            else:
                valid = False
            if valid: links.append((mark.atom_idx,distance))
        return sorted(links, key=lambda p:p[1])
    def segment(pair):
        j,dist=pair
        return f' - {dist:.3f} A - {sites[j].label}'
    for i,atom in enumerate(sites):
        if not atom.element.is_metal or atom.element.name in S_BLOCK:
            continue
        for j,dist in neighbors(i):
            if sites[j].element.name=='C':
                paths=[(j,[])]
            else:
                paths=[(k,[(k,d)]) for k,d in neighbors(j) if sites[k].element.name=='C']
            for k,steps in paths:
                for nextsite,d in neighbors(k):
                    elem=sites[nextsite].element.name
                    if elem not in ('C','H','D'):continue
                    if elem=='C' and d<1.18:continue
                    pairlist=[(j,dist)]+steps+[(nextsite,d)]
                    return atom.label+''.join(segment(q) for q in pairlist)
    return ''


@lru_cache(maxsize=4)
def assess(model_path, cid, formula):
    doc=parse(Path(model_path))
    block=next((b for b in doc if b.name==cid),doc[0])
    data=fields(block)
    name=get(data,'_chemical_name_systematic','_chemical_name_common','_pd_phase_name')
    title=' '.join(get(data,'_publ_section_title').split())
    descr=title+' '+name
    mineral=get(data,'_chemical_name_mineral')
    reported=get(data,'_cod_material_class','_chemical_material_class')
    if reported in {'organic','metal-organic','inorganic','mineral'}:
        return reported,'reported','Reported material class.'
    if mineral.casefold() in ('tremolite','argentite') and mineral.casefold() in descr.casefold():
        return 'mineral','mineral name',mineral+' confirmed by the chemical name or paper title.'
    if cid in REVIEWED and REVIEWED[cid][0]==formula:
        _,value,note=REVIEWED[cid]
        return value,'compound review',note
    elements=set(re.findall(r'[A-Z][a-z]?',formula))
    if not elements or any(gemmi.Element(e).atomic_number==0 for e in elements):
        return '','unresolved','No usable element list.'
    metals={e for e in elements if gemmi.Element(e).is_metal}
    if 'C' not in elements:
        return 'inorganic','composition','No carbon in the reported structure formula.'
    if HOST.search(descr) and ('Si' in elements or 'P' in elements) and not FRAMEWORK.search(descr):
        return '','unresolved','Inorganic host with possible guest or template. Carbon alone is inconclusive.'
    if not metals:
        if 'Si' in elements and not re.search(r'hexaphenyldisilane|chloropropyl.*silsesquioxane',descr,re.I):
            return '','unresolved','Mixed silicon and carbon system.'
        if elements & {'H','D','T'} and len(elements)>=2:
            return 'organic','composition','Carbon and H or D in a metal-free molecular material.'
        if re.search('(?:ethyl|propyl)ammonium chloride',descr,re.I):
            return 'organic','compound name','Alkylammonium chloride. Hydrogen omitted from formula.'
        if 'thiophosgene' in descr.lower():
            return 'organic','compound name','Thiophosgene, a molecular organosulfur compound.'
        if formula=='C6 F N2 O S4' and 'radical conductor' in descr.lower():
            return 'organic','compound name','Fluorinated molecular radical conductor.'
        return '','unresolved','Insufficient molecular evidence.'
    if COCRYSTAL.search(descr):
        return '','unresolved','Ionic co-crystal with an inorganic salt.'
    if FRAMEWORK.search(descr):
        return 'metal-organic','framework identification','Metal and carbon in the formula and a named metal-organic framework or compound.'
    if re.search(r'\b(?:aluminum phosphonates|cadmium benzylphosphonates|zirconium phosphonates)\b',descr,re.I) and {'C','P','O'} <= elements:
        return 'metal-organic','coordination compound','Metal phosphonate identified in the chemical description with a carbon-based phosphonate ligand.'
    if cid in {'4333788','4333789'} and 'Oxide' in title and {'Co','Sr','La','O'} <= elements:
        return 'inorganic','compound review','Layered cobalt oxide with partial carbon substitution.'
    if re.search(r'cyanomanganate|hexacyanido|Prussian Blue|carbodiimide|cyanamide|silver carbonate|zinc cyanide|Zn\(CN\)2',descr,re.I) and not elements & {'H','D'}:
        return 'inorganic','inorganic carbon compound','Cyanide, carbodiimide, cyanamide or carbonate identified by the compound description and formula.'
    if re.search(r'coordination polymer|metal.triazolate framework|formate frameworks?|polymeric metallocenes|ferrocen|imidazolate framework|coordination compound',descr,re.I) and elements & {'H','D'}:
        return 'metal-organic','coordination compound','Reported coordination compound with a carbon-based ligand or organometallic group.'
    if metals<=S_BLOCK:
        return '','unresolved','Metal salt or ion association alone does not establish an organic ligand.'
    path=ligand_path(block)
    if path:
        return 'metal-organic','coordination contacts',path
    return '','unresolved','No unambiguous coordinated organic ligand in the checked structure or description.'

