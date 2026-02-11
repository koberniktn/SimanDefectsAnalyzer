from pathlib import Path
from pymatgen.core import Composition
from pymatgen.io.vasp import Vasprun
from doped.chemical_potentials import CompetingPhasesAnalyzer

from pymatgen.analysis.chempot_diagram import ChemicalPotentialDiagram
from pymatgen.analysis.phase_diagram import PDEntry, PhaseDiagram
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import SETTINGS, Composition, Element, Structure

import gas_energy_corrections as gec
from pymatgen.analysis.phase_diagram import PDEntry, PhaseDiagram
import copy


def _find_vaspruns(base_dir, subfolder="vasp_std"):
    base = Path(base_dir)
    return sorted(base.glob(f"*/{subfolder}/vasprun.xml*"))


def elemental_energies_from_entries(composition, entries):
    cpa = CompetingPhasesAnalyzer.__new__(CompetingPhasesAnalyzer)
    cpa.composition = Composition(composition)
    cpa.elements = [c.symbol for c in cpa.composition.elements]
    cpa.extrinsic_elements = []
    cpa._from_entries(entries, check_compatibility=False)
    return cpa


def replace_energy(entry, new_energy):
    """
    Возвращает новый ComputedStructureEntry, полностью идентичный исходному,
    но с заменённым значением энергии (new_energy, в eV).
    """

    from pymatgen.entries.computed_entries import ComputedStructureEntry
    
    d = entry.as_dict()
    d["energy"] = new_energy
    return ComputedStructureEntry.from_dict(d)


def elemental_energies_from_folder(composition, base_dir, gases, subfolder="vasp_std"):
    if gases:
        for i in range(len(gases)):
            gases[i] = Composition(gases[i])

    vasprun_paths = _find_vaspruns(base_dir, subfolder=subfolder)
    reference_energies = {}
    entries = []
    for path in vasprun_paths:
        vr = Vasprun(path, parse_dos=False, parse_eigen=False)

        entry = vr.get_computed_entry(inc_structure=True)

        if entry._composition in gases:
            if entry._composition.formula == 'H2':
                G, dH, S = gec.H2(300, c2ev=1, P=1)
            if entry._composition.formula == 'N2':
                G, dH, S = gec.N2(300, c2ev=1, P=1)
            
            new_energy = vr.final_energy + gec.ZPE_for_molecule(molecule=entry._composition.formula) + G
            entry = replace_energy(entry, new_energy)
            reference_energies[entry._composition.formula] = vr.final_energy
            

        # if entry._composition == Composition("H2"):
        #     G, dH, S = gec.H2(300, c2ev=1, P=1)
        #     new_energy = vr.final_energy + gec.ZPE_for_molecule(molecule='H2') + G
        #     entry = replace_energy(entry, new_energy)
        #     reference_energies['H2'] = vr.final_energy

        # if entry._composition == Composition("N2"):
        #     G, dH, S = gec.N2(300, c2ev=1, P=1)
        #     new_energy = vr.final_energy + gec.ZPE_for_molecule(molecule='N2') + G
        #     entry = replace_energy(entry, new_energy)
        #     reference_energies['N2'] = vr.final_energy

        entries.append(entry)
    return elemental_energies_from_entries(composition, entries), reference_energies


def calc_manual_chempots(composition, base_dir='input_phase_folder', gases=['H2', 'N2']):
    cpa, reference_energies = elemental_energies_from_folder(composition, base_dir, gases)

    phase_diagram = PhaseDiagram(
            cpa.entries,
            list(map(Element, cpa.composition.elements)),
        )

    res_chempot = phase_diagram.get_all_chempots(cpa.composition.reduced_composition)

    for key, val in res_chempot.items():
        val_copy = copy.deepcopy(val)
        for element, mu in val_copy.items():
            val[element.name] = round(mu, 5)
            del val[element]

    el_ref = {}
    pd = cpa.intrinsic_phase_diagram 
    for el, ref_entry in pd.el_refs.items():
        el_ref[el.name] = round(ref_entry.energy_per_atom, 5)
    
    for gas in gases:
        el_ref[gas.replace('2', '')] = round(reference_energies[gas] / 2, 5)

    # el_ref['N'] = round(reference_energies['N2'] / 2, 5)
    # el_ref['H'] = round(reference_energies['H2'] / 2, 5)

    reletive_chem_pots = copy.deepcopy(res_chempot)
    for key, val in reletive_chem_pots.items():
        for element, mu in val.items():
            val[element] = round(val[element] - el_ref[element], 5)

    manual_chempot = {'limits': res_chempot,
    'elemental_refs': el_ref,
    'limits_wrt_el_refs': reletive_chem_pots}

    return manual_chempot 