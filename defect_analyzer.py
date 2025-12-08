class SimanDefectsAnalyzer():
    def __init__(self, st_name, api_key, 
                 energy_threshold_for_defects=1.5,
                 siman_config='/Users/irinabrodyagina/Desktop/defectes/simanrc.py',
                 phases_dir='phases/',
                 defects_dir='defects/'):
        import os
        
        self.st_name = st_name
        self.siman_config = siman_config
        self.api_key = api_key
        self.siman_dir_bulk = os.path.join(f'{self.st_name}/bulk','siman_calc')
        self.siman_dir_phases = os.path.join(f'{self.st_name}/{phases_dir}','siman_calc')
        self.siman_dir_defets = os.path.join(f'{self.st_name}/{defects_dir}','siman_calc')

        self.input_phases_folder = os.path.join(f'{self.st_name}/{phases_dir}','doped_input')
        self.input_defects_folder = os.path.join(f'{self.st_name}/{defects_dir}','doped_input')
        
        self.competing_phases = None
        self.main_phase = {}
        self.elements = None
        self.chempots = None
        self.defect_gen = None
        self.defect_parser = None
        self.thermo = None
        self.formation_energy = None
        self.sevennet_formation_energy_df  = None
        self.energy_threshold_for_defects = energy_threshold_for_defects # eV

        self.frenkel_defects = None
        self.schottky_defects = None

        self.dp = None #DefectParser object

        self.calculated_defects = []
        self.satisfying_defects = [] #satisfying the energy_treshhold_for_defects
        self.defects_for_calc = [] #can set manualy or define by update_defects_for_calc(self)
        self.best_defects = []

        self.defects_for_relax_checker = []
        self.defects_for_sp_checker = []
        self.phases_for_checker = []
        self.calculated_phases = []

        self.dielectric = None
        self.dielectric_filename = ''

        self.primitive_bulk_dos_filename = ''
        self.supercell_bulk_sp_filename = ''

        self.elements_ionic_radius = {}


    def siman_runner(self, base_dir, setlist, structures_dict):
        from siman.calc_manage import add_loop
        from siman.set_functions import read_vasp_sets
        import project_sets
        from siman.database import read_database
        from siman.header import _update_configuration
        import os

        _update_configuration(self.siman_config)
        read_database()
        read_vasp_sets(project_sets.user_vasp_sets, override_global = 0)

        from siman import header
        header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        if not os.path.exists(base_dir):
            os.makedirs(base_dir)

        for calc_name, st_dict in structures_dict.items():
            folder = f'{base_dir}/{calc_name}'

            try:    
                add_loop(calc_name, setlist=setlist, verlist=1, params={**st_dict['params']}, 
                            input_st=st_dict['st_siman'], it_folder=folder, savefile='xocl', run=2)
                    
            except Exception as e:
                print(f"Error {e}")
        

    @staticmethod     
    def expand_chemical_formula(formula):
        """
        Раскрывает скобки в химической формуле.
        Например: Li(H3N)4 → LiH12N4
        """
        import re

        def expand_match(match):
            content = match.group(1) 
            multiplier = match.group(2)
            
            if multiplier:
                multiplier = int(multiplier)
            else:
                multiplier = 1
            
            elements = re.findall(r'([A-Z][a-z]*)(\d*)', content)
            
            expanded = ''
            for element, count in elements:
                if count:
                    new_count = int(count) * multiplier
                else:
                    new_count = multiplier
                expanded += f"{element}{new_count}"
            
            return expanded
        
        while True:
            new_formula = re.sub(r'\(([^()]+)\)(\d*)', expand_match, formula)
            if new_formula == formula:
                break
            formula = new_formula
        
        return formula

    
    def define_competing_phases(self):
        from doped.chemical_potentials import CompetingPhases
        self.competing_phases = CompetingPhases(self.st_name, api_key=self.api_key)

    
    def calc_competing_phases(self, setlist='sp'):
        from siman.core.structure import Structure

        if not self.competing_phases:
            self.define_competing_phases()

        structures_dict = {}

        for entry in self.competing_phases.entries:
            formula = entry.composition.reduced_formula
            if '(' in formula:
                formula = SimanDefectsAnalyzer.expand_chemical_formula(formula)

            st_pymatgen = entry.structure

            st_siman = Structure()                           
            st_siman = st_siman.update_from_pymatgen(st_pymatgen) 

            mp_id = entry.data['material_id']
            calc_name = f'{formula}_{mp_id}'
            
            structures_dict[calc_name] = {'st_siman': st_siman, 'params':{}}

            self.phases_for_checker.append(calc_name)

        self.siman_runner(base_dir=self.siman_dir_phases, setlist=setlist, structures_dict=structures_dict)
    

    def calc_bulk_dos(self, settype, setlist):
        # from siman.core.structure import Structure

        structures_dict = {}

        calc_name = f'{self.st_name}_bulk'

        if settype == 'sp':     
            # st_pymatgen = self.defect_gen.bulk_supercell
            # st_siman = Structure()                           
            # st_siman = st_siman.update_from_pymatgen(st_pymatgen) 
            st_siman = self.main_phase['siman_structure'].get_primitive_cell() # по комментам в doped нужен dos примитивной
            # проверила - от того примитивная ячейка или суперячейка в dos, результат sevennent_farmation_energies не меняется
            structures_dict[calc_name] = {'st_siman': st_siman, 'params':{}}
            self.siman_runner(base_dir=self.siman_dir_bulk, setlist=setlist, structures_dict=structures_dict)

        if settype == 'dos':
            from siman.calc_manage import res_loop
            from siman import header
            from siman.header import _update_configuration

            _update_configuration(self.siman_config)

            header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
            header.PATH2SHELVE_DBSUP = f'{self.siman_dir_bulk}/calc.gdbm3'
            header.PATH2SHELVE_DB = f'{self.siman_dir_bulk}/only_calc.gdbm3'
            
            res_loop(calc_name,'sp',1)
            calc = header.db[calc_name + '.sp.1']
            calc.get_file('CHGCAR',  nametype='asoutcar')
            calc.get_file('vasprun.xml',  nametype='asoutcar')
            
            calc.run(setlist, add = 1, iopt = 'full_chg_nscf', cluster = 'razor128', 
                params = {'upload_parent_chgcar':1}, input_st=calc.end, savefile='xocl', run=2)

    
    def update_defects_for_calc(self):
        self.defects_for_calc = []

        if not self.satisfying_defects:
            print('satisfying defects list is empty')
            
        bulk_charged = [f'{self.st_name}_clean_+1', f'{self.st_name}_clean_-1']
        all_defects = self.satisfying_defects + bulk_charged
        
        if self.frenkel_defects:
            for key, value in self.frenkel_defects.items():
                if value:
                    all_defects += [key]
                        
        if self.schottky_defects:
            for key, value in self.schottky_defects.items():
                if value:
                    all_defects += [key]

        self.defects_for_calc = list(set(all_defects) - set(self.calculated_defects) - set(self.defects_for_relax_checker))
        

    def calc_defects(self, settype='relax', setlist='relax_new', setlist_for_check='relax_new', defects_for_calc=[]):
        from siman.core.structure import Structure 
        
        if settype=='relax':

            if defects_for_calc:
                print('WARNING: You use manual list of defects')
                self.defects_for_calc = defects_for_calc

            if not self.defects_for_calc:
                print('defects_for_calc is empty')
                return None
            
            structures_dict = {}

            for entry_name, entry in self.defect_gen.defect_entries.items():
                if entry_name in self.defects_for_calc:
                    st_siman = Structure()
                    structures_dict[entry_name] = {'st_siman': st_siman.update_from_pymatgen(entry.defect_supercell), 'params':{'charge': entry.charge_state}}
                    # uncharged_defect_name = '_'.join(entry_name.split('_')[:-1]) + '_0'
                    # relaxed_st = self.defect_gen.defect_entries[uncharged_defect_name].defect.relaxed_structure
                    # structures_dict[entry_name] = {'st_siman': relaxed_st, 'params':{'charge': entry.charge_state}}
                    self.defects_for_relax_checker.append(entry_name)
                    
            # charged bulk defects
            st_siman = Structure()
            entry_name = f'{self.st_name}_clean'
            relaxed_st = st_siman.update_from_pymatgen(self.defect_gen.bulk_supercell) #._properties['relaxed_structure']
            for charge in ['+1', '-1']:
                def_name = entry_name + f'_{charge}'
                if def_name in self.defects_for_calc:
                    structures_dict[def_name] = {'st_siman': relaxed_st, 'params':{'charge': float(charge)}}
                    self.defects_for_relax_checker.append(def_name)                

            for compl_defects in [self.frenkel_defects, self.schottky_defects]:
                    for key, value in compl_defects.items():
                        if value:
                            if key in self.defects_for_calc:
                                st_siman = Structure()
                                structures_dict[key] = {'st_siman': st_siman.update_from_pymatgen(value), 'params':{}}
                                self.defects_for_relax_checker.append(key)
            
            bulk_supercell_name = f'{self.st_name}_bulk_supercell'
            if bulk_supercell_name not in self.calculated_defects:
                st_pymatgen = self.defect_gen.bulk_supercell
                st_siman = Structure()                           
                structures_dict[bulk_supercell_name] = {'st_siman': st_siman.update_from_pymatgen(st_pymatgen), 'params':{}}
                self.defects_for_relax_checker.append(bulk_supercell_name)

            self.siman_runner(base_dir=self.siman_dir_defets, setlist=setlist, structures_dict=structures_dict)

        elif settype=='sp':
            calculated_structures = self.siman_checker(base_dir=self.siman_dir_defets, setlist=setlist_for_check, structures_list=self.defects_for_relax_checker)
            
            if calculated_structures:
                self.defects_for_relax_checker = list(set(self.defects_for_relax_checker) - set(calculated_structures))

                from siman import header
                from siman.database import read_database
                read_database()

                structures_dict = {}
                for calc_name in calculated_structures:
                    calc = header.db[calc_name + '.relax_new.1']

                    if 'charge' in calc.__dict__['params']:
                        charge = calc.__dict__['params']['charge']
                    else:
                        charge = 0

                    structures_dict[calc_name] = {'st_siman': calc.end, 'params':{'charge': float(charge)}}
                    self.defects_for_sp_checker.append(calc_name)
                
                self.siman_runner(base_dir=self.siman_dir_defets, setlist=setlist, structures_dict=structures_dict)


    def siman_checker(self, base_dir, setlist, structures_list, required_files=None):
        from siman.calc_manage import res_loop
        from siman import header
        from siman.header import db
        from siman.database import read_database
        from siman.header import _update_configuration

        _update_configuration(self.siman_config)

        header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()

        calculated_structures = []

        for calc_name in structures_list:
            try:
                res = res_loop(calc_name, setlist, 1)
                if res != ({}, []):
                    calculated_structures.append(calc_name)
                    if required_files:
                        calc = db[str(calc_name) + f'.{setlist}.1']
                        for file in required_files:
                            calc.get_file(file, nametype='asoutcar')
            except Exception as e:
                print(f"Error {e}")
        
        return calculated_structures


    def check_competing_phases(self):
        import os
        import shutil

        calculated_structures = self.siman_checker(base_dir=self.siman_dir_phases, setlist='sp', 
                                                   structures_list=self.phases_for_checker, required_files=['vasprun.xml'])
        
        if calculated_structures:
            self.phases_for_checker = list(set(self.phases_for_checker) - set(calculated_structures))

            self.calculated_phases.extend(calculated_structures)
            self.calculated_phases = list(set(self.calculated_phases))
        
            os.makedirs(self.input_phases_folder, exist_ok=True)

            for root, dirs, files in os.walk(self.siman_dir_phases):
                for file in files:
                    if 'vasprun.xml' in file:
                        st_name = root.split('/')[-1].replace('.sp', '')
                        src_file = os.path.join(root, file)

                        dest_dir = os.path.join(self.input_phases_folder, f"{st_name}_EaH_0.000", "vasp_std")
                        os.makedirs(dest_dir, exist_ok=True)

                        dest_file = os.path.join(dest_dir, "vasprun.xml")
                        shutil.copy(src_file, dest_file)
                        os.remove(src_file)
    

    def check_bulk_dos(self, setlist='dos'):
        from siman.calc_manage import res_loop
        from siman import header
        from siman.header import db
        from siman.database import read_database
        from siman.header import _update_configuration

        _update_configuration(self.siman_config)
        read_database()

        header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
        header.PATH2SHELVE_DBSUP = f'{self.siman_dir_bulk}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{self.siman_dir_bulk}/only_calc.gdbm3'

        calc_name = f'{self.st_name}_bulk.ifc'

        res_loop(calc_name, setlist, 1)
        calc = db[str(calc_name) + f'.{setlist}.1']
        calc.get_file('vasprun.xml', nametype='asoutcar')

        self.primitive_bulk_dos_filename = calc.path['xml']
        
        
    def check_defects(self, setlist='sp'):
        import os
        import shutil

        calculated_structures = self.siman_checker(base_dir=self.siman_dir_defets, setlist=setlist, 
                                                   structures_list=self.defects_for_sp_checker, required_files=['vasprun.xml'])
        
        if calculated_structures:
            self.defects_for_sp_checker = list(set(self.defects_for_sp_checker) - set(calculated_structures))
            self.calculated_defects += calculated_structures
            self.calculated_defect = list(set(self.calculated_defects))
            
            for root, dirs, files in os.walk(self.siman_dir_defets):
                for dir_name in dirs:
                    if 'sp' in dir_name:
                        calc_name = dir_name.replace('.sp', '')
                        
                        input_folder = os.path.join(root, dir_name)
                        output_folder = os.path.join(self.input_defects_folder, calc_name + '/vasp_ncl')

                        for file in os.listdir(input_folder):
                            file_path = os.path.join(input_folder, file)
                            if os.path.isfile(file_path):
                                if not os.path.exists(output_folder):
                                    os.makedirs(output_folder)
                                if 'vasprun' in file:
                                    shutil.copy2(file_path, output_folder + '/vasprun.xml')
                                if 'OUTCAR' in file:
                                    shutil.copy2(file_path, output_folder + '/OUTCAR')
            
            if f'{self.st_name}_bulk_supercell' in calculated_structures:
                self.supercell_bulk_sp_filename = f'{self.input_defects_folder}/{self.st_name}_bulk_supercell/vasp_ncl/vasprun.xml'
    

    def find_main_phase(self):
        from siman import header
        header.PATH2PROJECT = header.PATH2PROJECT + self.st_name + '/'
        header.PATH2SHELVE_DBSUP = f'{self.siman_dir_phases}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{self.siman_dir_phases}/only_calc.gdbm3'

        from siman.header import db
        from pymatgen.io.vasp import Poscar
        import os

        main_phase_POSCAR = ''
        main_phase_st = None
        main_calc_name = None
        low_energy = 0

        # for entry in self.competing_phases.entries:
        #     formula = entry.composition.reduced_formula
        #     print(formula, self.st_name)
        #     print(formula == self.st_name)
        #     if formula == self.st_name:
        #         mp_id = entry.data['material_id']
        #         calc_name = f'{formula}_{mp_id}'
        for calc_name in self.calculated_phases:
            if self.st_name == calc_name.split('_')[0]:
                calc = db[calc_name + '.sp.1']

                energy = calc.energy_free
                if low_energy > energy:
                    low_energy = energy
                    main_phase_st = calc.end
                    main_calc_name = calc_name

                    folder_path = '/'.join(calc.path['output'].split('/')[:-1])
                    for file in os.listdir(folder_path):
                        if 'POSCAR' in file:
                            main_phase_POSCAR = os.path.join(folder_path, file)
        
        if main_phase_st:
            self.main_phase['POSCAR_path'] = main_phase_POSCAR
            self.main_phase['siman_structure'] = main_phase_st
            self.main_phase['mp_id'] = main_calc_name.split('_')[1]
        else:
            print('main phase did not found')

        self.determine_elements()

    
    def determine_dielectric_tensor(self):
        from mp_api.client import MPRester

        if not self.main_phase['mp_id']:
            print('main phase mp_id is not defined')
            return None

        with MPRester(self.api_key) as mpr:
            dielectric_doc = mpr.materials.dielectric.search(material_ids=self.main_phase['mp_id'])

        if dielectric_doc:
            self.dielectric = [list(inner_tuple) for inner_tuple in dielectric_doc[0].total]
        else:
            print('No dielectric data found in Materials Project for this material\nPlease, call calc_dielectric() and extract_dielectric_tensor() methods')
    

    def calc_dielectric(self, setlist='dielectric'):
        from siman.core.structure import Structure
        structures_dict = {}

        calc_name = f'{self.st_name}_dielectric'
        st_pymatgen = self.defect_gen.bulk_supercell
        st_siman = Structure()                           
        structures_dict[calc_name] = {'st_siman': st_siman.update_from_pymatgen(st_pymatgen), 'params':{}}

        self.siman_runner(base_dir=f'{self.st_name}/dielectric', setlist=setlist, structures_dict=structures_dict)
    

    def check_dielectric(self, setlist='dielectric'):
        from siman.calc_manage import res_loop
        from siman import header
        from siman.header import db
        from siman.database import read_database
        from siman.header import _update_configuration

        _update_configuration(self.siman_config)

        base_dir = f'{self.st_name}/dielectric'
        calc_name = f'{self.st_name}_dielectric'

        header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()

        try:
            res = res_loop(calc_name, setlist, 1)
            if res != ({}, []):
                    calc = db[str(calc_name) + f'.{setlist}.1']
                    self.dielectric_filename = calc.path['outcar']
        except Exception as e:
            print(f"Error {e}")
    

    def extract_dielectric_tensor(self, outcar_file):
        import os
        if not outcar_file or not os.path.isfile(outcar_file):
            print('Invalid OUTCAR file path')
            return None
        
        with open(outcar_file, 'r') as f:
            lines = f.readlines()
        
        dielectric_tensor = []
        found = False
        count = 0
        
        for _, line in enumerate(lines):
            if 'MACROSCOPIC STATIC DIELECTRIC TENSOR (including local field effects in DFT)' in line:
                found = True
                continue
            
            if found and count < 3:
                if '---' in line:
                    continue

                numbers = line.strip().split()
                if len(numbers) >= 3:
                    row = [float(x) for x in numbers[:3]]
                    dielectric_tensor.append(row)
                    count += 1

        self.dielectric = dielectric_tensor
        return dielectric_tensor
    

    def determine_elements(self):
        from pymatgen.io.vasp import Poscar

        if self.main_phase['POSCAR_path']:
            poscar = Poscar.from_file(self.main_phase['POSCAR_path'])
            self.elements = poscar.structure.symbol_set
        else:
            print('main phase POSCAR path is not defined')


    def calc_chempots(self):
        import os

        if not os.path.exists(self.input_phases_folder):
            print('self.input_phases_folder does not exist')
            return 0
        
        from doped.chemical_potentials import CompetingPhasesAnalyzer
        cp = CompetingPhasesAnalyzer(composition=self.st_name, entries=self.input_phases_folder)
        self.chempots = cp.chempots
        
        return cp.chempots
    

    def chempots_analys(self, element="Li"):

        if self.chempots:
            from doped.chemical_potentials import get_X_rich_limit, get_X_poor_limit

            print(f'{element}_rich: ', self.chempots["limits"][get_X_rich_limit(element, self.chempots)])
            print(f'limits_wrt_el_refs: ', self.chempots["limits_wrt_el_refs"][get_X_rich_limit(element, self.chempots)])
            print(f'{element}_poor: ', self.chempots["limits"][get_X_poor_limit(element, self.chempots)])
            print(f'limits_wrt_el_refs: ', self.chempots["limits_wrt_el_refs"][get_X_poor_limit(element, self.chempots)])

        else:
            print('No self.chempots')
            return 0
    

    def defects_generation(self):
        from doped.generation import DefectsGenerator

        self.defect_gen = DefectsGenerator(self.main_phase['POSCAR_path'], 
                                        charge_state_gen_kwargs={'padding':0},
                                        supercell_gen_kwargs={  
                                            # "force_cubic": True,
                                            # "min_image_distance": 15,  
                                            "force_diagonal": True} # можно изменить на кубическую суперячейку
                                        )
    

    def get_elements_ionic_radius(self):
        elements_ionic_radius = {}

        for i, atom in enumerate(self.defect_gen.bulk_supercell):
            specie = atom.specie
            element = specie.element
            if element not in elements_ionic_radius:
                oxi_state = specie.oxi_state
                ionic_radius = specie.ionic_radii.get(oxi_state)
                if not ionic_radius:
                    ionic_radius = specie._atomic_radius
                elements_ionic_radius[element] = float(ionic_radius)
            if len(elements_ionic_radius.keys()) == len(self.elements):
                break

        self.elements_ionic_radius = elements_ionic_radius
        return elements_ionic_radius

    
    def find_intersecting_atoms(self, structure, atom_index, int_site, tolerance=0.1):
        """
        Определяет индексы атомов, пересекающихся с interstitial
        """

        if not self.elements_ionic_radius:
            return 0
        
        int_element = int_site.specie
        int_radius = self.elements_ionic_radius[int_element]

        if not int_radius:
            return 0
        
        intersecting_indices = []
        
        for i, atom in enumerate(structure):
            if i == atom_index:
                continue

            element = atom.specie
            neighbour_radius = self.elements_ionic_radius[element]

            distance = structure.get_distance(atom_index, i)
            sum_radii = float(int_radius) + float(neighbour_radius)
            
            if distance < (sum_radii - tolerance):
                intersecting_indices.append(i)
        
        return intersecting_indices
    

    # def correct_interstitials(self):

    #     self.get_elements_ionic_radius()

    #     int_site = self.defect_gen.defect_entries['Li_H_0'].defect.site
    #     defect_site = SDA_Li2NH.defect_gen.defect_entries['Li_H_0'].defect._defect_site
    #     defect_site_index = SDA_Li2NH.defect_gen.defect_entries['Li_H_0'].calculation_metadata.get("defect_site_index")  
    #     find_intersecting_atoms(SDA_Li2NH.defect_gen.defect_entries['Li_H_0'].defect_supercell, defect_site_index, int_site, tolerance=0.1)
    

    def sevennet_relaxation(self):
        from pymatgen.io.ase import AseAtomsAdaptor
        from sevenn.sevennet_calculator import SevenNetCalculator
        from ase.optimize import FIRE
        from tqdm import tqdm

        adapter = AseAtomsAdaptor()
        sevennet_cal = SevenNetCalculator("7net-0", device='cpu') 

        total_defects = sum(len(defects_list) for defects_list in self.defect_gen.defects.values())
        progress_bar = tqdm(total=total_defects, desc="Processing", unit="defect")

        for entry_name, entry in self.defect_gen.defect_entries.items():
            if entry.charge_state == 0:
                supercell_structure = entry.defect_supercell
                st = adapter.get_atoms(supercell_structure)
                st.calc = sevennet_cal
                dyn = FIRE(st)
                dyn.run(fmax=0.05)
                entry.defect.energy_sevennet = st.get_potential_energy()
                
                progress_bar.update(1)
        
        #блок для bulk supercell
        st = adapter.get_atoms(self.defect_gen.bulk_supercell)
        st.calc = sevennet_cal
        dyn = FIRE(st)
        dyn.run(fmax=0.05)
        E_bulk = st.get_potential_energy()
        self.defect_gen.bulk_supercell._properties['energy_sevennet'] = E_bulk

        progress_bar.update(1)
                
        progress_bar.close()
    

    def _get_vbm_cbm_simple(self, file):
        """Простое получение VBM и CBM через NELECT/2 для неполяризованного рачета"""

        from pymatgen.io.vasp import Vasprun

        vasprun = Vasprun(file)
        nelect = vasprun.parameters['NELECT']

        # Берем первый спин из словаря
        spin_key = list(vasprun.eigenvalues.keys())[0]
        spin_data = vasprun.eigenvalues[spin_key]

        # Берем первый k-point
        kpoint_data = spin_data[0]

        vbm_band_idx = int(nelect / 2) - 1
        cbm_band_idx = int(nelect / 2)

        vbm_energy, vbm_occup = kpoint_data[vbm_band_idx]
        cbm_energy, cbm_occup = kpoint_data[cbm_band_idx]

        band_gap = cbm_energy - vbm_energy

        return vbm_energy, cbm_energy, band_gap


    def sevennet_formation_energies(self, limits='Li-rich', temperature=300):       
        """Ручной расчет энергий образования дефектов через sevennet энергии"""

        from pymatgen.entries.computed_entries import ComputedStructureEntry
        from doped.analysis import defect_and_info_from_structures, get_defect_name_from_defect
        from doped.core import DefectEntry
        from doped.thermodynamics import DefectThermodynamics

        #блок для ручного заполения энергий в DefectEntry#
        defect_entries = []

        bulk_supercell = self.defect_gen.bulk_supercell
        bulk_entry = ComputedStructureEntry(bulk_supercell, energy=bulk_supercell._properties['energy_sevennet'])

        for entry_name, entry in self.defect_gen.defect_entries.items():
            if entry.charge_state == 0:
                sc_entry = ComputedStructureEntry(entry.defect_supercell, energy=entry.defect.energy_sevennet)

                entry.sc_entry=sc_entry
                entry.bulk_entry = bulk_entry
                defect_entries.append(entry)

        # блок для расчета энергий формирования дефектов
        vbm, _, gap = self._get_vbm_cbm_simple(self.primitive_bulk_dos_filename)
        thermo = DefectThermodynamics(defect_entries, chempots=self.chempots, vbm=vbm, band_gap=gap, 
                                      bulk_dos=self.primitive_bulk_dos_filename, check_compatibility = False)
        eq_fermi = thermo.get_equilibrium_fermi_level(chempots=self.chempots, limit=limits, temperature=temperature) 
        formation_energy_df = thermo.get_formation_energies(limit=limits, fermi_level=eq_fermi)

        self.sevennet_formation_energy_df = formation_energy_df
        
        return formation_energy_df


    def get_satisfying_defects(self):
        """Обновление словаря с 'хорошими' дефектами"""
        satisfying_defects = []

        for index, row in self.sevennet_formation_energy_df.iterrows():
            defect_name, charge = index
            full_defect_name = defect_name + '_' + charge
            energy = row['Eᶠᵒʳᵐ']

            for entry_name, entry in self.defect_gen.defect_entries.items():
                if defect_name in entry_name:
                    entry.defect.satisfy_energy_threshold = bool(energy <= self.energy_threshold_for_defects)
                    entry.defect.sevennet_formation_energy = energy
                    if entry.defect.satisfy_energy_threshold:
                        satisfying_defects.append(entry_name)
    
        self.satisfying_defects = satisfying_defects
    

    def obtain_best_defects(self):
        #for Frenkel and Schottky#

        from pymatgen.io.vasp import Poscar

        poscar = Poscar.from_file(self.main_phase['POSCAR_path'])
        elements = poscar.structure.symbol_set

        candidates = [name for name in self.satisfying_defects if '_0' in name]
        best_defects = {}

        for element in elements:
            best_defects[element] = {
                'best_vac': {'energy': float('inf'), 'entry': None},
                'best_int': {'energy': float('inf'), 'entry': None},
                'all_vac': [],
            } 

            for entry_name, entry in self.defect_gen.defect_entries.items():
                if entry_name in candidates and f'{element}_' in entry_name:
                    if str(type(entry.defect)) == "<class 'doped.core.Vacancy'>":
                        best_defects[element]['all_vac'].append(entry)
                        if entry.defect.satisfy_energy_threshold:
                            best_defects[element]['best_vac']['energy'] = entry.defect.sevennet_formation_energy
                            best_defects[element]['best_vac']['entry'] = entry
                    if str(type(entry.defect)) == "<class 'doped.core.Interstitial'>":
                        if entry.defect.satisfy_energy_threshold:
                            best_defects[element]['best_int']['energy'] = entry.defect.sevennet_formation_energy
                            best_defects[element]['best_int']['entry'] = entry
        
            self.best_defects = best_defects
            
        return best_defects
    

    @staticmethod
    def remove_atom_by_coords(structure, coords):
        """
        Удаляет атом по координатам
        """
        import numpy as np
        for i, site in enumerate(structure):
            if np.allclose(site.frac_coords, coords, rtol=1e-5, atol=1e-8):
                print(i, 'atom delited')
                structure.remove_sites([i])


    @staticmethod
    def deepcopy_pymatgen_structure(structure):
        """Полное глубокое копирование pymatgen Structure"""
        import copy

        st = structure.copy()
        
        for attr_name in dir(structure):
            try:
                attr_value = getattr(structure, attr_name)
                if not callable(attr_value):
                    setattr(st, attr_name, copy.deepcopy(attr_value))
            except:
                pass
        
        return st
    

    def get_Frenkel_defects(self, best_defects, elements):
        import numpy as np
        from pymatgen.core.periodic_table import Specie

        Frenkel_defects = {}
        for element in elements:
            print(f'-- For element {element} -- ')
            if not best_defects[element]['best_vac']['entry'] or not best_defects[element]['best_int']['entry']:
                print('Frenkel is not possible')
                Frenkel_defects[element] = None
                continue

            vacancies_list = best_defects[element]['best_vac']['entry'].equivalent_supercell_sites
            interstitials_list = best_defects[element]['best_int']['entry'].equivalent_supercell_sites

            multiplicity = min(best_defects[element]['best_vac']['entry'].defect.multiplicity,
                               best_defects[element]['best_int']['entry'].defect.multiplicity,)

            n1, n2 = len(vacancies_list), len(interstitials_list)
            dist_matrix = np.zeros((n1, n2))

            for i, s1 in enumerate(vacancies_list):
                for j, s2 in enumerate(interstitials_list):
                    dist_matrix[i, j] = s1.distance(s2)

            max_idx = np.unravel_index(np.argmax(dist_matrix), dist_matrix.shape)
            max_dist = dist_matrix[max_idx]
            print(f'Find Frenkel with distance {max_dist}')

            vac = vacancies_list[max_idx[0]]
            inter = interstitials_list[max_idx[1]]

            inter_oxi = self.best_defects[element]['best_int']['entry'].defect.oxi_state
            specie = Specie(element, oxidation_state=inter_oxi)
            
            struct_with_frenkel = SimanDefectsAnalyzer.deepcopy_pymatgen_structure(self.defect_gen.bulk_supercell)
            struct_with_frenkel.append(specie, inter.frac_coords, coords_are_cartesian=False)

            SimanDefectsAnalyzer.remove_atom_by_coords(struct_with_frenkel, vac.frac_coords)

            struct_with_frenkel._properties['multiplicity'] = multiplicity
            struct_with_frenkel._properties['ref_site'] = vac
            struct_with_frenkel._properties['all_sites'] = [vac, inter]
            struct_with_frenkel._properties['element_changes'] = {}

            Frenkel_defects['frenk_' + element] = struct_with_frenkel

        self.frenkel_defects = Frenkel_defects
        return Frenkel_defects
    

    @staticmethod
    def try_compensate(result, vac_left):
        current_charge = sum(info['oxi_state'] * info['count'] for info in result)

        if current_charge == 0:
            return [result]

        if not vac_left:
            return []

        current_vac = vac_left[-1]
        rest = vac_left[:-1]

        results = []

        max_n = abs(current_charge // current_vac['oxi_state'])
        
        for n in range(0, max_n + 1):
            if n != 0:
                new_vac = current_vac.copy()
                new_vac['count'] = n
                new_result = result + [new_vac]
            else:
                new_result = result

            results += SimanDefectsAnalyzer.try_compensate(new_result, rest)

        return results


    @staticmethod
    def generate_all_combos(vacancies):
        import itertools

        combos = []

        for r in range(1, len(vacancies) + 1):
            for combo in itertools.combinations(vacancies, r):
                combos.append(list(combo))

        return combos


    @staticmethod
    def find_all_neutral_combinations(vacancies):
        results = []

        positives = [v for v in vacancies if v['oxi_state'] > 0]
        negatives = [v for v in vacancies if v['oxi_state'] < 0]

        neg_sorted = sorted(negatives, key=lambda x: abs(x['oxi_state']))
        pos_sorted = sorted(positives, key=lambda x: abs(x['oxi_state']))

        positive_combos = SimanDefectsAnalyzer.generate_all_combos(positives)
        for pos_combo in positive_combos:
            results.extend(SimanDefectsAnalyzer.try_compensate(pos_combo, neg_sorted))

        # negative_combos = generate_all_combos(negatives)
        # for neg_combo in negative_combos:
        #     results.extend(try_compensate(neg_combo, pos_sorted))

        return results
    

    @staticmethod
    def find_nearest_sites(vacancies_list):
        """
        Для первого элемента списка выбирает случайную точку из 'sites',
        затем находит для остальных элементов по 'count' ближайших точек
        к этой выбранной.
        """

        import random
        import numpy as np

        #выбираем случайный референс
        ref_entry = vacancies_list[0]
        ref_element = ref_entry['element']
        random_idx = random.choice(range(len(ref_entry['sites'])))
        ref_site = ref_entry['sites'][random_idx]
        lowest_multiplicity = ref_entry['multiplicities'][random_idx]
        nearest_dict = {}

        for entry in vacancies_list[1:]:
            element = entry['element']
            count = entry['count']
            sites = entry['sites']
            multiplicities = entry['multiplicities']

            distances = np.array([ref_site.distance(s) for s in sites])
            idx_sorted = np.argsort(distances)

            selected = [[sites[i]] for i in idx_sorted[:count]]
            for i in idx_sorted[:count]:
                if multiplicities[i] < lowest_multiplicity:
                    lowest_multiplicity = multiplicities[i]
            nearest_dict[element] = selected

        return {
            'ref_element': ref_element,
            'ref_site': ref_site,
            'nearest': nearest_dict,
            'multiplicity': lowest_multiplicity,
        }


    def get_Schottky_defects(self, best_defects, elements):

        from pymatgen.core import Element
        
        vacancies = []
        for element in elements:
            element_dict = {}
            element_dict['element'] = element
            element_dict['oxi_state'] = best_defects[element]['best_vac']['entry'].defect.oxi_state
            element_dict['count'] = 1
            vacancies.append(element_dict)

        combinations = SimanDefectsAnalyzer.find_all_neutral_combinations(vacancies)

        if not combinations:
            return []
        
        structures_with_Schottky = {}
        
        for combination in combinations:
            vacancies_list = []
            for vac in combination:
                element = vac['element']
                
                sites = []
                multiplicities =[]

                for vac_type in best_defects[element]['all_vac']:
                    eq_sites = vac_type.equivalent_supercell_sites
                    sites.extend(eq_sites)
                    multiplicities.extend([vac_type.defect.multiplicity] * len(eq_sites))

                vacancies_list.append({'element':element,
                                    'count':vac['count'],
                                    'sites':sites,
                                    'multiplicities':multiplicities})
        
            nearest_sites = SimanDefectsAnalyzer.find_nearest_sites(vacancies_list)
            
            vacancies_for_remove = []
            vacancies_for_remove.append(nearest_sites['ref_site'])
            for el, vac_list in nearest_sites['nearest'].items():
                for vac in vac_list:
                    vacancies_for_remove.extend(vac)
            
            struct_with_schottky = SimanDefectsAnalyzer.deepcopy_pymatgen_structure(self.defect_gen.bulk_supercell)

            element_changes = {}
            for vac in vacancies_for_remove:
                SimanDefectsAnalyzer.remove_atom_by_coords(struct_with_schottky, vac.frac_coords)
                if Element(vac._label) not in element_changes.keys():
                    element_changes[Element(vac._label)] = 0
                print(vac._label, 'atom delited for schottky')
                element_changes[Element(vac._label)] = element_changes[Element(vac._label)] - 1
                print(element_changes)

            schottky_name = 'schot_'
            for dict_info in combination:
                schottky_name = schottky_name + f'{dict_info['element']}{dict_info['count']}'

            struct_with_schottky._properties['ref_site'] = nearest_sites['ref_site']
            struct_with_schottky._properties['all_sites'] = vacancies_for_remove
            struct_with_schottky._properties['multiplicity'] = nearest_sites['multiplicity']
            struct_with_schottky._properties['element_changes'] = element_changes
            structures_with_Schottky[schottky_name] = struct_with_schottky
        
        self.schottky_defects = structures_with_Schottky

        return structures_with_Schottky, vacancies, combinations


    def create_custom_defect_entries(self, dp=None):
        """Создание DefectEntry для ручных дефектов Френкеля и Шоттки"""
        import os
        from pymatgen.io.vasp.outputs import Vasprun
        from pymatgen.entries.computed_entries import ComputedStructureEntry

        bulk_supercell_vr = Vasprun(self.supercell_bulk_sp_filename)
        bulk_supercell = self.defect_gen.bulk_supercell
        bulk_supercell_energy = bulk_supercell_vr.final_energy

        def _obtain_bulk_symmetry(bulk_supercell, defect_entry):
            from doped.utils.symmetry import get_sga, schoenflies_from_hermann  
 
            defect_site_index = defect_entry.defect.defect_site_index  
    
            sga_bulk = get_sga(bulk_supercell, symprec=0.01)  # 0.01 для нерелаксированных  
            symm_dataset = sga_bulk.get_symmetry_dataset()  
             
            bulk_site_symmetry = schoenflies_from_hermann(  
                symm_dataset.site_symmetry_symbols[defect_site_index])  
            
            return bulk_site_symmetry
        
        def _obtain_relaxed_symmetry(defect_entry):
            from doped.utils.symmetry import (  
                get_all_equiv_sites,  
                get_sga,  
                schoenflies_from_hermann,  
            )  
            import numpy as np  
            
            defect_structure = defect_entry.defect_supercell  
            defect_frac_coords = defect_entry.sc_defect_frac_coords  
            
            symprec = 0.1  # для релаксированных структур  
            
            equiv_sites = get_all_equiv_sites(  
                defect_frac_coords,  
                defect_structure,  
                symprec=symprec,  
                species="X",  
                just_frac_coords=False  
            )  
            
            structure_with_X = defect_structure.copy()  
            for site in equiv_sites:  
                structure_with_X.append("X", site.frac_coords)  
            
            sga_with_X = get_sga(structure_with_X, symprec=symprec)  
            symm_dataset = sga_with_X.get_symmetry_dataset()  
            
            custom_symmetry = schoenflies_from_hermann(symm_dataset.pointgroup)  

            return custom_symmetry

        
        def _create_defect_entry(name, bulk_supercell, structure, site, multiplicity, element_changes, 
                        defect_vasprun_path, charge_state, defect_structure=None,
                        equivalent_sites=None, symprec=None, symmetry_default=None):
            """
            Создает DefectEntry из общих параметров
            """

            from doped.core import Vacancy, DefectEntry 
            from pymatgen.io.vasp.outputs import Vasprun
            from pymatgen.entries.computed_entries import ComputedStructureEntry
            from doped.utils.parsing import spin_degeneracy_from_vasprun
            from doped.utils.symmetry import group_order_from_schoenflies  

            if equivalent_sites is None:
                equivalent_sites = [site]
            if symprec is None:
                symprec = 0.1 # дефолт для релакcированных структур
            if defect_structure is None:
                defect_structure = structure

            custom_defect_type = Vacancy(  
                structure=structure, 
                site=site,  
                multiplicity=multiplicity, 
                oxi_state=0,  
                symprec=symprec,
                equivalent_sites=equivalent_sites,
            )
            custom_defect_type._element_changes = element_changes

            defect_vr = Vasprun(defect_vasprun_path)
            energy = defect_vr.final_energy

            bulk_entry = ComputedStructureEntry(bulk_supercell, energy=bulk_supercell_energy)
            sc_entry = ComputedStructureEntry(defect_structure, energy=energy)

            entry_name = f"{name}_{charge_state}" if charge_state == 0 else name
            custom_defect_entry = DefectEntry(  
                defect=custom_defect_type,  
                charge_state=int(charge_state),  
                sc_entry=sc_entry,  
                sc_defect_frac_coords=site.frac_coords,
                bulk_entry=bulk_entry,  
                name=entry_name,
                bulk_supercell=bulk_supercell,
                defect_supercell=defect_structure,
            )

            custom_defect_entry.calculation_metadata["full_unrelaxed_defect_name"] = entry_name
            
            spin_deg = (spin_degeneracy_from_vasprun(defect_vr, charge_state=int(charge_state)) 
                        / spin_degeneracy_from_vasprun(bulk_supercell_vr, charge_state=0))
            
            if symmetry_default:
                bulk_site_point_group = symmetry_default
                relaxed_point_group = symmetry_default
            else:
                bulk_site_point_group = _obtain_bulk_symmetry(bulk_supercell, custom_defect_entry)
                relaxed_point_group = _obtain_relaxed_symmetry(custom_defect_entry)
            
            g_orient = group_order_from_schoenflies(bulk_site_point_group) / group_order_from_schoenflies(relaxed_point_group)
            
            custom_defect_entry.degeneracy_factors["spin degeneracy"] = spin_deg
            custom_defect_entry.degeneracy_factors.setdefault("orientational degeneracy", g_orient)
            custom_defect_entry.calculation_metadata.setdefault("relaxed point symmetry", relaxed_point_group)
            custom_defect_entry.calculation_metadata.setdefault("bulk site symmetry", bulk_site_point_group)
            custom_defect_entry.calculation_metadata.setdefault("periodicity_breaking_supercell", False)

            return custom_defect_entry

        merge_dict = self.frenkel_defects | self.schottky_defects
        
        if merge_dict:
            for name, manual_defect in merge_dict.items():
                if manual_defect:
                    try:
                        defect_entry = _create_defect_entry(
                            name=name,
                            bulk_supercell=bulk_supercell,
                            structure=bulk_supercell,
                            site=manual_defect._properties['ref_site'],
                            multiplicity=manual_defect._properties['multiplicity'],
                            element_changes=manual_defect._properties['element_changes'],
                            defect_vasprun_path=os.path.join(self.input_defects_folder, f'{name}/vasp_ncl/vasprun.xml'),
                            charge_state=0,
                            defect_structure=manual_defect,
                            equivalent_sites=[manual_defect._properties['ref_site']],
                            # symmetry_default = 'C1'
                        )
                        dp.defect_dict[name + '_0'] = defect_entry

                    except Exception as e:
                        print(f"Error {e}")

        for charge in ['-1', '+1']:
            name = f'{self.st_name}_clean_{charge}'
            if name in self.calculated_defects:
                defect_entry = _create_defect_entry(
                    name=name,
                    bulk_supercell=bulk_supercell,
                    structure=self.defect_gen.defects['vacancies'][0].structure,
                    site=self.defect_gen.defects['vacancies'][0].structure.sites[0],
                    multiplicity=1,
                    element_changes={},
                    defect_vasprun_path=f'{self.siman_dir_defets}/{self.st_name}_clean_{charge}/{self.st_name}_clean_{charge}.sp/1.vasprun.xml',
                    charge_state=charge,
                    defect_structure=bulk_supercell,
                    equivalent_sites=[self.defect_gen.defects['vacancies'][0].structure.sites[0]],
                    symmetry_default = 'C1'
                )
                dp.defect_dict[name] = defect_entry
    
        return dp
 
    
    def determine_defect_parser(self, bulk_path=None):
        from doped.analysis import DefectsParser
        self.dp = DefectsParser(self.input_defects_folder, dielectric=self.dielectric, 
                                bulk_path=self.primitive_bulk_dos_filename, bulk_band_gap_vr=self.primitive_bulk_dos_filename)

    
    def get_defect_thermodynamics(self, update_dp=False, finall_filter=False):
        import copy 

        if not self.dp or update_dp:
            self.determine_defect_parser()
            self.dp = self.create_custom_defect_entries(dp=self.dp)
        
        dp = copy.deepcopy(self.dp)
        
        if finall_filter:
            if self.formation_energy is None:
                print('There is not self.formation_energy')
                return 0
            
            final_defects = []
            for index, row in self.formation_energy.iterrows():
                defect_name, charge = index
                full_defect_name = defect_name + '_' + charge
                if row['Eᶠᵒʳᵐ'] <= self.energy_threshold_for_defects:
                    final_defects.append(full_defect_name)

            dp.defect_dict = {  
                name: entry   
                for name, entry in dp.defect_dict.items()   
                if name in final_defects
            }

        thermo = dp.get_defect_thermodynamics(chempots=self.chempots)
        thermo.bulk_dos = self.primitive_bulk_dos_filename

        self.thermo = thermo

        return dp.defect_dict
        

    def get_formation_energies(self, limit_type='Li-rich', temperature=300):
        eq_fermi = self.thermo.get_equilibrium_fermi_level(chempots=self.chempots, limit=limit_type, temperature=temperature)
        formation_energy_df = self.thermo.get_formation_energies(limit=limit_type, fermi_level=eq_fermi)
        self.formation_energy = formation_energy_df
        return formation_energy_df
    

    def add_defect_concentrations(self, temperature=300):

        if self.formation_energy is None or self.formation_energy.empty:
            print('Please, first calculate formation energies')
            return 0
        
        import numpy as np
        k_B = 8.617333262145e-5  # eV/K
        
        for index, row in self.formation_energy.iterrows():
            defect_name, charge = index
            full_defect_name = defect_name + '_' + charge
            E_f = row['Eᶠᵒʳᵐ']
            defect = self.thermo._defect_entries[full_defect_name]

            g = 1
            for key, value in defect.degeneracy_factors.items():
                g = g * value

            N_site = defect.defect.multiplicity / (defect.defect.volume * 1e-24)

            c_per_site = g * np.exp( - E_f / (k_B * temperature) )
            c_per_site = c_per_site / (1 + c_per_site)
            conc = N_site * c_per_site
            
            self.formation_energy.at[index, 'conc, cm^(-3)'] = conc

        self.formation_energy = self.formation_energy[['Eᶠᵒʳᵐ', 'conc, cm^(-3)'] + 
                                                       [col for col in self.formation_energy.columns 
                                                        if col not in ['Eᶠᵒʳᵐ', 'conc, cm^(-3)']]]
        
        return self.formation_energy
    

    def get_carrier_concentrations(self, limit_type='Li-rich', temperature=300):
        from doped.thermodynamics import get_e_h_concs

        eq_fermi = self.thermo.get_equilibrium_fermi_level(chempots=self.chempots, limit=limit_type, temperature=temperature)
        e_conc, h_conc = get_e_h_concs(fermi_dos=self.thermo.bulk_dos, fermi_level=self.thermo.vbm + eq_fermi, temperature=temperature)
        return e_conc, h_conc
    

    def plot_carr_conc_per_fermi(self, root_dir, limit_type='Li-rich', temperature=300):
        from doped.thermodynamics import get_e_h_concs
        import numpy as np
        import matplotlib.pyplot as plt
        import os

        f,ax = plt.subplots(figsize=(10,10))
        band_gap = self.thermo.bulk_dos.get_gap(tol=1e-6)
        eq_fermi = self.thermo.get_equilibrium_fermi_level(chempots=self.chempots, limit=limit_type, temperature=temperature)
        e_concs = []
        h_concs = []
        fermi_levels = np.linspace(-0.3, band_gap + 0.3, 100)

        for fermi_level in fermi_levels:
            e_conc, h_conc = get_e_h_concs(
                fermi_dos=self.thermo.bulk_dos, fermi_level=self.thermo.vbm + fermi_level, temperature=300)
            e_concs.append(e_conc); h_concs.append(h_conc)

        ax.plot(fermi_levels, h_concs, label="$[p]$ ($T$ = 300 K)", color="C0")
        ax.plot(fermi_levels, e_concs, label="$[n]$ ($T$ = 300 K)", color="C1")
        ax.set_xlabel("Fermi Level (eV)"); ax.set_ylabel("Concentration (cm$^{-3}$)")
        ax.legend(); ax.semilogy()

        mid_gap = band_gap / 2

        # ax.axvline(mid_gap, color="k", linestyle="-", lw=1)
        # ax.text(mid_gap + 0.02, 2e20, "mid-gap", rotation=0, va="bottom", ha="left", color="k")

        ax.axvline(eq_fermi, color="k", linestyle="-", lw=1)
        ax.text(eq_fermi + 0.02, 2e19, "eq. Fermi", rotation=0, va="bottom", ha="left", color="k")

        # show VB in blue from -0.3 to 0 eV and CB in orange from CBM to CBM + 0.3 eV:
        ax.imshow([(0, 1), (0, 1)], cmap=plt.cm.Blues, extent=(ax.get_xlim()[0], 0, ax.get_ylim()[1], ax.get_ylim()[0]),
                vmin=0, vmax=3, interpolation="bicubic", rasterized=True, aspect="auto")

        ax.imshow([(1, 0), (1, 0)], cmap=plt.cm.Oranges, extent=(band_gap, band_gap + 0.3, ax.get_ylim()[0], ax.get_ylim()[1]),
                vmin=0, vmax=3, interpolation="bicubic", rasterized=True, aspect="auto")
        ax.set_xlim(-0.3, band_gap + 0.3); ax.set_ylim(1e5, 1e21);  # set axis limits
        plt.savefig(os.path.join(root_dir, f'SDI_{self.st_name}_carr_conc_per_fermi_{limit_type}_{temperature}K.png'), dpi=300)

    
    def plot_charge_balance_and_Fermi(self, root_dir, limit_type = 'Li-rich', temperature = 300):
        import matplotlib.pyplot as plt  
        import numpy as np  
        from doped.thermodynamics import get_e_h_concs
        import os

        f, ax = plt.subplots(figsize=(10,10))  
        band_gap = self.thermo.bulk_dos.get_gap(tol=1e-6)  
        eq_fermi = self.thermo.get_equilibrium_fermi_level(  
            chempots=self.chempots,   
            limit=limit_type,   
            temperature=temperature  
        )  
        
        e_concs = []  
        h_concs = []  
        total_charges = []
        fermi_levels = np.linspace(-0.3, band_gap + 0.3, 100)  
        
        for fermi_level in fermi_levels:  
            e_conc, h_conc = get_e_h_concs(  
                fermi_dos=self.thermo.bulk_dos,   
                fermi_level=self.thermo.vbm + fermi_level,   
                temperature=temperature  
            )  
            
            # Концентрации дефектов при данном уровне Ферми  
            conc_df = self.thermo.get_equilibrium_concentrations(  
                chempots=self.chempots,  
                limit=limit_type,  
                fermi_level=fermi_level,  
                temperature=temperature,  
                per_charge=True,  
                lean=True  
            )  
            
            # Cуммарный заряд от дефектов  
            # n - p + Σ(q·c_d) = 0
            defect_charge = (conc_df["Charge"] * conc_df["Concentration (cm^-3)"]).sum()  
            total_charge = h_conc - e_conc + defect_charge 
            
            e_concs.append(e_conc)  
            h_concs.append(h_conc)  
            total_charges.append(total_charge)  
        
        ax.plot(fermi_levels, h_concs, label="$[p]$ ($T$ = {} K)".format(temperature), color="C0")  
        ax.plot(fermi_levels, e_concs, label="$[n]$ ($T$ = {} K)".format(temperature), color="C1")  
        ax.plot(fermi_levels, np.abs(total_charges), label="$|n - p + \\Sigma q·c_d|$", color="C2", ls="--")  
        ax.axvline(eq_fermi, color="red", ls=":", label="Equilibrium Fermi level")  
        ax.set_yscale("log")

        ax.set_xlabel("Fermi Level (eV)")  
        ax.set_ylabel("Concentration (cm$^{-3}$)")  
        ax.set_title("Carrier and Defect Concentrations")  

        ax.set_yscale("log")  
        ax.legend()
        ax.grid(True, alpha=0.3)

        plt.tight_layout()
        plt.savefig(os.path.join(root_dir, f'SDI_{self.st_name}_charge_balance_and_Fermi_{limit_type}_{temperature}K.png'), dpi=300)
    

    def save_results(self, root_dir):
        import os
        import pickle

        os.makedirs(root_dir, exist_ok=True)
        file_path = os.path.join(root_dir, f"SDI_{self.st_name}_all.pkl")

        with open(file_path, "wb") as f:
            pickle.dump(self, f)
    

    @staticmethod
    def load_results(file_path):
        import pickle
        with open(file_path, "rb") as f:
            return pickle.load(f)