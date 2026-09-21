class SimanDefectsAnalyzer():
    def __init__(self, st_name, api_key, 
                 energy_threshold_for_defects=1.5,
                 siman_config='/Users/irinabrodyagina/Desktop/defects_clean/simanrc.py',
                 phases_dir='phases/',
                 defects_dir='defects/'):
        import os
        
        self.st_name = st_name
        self.siman_config = siman_config
        self.api_key = api_key
        self.siman_dir_bulk = os.path.join(f'{self.st_name}/bulk','siman_calc')
        self.siman_dir_phases = os.path.join(f'{self.st_name}/{phases_dir}','siman_calc')
        self.siman_dir_defets = os.path.join(f'{self.st_name}/{defects_dir}','siman_calc')
        self.relaxed_defects_dir = os.path.join(f'{self.st_name}/{defects_dir}','relaxed_structures')
        self.initial_defects_dir = os.path.join(f'{self.st_name}/{defects_dir}','initial_structures')

        self.input_phases_folder = os.path.join(f'{self.st_name}/{phases_dir}','doped_input')
        self.input_defects_folder = os.path.join(f'{self.st_name}/{defects_dir}','doped_input')

        self.shakenbreak_folder = os.path.join(f'{self.st_name}/{defects_dir}','ShakeNBreak')
        self.siman_dir_shakenbreak = os.path.join(self.shakenbreak_folder,'siman_calc')

        self.shakenbreak_poscars_df = None
        self.shakenbreak_results_df = None
        
        self.competing_phases = None
        self.competing_phases_analyser = None
        self.main_phase = {}
        self.elements = None
        self.chempots = None
        self.defect_gen = None
        self.defect_parser = None
        self.thermo = None
        self.formation_energy = None
        self.sevennet_formation_energy_df  = None
        self.energy_threshold_for_defects = energy_threshold_for_defects # eV

        self.frenkel_defects = {}
        self.schottky_defects = {}
        self.frenkel_defects_prerelax = None
        self.schottky_defects_prerelax = None

        self.another_defects = {}

        self.dp = None #DefectParser object

        self.calculated_defects = []
        self.satisfying_defects = [] #satisfying the energy_treshhold_for_defects
        self.defects_for_calc = [] #can set manualy or define by update_defects_for_calc(self)
        self.best_defects = []

        self.defects_for_relax_checker = []
        self.defects_unfinished_relax = []

        self.defects_for_calc_shakenbreak = []
        self.defects_for_relax_checker_shakenbreak = []
        self.defects_unfinished_relax_shakenbreak = []
        self.calculated_defects_shakenbreak = []

        self.phases_for_checker = []
        self.calculated_phases = []

        self.dielectric = None
        self.dielectric_filename = ''

        self.primitive_bulk_dos_filename = ''
        self.supercell_bulk_sp_filename = ''

        self.elements_ionic_radius = {}


    @staticmethod
    def remove_prefix_os(file_path):
        """
        Удаляет префикс '1.' с помощью os.path
        """
        import os

        directory = os.path.dirname(file_path)
        old_name = os.path.basename(file_path)
        
        if old_name.startswith('1.'):
            new_name = old_name[2:]
            new_path = os.path.join(directory, new_name)
            
            if os.path.exists(new_path):
                print(f"File {new_name} is already exist")
                return False
            
            os.rename(file_path, new_path)
            print(f"Rename: {old_name} -> {new_name}")
            return new_name
        else:
            print(f"File name has not prefix '1.': {old_name}")
            return old_name

    
    def siman_runner(self, base_dir, setlist, structures_dict, calc_type='defect'):
        from siman.calc_manage import add_loop
        from siman.set_functions import read_vasp_sets
        import project_sets
        from siman.database import read_database, write_database
        from siman.header import _update_configuration
        import os

        os.makedirs(base_dir, exist_ok=True)

        _update_configuration(self.siman_config, pfolder=base_dir)

        from siman import header
        # header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()
        read_vasp_sets(project_sets.user_vasp_sets, override_global = 1)

        for calc_name, st_dict in structures_dict.items():
            folder = f'{base_dir}/{calc_name}'

            try:
                if calc_type == 'phase':
                    print(st_dict['params'])
                    read_vasp_sets([(setlist, setlist, st_dict['params'], 'override')])
                    add_loop(calc_name, setlist=setlist, verlist=1,
                                input_st=st_dict['st_siman'], it_folder=folder, savefile='xocl', run=2)
                if calc_type == 'defect':
                    add_loop(calc_name, setlist=setlist, verlist=1, params={**st_dict['params']}, 
                                input_st=st_dict['st_siman'], it_folder=folder, savefile='xocl', run=2)
                
                write_database()
                
            except Exception as e:
                print(f"Error {e}")
    

    def rerun_unfinish_defects(self, base_dir=None, setlist='relax_new'):
        if not base_dir:
            base_dir = self.siman_dir_defets

        if self.defects_unfinished_relax:
            from siman.calc_manage import add_loop
            from siman.set_functions import read_vasp_sets
            import project_sets
            from siman.database import read_database
            from siman.header import _update_configuration
            import os

            _update_configuration(self.siman_config, pfolder=base_dir)

            from siman import header
            # header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
            header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
            header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

            read_database()
            read_vasp_sets(project_sets.user_vasp_sets, override_global = 0)

            for calc_name in self.defects_unfinished_relax:
                try:    
                    add_loop(calc_name, setlist,  1, ise_new=setlist, inherit_option = 'full', override=1, run=2)
                    self.defects_for_relax_checker.append(f'{calc_name}.if')
                    self.defects_unfinished_relax.remove(calc_name)
                        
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
    
    
    def define_competing_phases(self, extrinsic=None, energy_above_hull=0.05, host_structure_file=None):
        from pymatgen.core import Composition, Element, Structure
        from doped.chemical_potentials import CompetingPhases

        self.competing_phases = CompetingPhases(self.st_name, 
                                                api_key=self.api_key, 
                                                extrinsic=extrinsic, 
                                                energy_above_hull=energy_above_hull)
        
        for entry in self.competing_phases.entries:
            if Composition(self.st_name) == entry.composition and not entry.entry_id:
                print('Trying read host structure from host_structure_file...')
                if not host_structure_file:
                    print('host_structure_file is empty')
                else:
                    try:
                        entry._structure = Structure.from_file("/Users/irinabrodyagina/Desktop/defects_clean/Li2Ta2OCl10/Li2Ta2OCl10_sg2.cif")
                        entry.data['doped_name'] = entry.data['doped_name'].replace('NA_', '')
                        print('Success')
                    except Exception as e:
                        print(e)

    
    def calc_competing_phases(self, setlist='relax_new_3'):
        from siman.core.structure import Structure
        import os

        # os.makedirs(self.siman_dir_phases, exist_ok=True)

        if not self.competing_phases:
            self.define_competing_phases()

        structures_dict = {}

        for entry in self.competing_phases.entries:

            formula = entry.composition.reduced_formula
            if '(' in formula:
                formula = SimanDefectsAnalyzer.expand_chemical_formula(formula)

            mp_id = entry.data['material_id']
            calc_name = f'{formula}_{mp_id}'

            if calc_name not in self.phases_for_checker and calc_name not in self.calculated_phases:
                parameters = {'ISIF': 2, #'ISIF': 0, 'IBRION': -1,
                            'ISPIN': None, 'NUPDOWN': None,
                            'ISMEAR': 0, 'SIGMA': 0.1,
                            'KPAR': None, 'KGAMMA':'.TRUE.'}
                
                magnetization = entry.data.get("summary", {}).get("total_magnetization")
                if not magnetization:
                    magnetization = 0

                if magnetization > 0.1:
                    parameters['ISPIN'] = 2  
                    if int(magnetization) > 0:  
                        parameters['NUPDOWN'] = int(magnetization)

                if entry in self.competing_phases.molecular_entries:
                    parameters['ISIF'] = 0
                    parameters['ISPIN'] = 2
                    parameters['KPAR'] = 1
                    parameters['SIGMA'] = 0.01
                    parameters['NUPDOWN'] = 0

                if entry in self.competing_phases.metallic_entries:
                    parameters['ISMEAR'] = 2
                    parameters['SIGMA'] = 0.2
                
                if entry in self.competing_phases.nonmetallic_entries:
                    parameters['ISMEAR'] = 0
                    parameters['SIGMA'] = 0.1
                
                st_pymatgen = entry._structure
                st_siman = Structure()                           
                st_siman = st_siman.update_from_pymatgen(st_pymatgen) 
                
                structures_dict[calc_name] = {'st_siman': st_siman, 'params': parameters}

                self.phases_for_checker.append(calc_name)

        self.siman_runner(base_dir=self.siman_dir_phases, setlist=setlist, structures_dict=structures_dict, calc_type='phase')
    

    def calc_bulk_dos(self, settype, dos_setlist=None, sp_setlist=None):
        # from siman.core.structure import Structure
        import os

        # os.makedirs(self.siman_dir_bulk, exist_ok=True)

        structures_dict = {}

        calc_name = f'{self.st_name}_bulk'

        if settype == 'sp' and sp_setlist:     
            # st_pymatgen = self.defect_gen.bulk_supercell
            # st_siman = Structure()                           
            # st_siman = st_siman.update_from_pymatgen(st_pymatgen) 
            st_siman = self.main_phase['siman_structure'] #.get_primitive_cell() # по комментам в doped нужен dos примитивной
            # проверила - от того примитивная ячейка или суперячейка в dos, результат sevennent_farmation_energies не меняется
            structures_dict[calc_name] = {'st_siman': st_siman, 'params':{}}
            self.siman_runner(base_dir=self.siman_dir_bulk, setlist=sp_setlist, structures_dict=structures_dict)

        if settype == 'dos' and dos_setlist and sp_setlist:
            from siman.calc_manage import res_loop
            from siman import header
            from siman.header import _update_configuration
            import os

            _update_configuration(self.siman_config, pfolder=self.siman_dir_bulk)

            # header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
            header.PATH2SHELVE_DBSUP = f'{self.siman_dir_bulk}/calc.gdbm3'
            header.PATH2SHELVE_DB = f'{self.siman_dir_bulk}/only_calc.gdbm3'
            
            res_loop(calc_name, sp_setlist, 1, up='up2')
            calc = header.db[calc_name + f'.{sp_setlist}.1']
            calc.get_file('CHGCAR',  nametype='asoutcar')
            calc.get_file('vasprun.xml',  nametype='asoutcar')

            calc.path['xml'] = SimanDefectsAnalyzer.remove_prefix_os(calc.path['xml'])
            calc.path['chgcar'] = SimanDefectsAnalyzer.remove_prefix_os(calc.path['chgcar'])
            # calc.path['charge'] = calc.path['chgcar'] # calc.path['charge'] - используется для определения пути на кластере с CHARGE для зависимых вычислений - не трогем
            
            calc.run(dos_setlist, add = 1, iopt = 'full_chg_nscf', cluster = 'magnus', 
                params = {'upload_parent_chgcar':1}, input_st=calc.end, savefile='xoclw', run=2)

    
    def update_defects_for_calc(self, clean_charged=True, bulk_supercell=True):
        import copy
        self.defects_for_calc = []

        if not self.satisfying_defects:
            print('satisfying defects list is empty')
       
        all_defects = copy.deepcopy(self.satisfying_defects)

        if bulk_supercell:
            all_defects.append(f'{self.st_name}_bulk_supercell')

        if clean_charged:
            bulk_charged = [f'{self.st_name}_clean_+1', f'{self.st_name}_clean_-1']
            all_defects += bulk_charged
        
        if self.frenkel_defects:
            for key, value in self.frenkel_defects.items():
                if value:
                    all_defects += [key]

        if self.schottky_defects:
            for key, value in self.schottky_defects.items():
                if value:
                    all_defects += [key]

        if self.another_defects:
            for key, value in self.another_defects.items():
                if value:
                    all_defects += [key]

        self.defects_for_calc = list(set(all_defects) - set(self.calculated_defects) - set(self.defects_for_relax_checker))
        

    def calc_defects(self, setlist='relax_new', defects_for_calc=[]):
        from siman.core.structure import Structure 
        import os

        if defects_for_calc:
            print('WARNING: You use manual list of defects')
            self.defects_for_calc = defects_for_calc

        if not self.defects_for_calc:
            print('defects_for_calc is empty')
            return None
        
        # os.makedirs(self.siman_dir_defets, exist_ok=True)
        
        structures_dict = {}

        for entry_name, entry in self.defect_gen.defect_entries.items():
            if entry_name in self.defects_for_calc:
                st_siman = Structure()
                structures_dict[entry_name] = {'st_siman': st_siman.update_from_pymatgen(entry.defect_supercell), 'params':{'charge': entry.charge_state}}
                # uncharged_defect_name = '_'.join(entry_name.split('_')[:-1]) + '_0'
                # relaxed_st = self.defect_gen.defect_entries[uncharged_defect_name].defect.relaxed_structure
                # structures_dict[entry_name] = {'st_siman': st_siman.update_from_pymatgen(relaxed_st), 'params':{'charge': entry.charge_state}}
                self.defects_for_relax_checker.append(entry_name)
                
        # # charged bulk defects
        st_siman = Structure()
        print('Preparing bulk charged defects for calculation')
        entry_name = f'{self.st_name}_clean'
        for charge in ['+1', '-1']:
            def_name = entry_name + f'_{charge}'
            if def_name in self.defects_for_calc:
                st_siman = Structure()
                # relaxed_st = st_siman.update_from_pymatgen(self.defect_gen.bulk_supercell._properties['relaxed_structure'])
                relaxed_st = st_siman.update_from_pymatgen(self.defect_gen.bulk_supercell)
                structures_dict[def_name] = {'st_siman': relaxed_st, 'params':{'charge': float(charge)}}
                self.defects_for_relax_checker.append(def_name)                

        for compl_defects in [self.frenkel_defects, self.schottky_defects, self.another_defects]:
            if compl_defects:
                for key, value in compl_defects.items():
                    if value:
                        if key in self.defects_for_calc:
                            if isinstance(value, dict):
                                st_siman = Structure()
                                structures_dict[key] = {'st_siman': st_siman.update_from_pymatgen(value['structure']), 'params': value['params']}
                                self.defects_for_relax_checker.append(key)
                            else:
                                st_siman = Structure()
                                structures_dict[key] = {'st_siman': st_siman.update_from_pymatgen(value), 'params':{}}
                                self.defects_for_relax_checker.append(key)

        bulk_supercell_name = f'{self.st_name}_bulk_supercell'
        if bulk_supercell_name in self.defects_for_calc:
            st_pymatgen = self.defect_gen.bulk_supercell #._properties['relaxed_structure']
            st_siman = Structure()                           
            structures_dict[bulk_supercell_name] = {'st_siman': st_siman.update_from_pymatgen(st_pymatgen), 'params':{}}
            self.defects_for_relax_checker.append(bulk_supercell_name)

        self.siman_runner(base_dir=self.siman_dir_defets, setlist=setlist, structures_dict=structures_dict)


    def siman_checker(self, base_dir, setlist, structures_list, required_files=None):
        from siman.calc_manage import res_loop
        from siman import header
        from siman.header import db
        from siman.database import read_database
        from siman.header import _update_configuration

        _update_configuration(self.siman_config, pfolder=base_dir)

        # header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()

        calculated_structures = []
        unfinished_structures = []

        for calc_name in structures_list:
            try:
                res = res_loop(calc_name, setlist, 1, up='up2')
                if res != ({}, []):
                    calc = db[str(calc_name) + f'.{setlist}.1']
                    if calc.maxforce / 1000 <= calc.set.tolmxf:
                        calculated_structures.append(calc_name)
                        if required_files:
                            for file in required_files:
                                calc.get_file(file, nametype='asoutcar')
                                SimanDefectsAnalyzer.remove_prefix_os(file)
                    else:
                        print(f'{calc_name} relaxation is unfinish')
                        unfinished_structures.append(calc_name)

            except Exception as e:
                print(f"Error {e}")
        
        return calculated_structures, unfinished_structures


    def check_competing_phases(self, setlist='sp'):
        import os
        import shutil

        calculated_structures, _ = self.siman_checker(base_dir=self.siman_dir_phases, setlist=setlist, 
                                                   structures_list=self.phases_for_checker, required_files=['vasprun.xml'])
        
        if calculated_structures:
            self.phases_for_checker = list(set(self.phases_for_checker) - set(calculated_structures))

            self.calculated_phases.extend(calculated_structures)
            self.calculated_phases = list(set(self.calculated_phases))
        
            os.makedirs(self.input_phases_folder, exist_ok=True)

            for root, dirs, files in os.walk(self.siman_dir_phases):
                for file in files:
                    if 'vasprun.xml' in file:
                        st_name = root.split('/')[-1].replace(f'.{setlist}', '')
                        src_file = os.path.join(root, file)

                        dest_dir = os.path.join(self.input_phases_folder, f"{st_name}_EaH_0.000", "vasp_std")
                        os.makedirs(dest_dir, exist_ok=True)

                        dest_file = os.path.join(dest_dir, "vasprun.xml")
                        shutil.copy(src_file, dest_file)
                        os.remove(src_file)
    

    def check_bulk_dos(self, dos_setlist='dos'):
        from siman.calc_manage import res_loop
        from siman import header
        from siman.header import db
        from siman.database import read_database
        from siman.header import _update_configuration

        from pathlib import Path
        import os

        _update_configuration(self.siman_config, pfolder=self.siman_dir_bulk)

        # header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
        header.PATH2SHELVE_DBSUP = f'{self.siman_dir_bulk}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{self.siman_dir_bulk}/only_calc.gdbm3'

        read_database()

        calc_name = f'{self.st_name}_bulk.ifc'

        res_loop(calc_name, dos_setlist, 1, up='up2')
        calc = db[str(calc_name) + f'.{dos_setlist}.1']
        calc.get_file('vasprun.xml', nametype='asoutcar')
        calc.path['xml'] = SimanDefectsAnalyzer.remove_prefix_os(calc.path['xml'])

        calc.get_file('WAVECAR', nametype='asoutcar')
        calc.get_file('WAVECAR')

        folder = os.path.basename(calc.path['xml'])
        wavecar_file = list(folder.glob("*WAVECAR*"))[0]

        if wavecar_file:
            calc.path['wavecar'] = SimanDefectsAnalyzer.remove_prefix_os(wavecar_file)
        else:
            print('WAVECAR has not been read!')

        self.primitive_bulk_dos_filename = calc.path['xml']
        # self.wavecar_dos_filename = '/'.join(calc.path['xml'].split('/')[:-1]) + 'WAVECAR'
        
        
    def check_defects(self, setlist='relax_new'):
        import os
        import shutil

        calculated_structures, unfinished_structures = self.siman_checker(base_dir=self.siman_dir_defets, setlist=setlist, 
                                                   structures_list=self.defects_for_relax_checker, required_files=['vasprun.xml'])
        
        if calculated_structures:
            self.defects_for_relax_checker = list(set(self.defects_for_relax_checker) - set(calculated_structures) - set(unfinished_structures))
            calculated_structures = [st.replace('.if', '') for st in calculated_structures]
            self.calculated_defects = list(set(self.calculated_defects + calculated_structures))
            self.defects_unfinished_relax = list(set(self.defects_unfinished_relax + unfinished_structures))
            
            for root, dirs, files in os.walk(self.siman_dir_defets):
                for dir_name in dirs:
                    if setlist in dir_name:
                        calc_name = dir_name.replace(f'.{setlist}', '')
                        if calc_name in calculated_structures:
                            input_folder = os.path.join(root, dir_name)
                            output_folder = os.path.join(self.input_defects_folder, calc_name + '/vasp_std')

                            for file in os.listdir(input_folder):
                                try:
                                    file_path = os.path.join(input_folder, file)
                                    if os.path.isfile(file_path):
                                        if not os.path.exists(output_folder):
                                            os.makedirs(output_folder)
                                        if 'vasprun' in file:
                                            shutil.copy2(file_path, output_folder + '/vasprun.xml')
                                        if 'OUTCAR' in file:
                                            shutil.copy2(file_path, output_folder + '/OUTCAR')
                                except:
                                    pass
            
            if f'{self.st_name}_bulk_supercell' in calculated_structures:
                self.supercell_bulk_sp_filename = f'{self.input_defects_folder}/{self.st_name}_bulk_supercell/vasp_std/vasprun.xml'
            
            return calculated_structures, unfinished_structures
    

    def shakenbreak_generator(self, output_path=None, defect_gen=None):
        from shakenbreak.input import Distortions
        import os 

        if not defect_gen:
            defect_gen = self.defect_gen
        
        if not output_path:
            output_path = self.shakenbreak_folder

        distortions = Distortions(defect_gen)  
        defects_dict, metadata = distortions.write_vasp_files(output_path=output_path)
    

    def prepare_shakenbreak_defects_list(self, defects_list):
        import os
        from pathlib import Path
        import pandas as pd

        if not defects_list:
            defects_list = self.defects_for_calc_shakenbreak
        
        root_dir = Path(self.shakenbreak_folder)
        all_out = []

        for def_name in defects_list:
            defect_dirs = [p for p in root_dir.rglob(def_name) if p.is_dir()]

            if not defect_dirs:
                continue

            for defect_dir in defect_dirs:
                for sub in defect_dir.rglob("*"):
                    if not sub.is_dir():
                        continue

                    file_path = None
                    for f in sub.rglob("*"):
                        if 'POSCAR' in str(f):
                            file_path = f
                    if file_path is None:
                        continue

                    calc_name = def_name + '_' + str(file_path).split('/')[-2]

                    rec = {
                        "defect": def_name,
                        "defect_root": str(defect_dir),
                        "dir": str(sub),
                        "poscar_path": str(file_path),
                        "calc_name": calc_name
                    }
                    all_out.append(rec)

        df = pd.DataFrame([{k: v for k, v in r.items()} for r in all_out])
        df.to_csv(f'{self.shakenbreak_folder}/all_poscars_paths.csv')
        self.shakenbreak_poscars_df = df
    

    def calc_defects_shakenbreak(self, setlist, defects_for_calc=None):
        from siman.core.structure import Structure 
        from siman.inout import read_poscar
        import os

        if defects_for_calc:
            print('WARNING: You use manual list of defects')

        if not defects_for_calc:
            defects_for_calc = self.defects_for_calc_shakenbreak
        
        if not defects_for_calc:
            print('defects_for_calc is empty')
            return None
        
        if self.shakenbreak_poscars_df is None:
            print('self.shakenbreak_poscars_df is empty\nPlease, run the ' \
            'shakenbreak_generator() and prepare_shakenbreak_defects_list() functions')
        
        base_dir = self.siman_dir_shakenbreak
        os.makedirs(base_dir, exist_ok=True)
        
        structures_dict = {}

        for row in self.shakenbreak_poscars_df.itertuples(index=False):
            if row.defect in defects_for_calc:
                st_siman = Structure()
                st_siman  = read_poscar(st_siman, row.poscar_path)

                structures_dict[row.calc_name] = {'st_siman': st_siman, 'params': {'charge': float(row.defect.split('_')[-1])}}
                self.defects_for_relax_checker_shakenbreak.append(row.calc_name)
                
        self.siman_runner(base_dir=base_dir, setlist=setlist, structures_dict=structures_dict)
    

    def check_defects_shakebreak(self, setlist):
        import os
        import shutil

        base_dir = self.shakenbreak_folder

        calculated_structures, unfinished_structures = self.siman_checker(base_dir=base_dir, setlist=setlist, 
                                                   structures_list=self.defects_for_relax_checker_shakenbreak, required_files=['vasprun.xml', 'CHGCAR'])
        
        if calculated_structures:
            self.defects_for_relax_checker_shakenbreak = list(set(self.defects_for_relax_checker_shakenbreak) - set(calculated_structures) - set(unfinished_structures))
            calculated_structures = [st.replace('.if', '') for st in calculated_structures]
            self.calculated_defects_shakenbreak = list(set(self.calculated_defects_shakenbreak + calculated_structures))
            self.defects_unfinished_relax_shakenbreak = list(set(self.defects_unfinished_relax_shakenbreak + unfinished_structures))
            
        return calculated_structures, unfinished_structures
    

    def extract_energies_shakenbreak(self, setlist, file_name=None):
        import pandas as pd
        from siman import header
        from siman.database import read_database
        from siman.header import _update_configuration
        from siman.calc_manage import res_loop

        base_dir = self.siman_dir_shakenbreak

        if not self.calculated_defects_shakenbreak:
            print('self.calculated_defects_shakenbreak is empty')
            return None

        _update_configuration(self.siman_config, pfolder=base_dir)

        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()

        rows_out = []

        for row in self.shakenbreak_poscars_df.itertuples(index=False):
            if row.calc_name in self.calculated_defects_shakenbreak:
                res_loop(row.calc_name, setlist, 1, up='up2')
                calc = header.db[f'{row.calc_name}.{setlist}.1']
                energy = calc.energy_free

                rows_out.append({
                    'calc_name': row.calc_name,
                    'energy': energy,
                    'poscar_path': row.poscar_path,
                })

        df_res = pd.DataFrame(rows_out)

        df_res['defect'] = df_res['poscar_path'].apply(
            lambda x: x.split('/')[-3]
        )

        if not file_name:
            file_name = f'{self.shakenbreak_folder}/result.csv'
        
        self.shakenbreak_results_df = df_res
        df_res.to_csv(file_name)

    
    def find_minimum_shakenbreak(self, update_defet_gen=True):
        from pymatgen.core import Structure as Structure_pym

        if self.shakenbreak_results_df is None:
            print('self.shakenbreak_results_df is empty')

        idx_min = self.shakenbreak_results_df.groupby('defect')['energy'].idxmin()
        min_energy_rows = self.shakenbreak_results_df.loc[idx_min].reset_index(drop=True)

        print("Defects with minimum energy:")
        print(min_energy_rows[['defect', 'energy', 'calc_name']])

        if update_defet_gen:
            for row in min_energy_rows.itertuples(index=False):
                st_pym = Structure_pym.from_file(row.poscar_path)
                self.defect_gen.defect_entries[row.defect].defect_supercell = st_pym #проверить!!!!
                self.defect_gen.defect_entries[row.defect].defect_supercell._properties['shakenbreak_configure'] = row.calc_name
        
        return min_energy_rows
    

    def find_main_phase(self, setlist='relax_new_3'):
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
        low_energy = float('inf')

        # for entry in self.competing_phases.entries:
        #     formula = entry.composition.reduced_formula
        #     print(formula, self.st_name)
        #     print(formula == self.st_name)
        #     if formula == self.st_name:
        #         mp_id = entry.data['material_id']
        #         calc_name = f'{formula}_{mp_id}'
        for calc_name in self.calculated_phases:
            if self.st_name == calc_name.split('_')[0]:
                calc = db[calc_name + f'.{setlist}.1']

                energy = calc.energy_free / calc.end.natom
                if low_energy > energy:
                    low_energy = energy
                    main_phase_st = calc.end
                    main_calc_name = calc_name

                    folder_path = '/'.join(calc.path['output'].split('/')[:-1])
                    for file in os.listdir(folder_path):
                        if 'CONTCAR' in file:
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
        import numpy as np

        if not self.main_phase['mp_id']:
            print('main phase mp_id is not defined')
            return None

        with MPRester(self.api_key) as mpr:
            dielectric_doc = mpr.materials.dielectric.search(material_ids=self.main_phase['mp_id'])

        if dielectric_doc:
            # self.dielectric = [list(inner_tuple) for inner_tuple in dielectric_doc[0].total]
            self.dielectric = np.array(dielectric_doc[0].total)
            return self.dielectric
        else:
            print('No dielectric data found in Materials Project for this material\nPlease, call calc_dielectric() and extract_dielectric_tensor() methods')
            return None
    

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

        base_dir = f'{self.st_name}/dielectric'
        calc_name = f'{self.st_name}_dielectric'

        _update_configuration(self.siman_config, pfolder=base_dir)

        # header.CLUSTERS['razor128']['homepath'] = '/home/t.kobernik/'
        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()

        try:
            res = res_loop(calc_name, setlist, 1, up='up2')
            if res != ({}, []):
                    calc = db[str(calc_name) + f'.{setlist}.1']
                    self.dielectric_filename = calc.path['output']
        except Exception as e:
            print(f"Error {e}")
    

    def extract_dielectric_tensor(self, outcar_file):
        """
        Extract dielectric tensors from VASP OUTCAR file.
        INPUT:
            outcar_file: Path to OUTCAR file
        OUTPUT:
            optic_tensor, ionic_tensor, total_tensor - 3x3 numpy arrays
        """
        import re
        import os
        import numpy as np

        if not outcar_file or not os.path.isfile(outcar_file):
            print('Invalid OUTCAR file path')
            return None, None, None
        
        try:
            with open(outcar_file, 'r') as f:
                content = f.read()
        except (IOError, OSError, UnicodeDecodeError) as e:
            print(f'Error reading file: {e}')
            return None, None, None
        
        patterns = {
            'optic': r'MACROSCOPIC STATIC DIELECTRIC TENSOR \(including local field effects in DFT\)\s+-+\s+([\d\s\.\-]+)\s+-+',
            'ionic': r'MACROSCOPIC STATIC DIELECTRIC TENSOR IONIC CONTRIBUTION\s+-+\s+([\d\s\.\-]+)\s+-+'
        }
        
        def parse_tensor(tensor_text):
            rows = []
            for line in tensor_text.strip().split('\n'):
                numbers = line.strip().split()
                if len(numbers) >= 3:
                    try:
                        row = [float(x) for x in numbers[:3]]
                        rows.append(row)
                        if len(rows) == 3:
                            break 
                    except ValueError:
                        continue
            return np.array(rows) if len(rows) == 3 else None
        
        optic_match = re.search(patterns['optic'], content)
        ionic_match = re.search(patterns['ionic'], content)
        
        optic_tensor = parse_tensor(optic_match.group(1)) if optic_match else None
        ionic_tensor = parse_tensor(ionic_match.group(1)) if ionic_match else None
        
        total_tensor = None
        if optic_tensor is not None and ionic_tensor is not None:
            total_tensor = optic_tensor + ionic_tensor
        
        return optic_tensor, ionic_tensor, total_tensor
    

    def read_dielectric_tensors_as_AMSET(self, filename):
        import numpy as np
        
        with open(filename, 'r') as f:
            lines = f.readlines()

        found_blocks = 0
        tensors = []

        for i, line in enumerate(lines):
            if "MACROSCOPIC STATIC DIELECTRIC TENSOR" in line:
                tensor_block = lines[i+2:i+5]
                tensor = []

                for l in tensor_block:
                    tensor.append([])
                    for x in l.split():
                        tensor[-1].append(round(float(x), 6))
                tensor = np.array(tensor, dtype=np.float64)
                tensors.append(tensor)
                found_blocks += 1

                if found_blocks == 2:
                    break

        if found_blocks < 2:
            raise ValueError("File has to contain two blocks of dielectric tensors.")

        high_freq_dielectric = tensors[0]
        static_dielectric = tensors[1] + tensors[0]

        self.dielectric = static_dielectric

        return high_freq_dielectric, static_dielectric
    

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
        self.competing_phases_analyser = cp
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
    

    def defects_generation(self, extrinsic=[]):
        from doped.generation import DefectsGenerator

        if extrinsic:
            self.defect_gen = DefectsGenerator(self.main_phase['POSCAR_path'], 
                                            charge_state_gen_kwargs={'padding':0},
                                            supercell_gen_kwargs={  
                                                # "force_cubic": True,
                                                # "min_image_distance": 15,  
                                                "force_diagonal": True}, # можно изменить на кубическую суперячейку
                                            extrinsic=extrinsic,
                                            )
        else:
            self.defect_gen = DefectsGenerator(self.main_phase['POSCAR_path'], 
                                            charge_state_gen_kwargs={'padding':0},
                                            supercell_gen_kwargs={  
                                                # "force_cubic": True,
                                                # "min_image_distance": 15,  
                                                "force_diagonal": True}, # можно изменить на кубическую суперячейку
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
    #     defect_site = SDA_LiH2N.defect_gen.defect_entries['Li_H_0'].defect._defect_site
    #     defect_site_index = SDA_LiH2N.defect_gen.defect_entries['Li_H_0'].calculation_metadata.get("defect_site_index")  
    #     find_intersecting_atoms(SDA_LiH2N.defect_gen.defect_entries['Li_H_0'].defect_supercell, defect_site_index, int_site, tolerance=0.1)
    

    def sevennet_relaxation(self, save_dir=None):
        from pymatgen.io.ase import AseAtomsAdaptor
        # from sevenn.sevennet_calculator import SevenNetCalculator
        from sevenn.calculator import SevenNetCalculator
        from ase.optimize import FIRE
        from tqdm import tqdm
        import os

        os.makedirs(self.relaxed_defects_dir, exist_ok=True)

        adapter = AseAtomsAdaptor()
        # sevennet_cal = SevenNetCalculator("7net-0", device='cpu') 
        sevennet_cal = SevenNetCalculator(model="7net-mf-ompa", device='cpu', modal="mpa")

        total_defects = sum(len(defects_list) for defects_list in self.defect_gen.defects.values())
        progress_bar = tqdm(total=total_defects, desc="Processing", unit="defect")

        for entry_name, entry in self.defect_gen.defect_entries.items():
            if entry.charge_state == 0:
                if hasattr(entry.defect, 'relaxed_structure'):
                        print(f"{entry_name} already relaxed")
                else:
                    supercell_structure = entry.defect_supercell
                    st = adapter.get_atoms(supercell_structure)
                    st.calc = sevennet_cal
                    dyn = FIRE(st)
                    dyn.run(fmax=0.25)
                    entry.defect.energy_sevennet = st.get_potential_energy()

                    st.calc = None
                    new_st = adapter.get_structure(st)
                    clean_structure = new_st.copy() 
                    entry.defect.relaxed_structure = clean_structure

                    entry.defect.relaxed_structure.to(filename=f"{self.relaxed_defects_dir}/POSCAR_{entry_name}", fmt="poscar")

                progress_bar.update(1)
        
        #блок для bulk supercell
        st = adapter.get_atoms(self.defect_gen.bulk_supercell)
        st.calc = sevennet_cal
        dyn = FIRE(st)
        dyn.run(fmax=0.25)
        E_bulk = st.get_potential_energy()
        self.defect_gen.bulk_supercell._properties['energy_sevennet'] = E_bulk

        st.calc = None
        new_st = adapter.get_structure(st)
        clean_structure = new_st.copy() 
        self.defect_gen.bulk_supercell._properties['relaxed_structure'] = clean_structure

        self.defect_gen.bulk_supercell._properties['relaxed_structure'].to(filename=f"{self.relaxed_defects_dir}/POSCAR_bulk_supercell", fmt="poscar")

        progress_bar.update(1)
        progress_bar.close()

        if save_dir:
            import os
            import pickle

            os.makedirs(save_dir, exist_ok=True)
            file_path = os.path.join(save_dir, "defects_gen.pkl")

            with open(file_path, "wb") as f:
                pickle.dump(self.defect_gen, f)


    def _get_vbm_cbm_simple(self, file, occ_tol=1e-3):
        """
        VBM/CBM из eigenvalues по occupancies (все k, все спины).
        Возвращает (vbm, cbm, eg) в абсолютной энергетической шкале VASP (эВ).
        """
        import numpy as np
        from pymatgen.io.vasp import Vasprun

        vr = Vasprun(file, parse_eigen=True)
        vbm = -np.inf
        cbm = np.inf

        for spin, arr in vr.eigenvalues.items():
            energies = arr[:, :, 0]
            occs = arr[:, :, 1]

            occ_val = occs > (1.0 - occ_tol)
            occ_con = occs < occ_tol

            if occ_val.any():
                vbm = max(vbm, float(energies[occ_val].max()))
            if occ_con.any():
                cbm = min(cbm, float(energies[occ_con].min()))

        if not (vbm < cbm):
            raise ValueError(f"Не удалось определить корректный gap: vbm={vbm}, cbm={cbm}")

        return vbm, cbm, cbm - vbm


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
        
        thermo = DefectThermodynamics(defect_entries, 
                                      chempots=self.chempots, 
                                      vbm=vbm, 
                                      band_gap=gap, 
                                      bulk_dos=self.primitive_bulk_dos_filename, 
                                      check_compatibility = False)
        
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
        import os

        if not os.path.exists(self.initial_defects_dir):
            os.makedirs(self.initial_defects_dir)

        Frenkel_defects = {}
        for element in elements:
            print(f'-- For element {element} -- ')
            if not best_defects[element]['best_vac']['entry'] or not best_defects[element]['best_int']['entry']:
                print('Frenkel is not possible')
                Frenkel_defects[element] = None
                continue

            vacancies_list = best_defects[element]['best_vac']['entry'].equivalent_supercell_sites
            interstitials_list = best_defects[element]['best_int']['entry'].equivalent_supercell_sites

            # multiplicity = min(best_defects[element]['best_vac']['entry'].defect.multiplicity,
            #                    best_defects[element]['best_int']['entry'].defect.multiplicity,) # old version

            n1, n2 = len(vacancies_list), len(interstitials_list)
            dist_matrix = np.zeros((n1, n2))

            for i, s1 in enumerate(vacancies_list):
                for j, s2 in enumerate(interstitials_list):
                    dist_matrix[i, j] = s1.distance(s2)

            max_idx = np.unravel_index(np.argmax(dist_matrix), dist_matrix.shape)
            max_dist = dist_matrix[max_idx]
            print(f'Find Frenkel with distance {max_dist}')

            tol = 1e-6
            pairs = np.argwhere(np.isclose(dist_matrix, max_dist, atol=tol))
            multiplicity = len(pairs) #new version
            multiplicity_old = min(best_defects[element]['best_vac']['entry'].defect.multiplicity,
                                best_defects[element]['best_int']['entry'].defect.multiplicity,)

            print('=== Multiplicity Testing ===')
            print(f'New vertion: multiplicity = {multiplicity}')
            print(f'Old vertion: multiplicity = {multiplicity_old}')

            vac = vacancies_list[max_idx[0]]
            inter = interstitials_list[max_idx[1]]
            print (f'Vac site: {vac.frac_coords}, Inter site: {inter.frac_coords}')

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

            struct_with_frenkel.to(filename=f"{self.initial_defects_dir}/POSCAR_{'frenk_' + element}", fmt="poscar")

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
        import os

        if not os.path.exists(self.initial_defects_dir):
            os.makedirs(self.initial_defects_dir)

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
                # schottky_name = schottky_name + f'{dict_info['element']}{dict_info['count']}'
                schottky_name += f"{dict_info['element']}{dict_info['count']}"

            struct_with_schottky._properties['ref_site'] = nearest_sites['ref_site']
            struct_with_schottky._properties['all_sites'] = vacancies_for_remove
            struct_with_schottky._properties['multiplicity'] = nearest_sites['multiplicity']
            struct_with_schottky._properties['element_changes'] = element_changes
            structures_with_Schottky[schottky_name] = struct_with_schottky

            struct_with_schottky.to(filename=f"{self.initial_defects_dir}/POSCAR_{schottky_name}", fmt="poscar")
        
        self.schottky_defects = structures_with_Schottky

        return structures_with_Schottky, vacancies, combinations
    

    def create_another_defects(self, another_defect_name, charge, 
                                first_name, second_name, elements_first=None, elements_second=None, 
                                distance_mode='max'):
        '''
        Создает комплексный дефект из любой комбинации двух базовых дефектов: вакансия/межузельник/замещение.

        По умолчанию находятся дефекты на максимальном расстоянии друг от друга, посредством параметра distance_mode 
        можно изменить на нахождение минимального расстояния между дефектами.

        INPUTS:
        - another_defect_name (str) - полное название создаваемого дефекта, должно содерржать в конце заряд, like 'Li_i+v_Li_0'

        - charge (int) - заряд дефекта

        - first_name, second_name (str) - имена первого и второго дефекта, соответствующих ключам из self.defect_gen
                                            !!! Порядок дефектов важен, не путать при задании последующих параметров !!!
        
        - elements_first, elements_second (dict) - словари с ключами 'del', 'add' - строками задаем, какие элемменты надо удалить или добавить 

        - distance_mode (str) - показывает, на максимальном или минимальном удалении друг от друга располагаем дефекты 
                                (принимает значения 'max' или 'min')

        '''

        from pymatgen.core.periodic_table import Specie
        from pymatgen.core import Element
        import numpy as np
        from doped.core import Substitution
        from doped.core import Interstitial
        from doped.core import Vacancy

        if elements_first is None:
            elements_first = {'add': None, 'del': None}
        if elements_second is None:
            elements_second = {'add': None, 'del': None}

        first = self.defect_gen[first_name]
        second = self.defect_gen[second_name]

        first_list = first.equivalent_supercell_sites
        second_list = second.equivalent_supercell_sites

        n1, n2 = len(first_list), len(second_list)
        dist_matrix = np.zeros((n1, n2))

        for i, s1 in enumerate(first_list):
            for j, s2 in enumerate(second_list):
                dist_matrix[i, j] = s1.distance(s2)

        if distance_mode == 'max':
            idx = np.unravel_index(np.argmax(dist_matrix), dist_matrix.shape)
        elif distance_mode == 'min':
            idx = np.unravel_index(np.argmin(dist_matrix), dist_matrix.shape)
        else:
            raise ValueError("distance_mode must be 'max' or 'min'")

        dist = dist_matrix[idx]

        first_site = first_list[idx[0]]
        second_site = second_list[idx[1]]
        print (f'first site: {first_site.frac_coords}, second site: {second_site.frac_coords}')

        tol = 1e-6
        pairs = np.argwhere(np.isclose(dist_matrix, dist, atol=tol))

        print(f"Target distance: {dist}")
        print(f"Number of pairs with this distance: {len(pairs)}")

        def apply_defect(host_structure, defect_type, defect, site, element_add=None):
            '''
            Вспомогательная функция, которая создает дефект в host структуре в соотвествие с типом этого дефекта.
            
            defect_type (str):
                - vac (вакансия)
                - inter (межузельник)
                - subst (замещение)
            '''

            if defect_type in ('vac', 'subst'):
                SimanDefectsAnalyzer.remove_atom_by_coords(host_structure, site.frac_coords)
            if defect_type in ('inter', 'subst') and element_add is not None:
                inter_oxi = defect.oxi_state
                specie = Specie(element_add, oxidation_state=inter_oxi)
                host_structure.append(specie, site.frac_coords, coords_are_cartesian=False)
        
        struct_with_defect = SimanDefectsAnalyzer.deepcopy_pymatgen_structure(self.defect_gen.bulk_supercell)
        element_changes = {}

        for defect, site, elements_set in [(first, first_site, elements_first), (second, second_site, elements_second)]:
            if isinstance(defect.defect, Vacancy):
                defect_type = 'vac'
            elif isinstance(defect.defect, Interstitial):
                defect_type = 'inter'
            elif isinstance(defect.defect, Substitution):
                defect_type = 'subst'
            
            apply_defect(struct_with_defect, defect_type, defect.defect, site, element_add=elements_set['add'])

            for key, el in elements_set.items():
                print(key, el)
                if el is not None:
                    if Element(el) not in element_changes.keys():
                        element_changes[Element(el)] = 0
                    if key == 'del':
                        element_changes[Element(el)] = element_changes[Element(el)] - 1
                    elif key == 'add':
                        element_changes[Element(el)] = element_changes[Element(el)] + 1
            
        print('element_changes:   ', element_changes)

        struct_with_defect._properties['multiplicity'] = len(pairs)
        struct_with_defect._properties['ref_site'] = first_site
        struct_with_defect._properties['all_sites'] = [first_site, second_site]
        struct_with_defect._properties['element_changes'] = element_changes

        self.another_defects[another_defect_name] = {}
        self.another_defects[another_defect_name]['structure'] = struct_with_defect
        self.another_defects[another_defect_name]['params'] = {'charge': float(charge)}
    

    def frenkel_schottky_defects_prerelax(self):
        from pymatgen.io.ase import AseAtomsAdaptor
        # from sevenn.sevennet_calculator import SevenNetCalculator
        from sevenn.calculator import SevenNetCalculator
        from ase.optimize import FIRE
        from tqdm import tqdm
        import os

        if not os.path.exists(self.relaxed_defects_dir):
            os.makedirs(self.relaxed_defects_dir)

        adapter = AseAtomsAdaptor()
        # sevennet_cal = SevenNetCalculator("7net-0", device='cpu') 
        sevennet_cal = SevenNetCalculator(model="7net-mf-ompa", device='cpu', modal="mpa")

        comb_defects = [self.frenkel_defects, self.schottky_defects, self.another_defects]

        for defects_dict in comb_defects:
            if defects_dict:
                for defect_name, structure in defects_dict.items():
                    if structure:
                        print(f"Processing defect: {defect_name}")
                        st = adapter.get_atoms(structure)
                        st.calc = sevennet_cal
                        dyn = FIRE(st)
                        dyn.run(fmax=0.25)

                        st.calc = None
                        new_st = adapter.get_structure(st)
                        clean_structure = new_st.copy()

                        defects_dict[defect_name] = clean_structure
                        clean_structure.to(filename=f"{self.relaxed_defects_dir}/POSCAR_{defect_name}", fmt="poscar")
    

    def create_complex_defects(self, save_dir=None):
        """Обертка для создания и предреласации дефектов Френкеля и Шоттки"""
        self.obtain_best_defects()
        self.get_Frenkel_defects(best_defects=self.best_defects, elements=self.elements)
        self.get_Schottky_defects(best_defects=self.best_defects, elements=self.elements)
        self.frenkel_schottky_defects_prerelax()

        if save_dir:
            import os
            import pickle

            os.makedirs(save_dir, exist_ok=True)

            with open(os.path.join(save_dir, "best_defects.pkl"), "wb") as f:
                pickle.dump(self.best_defects, f)

            with open(os.path.join(save_dir, "frenkel_defects.pkl"), "wb") as f:
                pickle.dump(self.frenkel_defects, f)

            with open(os.path.join(save_dir, "schottky_defects.pkl"), "wb") as f:
                pickle.dump(self.schottky_defects, f)
    

    def create_custom_defect_entries(self, dp=None, setlist='relax_new_3'):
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

        if self.frenkel_defects and self.schottky_defects:
            merge_dict = self.frenkel_defects | self.schottky_defects
        else:
            if not self.schottky_defects:
                merge_dict = self.frenkel_defects
            if not self.frenkel_defects:
                merge_dict = self.schottky_defects
        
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
                            defect_vasprun_path=os.path.join(self.input_defects_folder, f'{name}/vasp_std/vasprun.xml'),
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
                    defect_vasprun_path=f'{self.siman_dir_defets}/{self.st_name}_clean_{charge}/{self.st_name}_clean_{charge}.{setlist}/1.vasprun.xml',
                    charge_state=charge,
                    defect_structure=bulk_supercell,
                    equivalent_sites=[self.defect_gen.defects['vacancies'][0].structure.sites[0]],
                    symmetry_default = 'C1'
                )
                dp.defect_dict[name] = defect_entry
        
        if self.another_defects:
            for full_name, dict_defect in self.another_defects.items():
                name = '_'.join(full_name.split('_')[:-1])
                manual_defect = dict_defect['structure']
                # try:
                defect_entry = _create_defect_entry(
                    name=full_name,
                    bulk_supercell=bulk_supercell,
                    structure=bulk_supercell,
                    site=manual_defect._properties['ref_site'],
                    multiplicity=manual_defect._properties['multiplicity'],
                    element_changes=manual_defect._properties['element_changes'],
                    defect_vasprun_path=os.path.join(self.input_defects_folder, f'{full_name}/vasp_std/vasprun.xml'),
                    charge_state=dict_defect['params']['charge'],
                    defect_structure=manual_defect,
                    equivalent_sites=[manual_defect._properties['ref_site']],
                    # symmetry_default = 'C1'
                )
                dp.defect_dict[full_name] = defect_entry

                # except Exception as e:
                #     print(f"Error {e}")
    
        return dp
 
    
    def determine_defect_parser(self, bulk_path=None):
        from doped.analysis import DefectsParser

        self.dp = DefectsParser(self.input_defects_folder, dielectric=self.dielectric, 
                                bulk_path=self.primitive_bulk_dos_filename, bulk_band_gap_vr=self.primitive_bulk_dos_filename)

    
    def get_defect_thermodynamics(self, update_dp=False, finall_filter=False, setlist='relax_new_3', gap=None):
        import copy 

        if not self.dp or update_dp:
            self.determine_defect_parser()
            self.dp = self.create_custom_defect_entries(dp=self.dp, setlist=setlist)
        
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

        vbm, _, gap_band = self._get_vbm_cbm_simple(self.primitive_bulk_dos_filename)
        if not gap:
            gap = gap_band
        print(gap)

        thermo = dp.get_defect_thermodynamics(chempots=self.chempots,
                                              el_refs=self.chempots['elemental_refs'],
                                              vbm=vbm,
                                              band_gap=gap,
                                              bulk_dos=self.primitive_bulk_dos_filename)
        # thermo.bulk_dos = self.primitive_bulk_dos_filename
        # thermo.vbm = vbm
        # thermo.band_gap = gap

        self.thermo = thermo

        return dp.defect_dict
        

    def get_formation_energies(self, limit_type='Li-rich', temperature=300, fermi_level=None):
        if not fermi_level:
            fermi_level = self.thermo.get_equilibrium_fermi_level(chempots=self.chempots, limit=limit_type, temperature=temperature)
        formation_energy_df = self.thermo.get_formation_energies(limit=limit_type, fermi_level=fermi_level)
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
    

    def save_results(self, root_dir, file_name, back_up=True):
        import os
        import pickle

        os.makedirs(root_dir, exist_ok=True)
        file_path = os.path.join(root_dir, file_name)

        with open(file_path, "wb") as f:
            pickle.dump(self, f)
        
        if back_up:
            try:
                with open(file_path, "rb") as f:
                    test = pickle.load(f)
                if test:
                    os.makedirs(f'{root_dir}_backup', exist_ok=True)
                    with open(os.path.join(f'{root_dir}_backup', file_name), "wb") as f:
                        pickle.dump(self, f)
                else:
                    print('Backup not created due to error during loading saved file')
            except Exception as e:
                print(f'Backup not created due to error: {e}')


    @staticmethod
    def load_results(file_path):
        import pickle
        with open(file_path, "rb") as f:
            return pickle.load(f)