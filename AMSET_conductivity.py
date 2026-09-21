class AMSETConduct():
    from typing import Any, Iterable
    
    def __init__(self, st_name, api_key, 
                 mp_id,
                 e_conc, h_conc,
                 temperatures=[300],
                 interpolation_factor=10,
                 siman_config='/Users/irinabrodyagina/Desktop/defects_clean/simanrc.py',
                 ):
        import os
        self.st_name = st_name
        self.mp_id = mp_id
        self.siman_config = siman_config
        self.api_key = api_key

        self.base_dir = os.path.join(self.st_name, 'conductivity')
        self.AMSET_settings_path = os.path.join(self.base_dir, 'AMSET_input')

        self.elastic_constant = None #tensor
        self.piezoelectric_constant = None #tensor

        self.e_conc = e_conc
        self.h_conc = h_conc
        self.doping = None

        self.temperatures = temperatures

        self.high_frequency_dielectric = None #tensor
        self.static_dielectric = None #tensor
        
        self.deform_base_dir = None
        self.input_deform_folder = None
        self.siman_dir_deforms = None
        self.deforms_for_checker = []
        self.calculated_deforms = []
        self.siman_keys = []

        self.siman_dir_piezo = os.path.join(self.base_dir, 'piezo_siman_calc')

        self.piezo_constant = None
        self.phonon_freq = None

        self.vasprun_dos_file = None
        self.wavecar_path = None
        self.wavefunction_file = None
        self.POTCAR_file = None
        self.POSCAR_file = None
        self.deformation_pots_file = None

        self.interpolation_factor = interpolation_factor
        self.symprec = None #симметрия
        self.zero_weighted_kpoints = 'drop' #или 'keep' - по умолчанию drop, но можно попробовать keep для сравнения

        self.soc = None #spin-orbit coupling

        self.scattering_type = ["IMP", "ADP"] # 'POP', 'PIE'
    
        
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
        
    
    def siman_runner(self, base_dir, setlist, structures_dict):
        from siman.calc_manage import add_loop
        from siman.set_functions import read_vasp_sets
        import project_sets
        from siman.database import read_database, write_database
        from siman.header import _update_configuration
        import os

        _update_configuration(self.siman_config)
        os.makedirs(base_dir, exist_ok=True)

        from siman import header
        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()
        read_vasp_sets(project_sets.user_vasp_sets, override_global = 1)

        for calc_name, st_dict in structures_dict.items():
            folder = f'{base_dir}/{calc_name}'

            try:
                add_loop(calc_name, setlist=setlist, verlist=1, params={**st_dict['params']}, 
                                input_st=st_dict['st_siman'], it_folder=folder, savefile='xocl', run=False)
                    
            except Exception as e:
                print(f"Error {e}")
    

    def siman_checker(self, base_dir, setlist, structures_list, required_files=None):
        from siman.calc_manage import res_loop
        from siman import header
        from siman.header import db
        from siman.database import read_database
        from siman.header import _update_configuration

        _update_configuration(self.siman_config, pfolder=base_dir)

        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()

        calculated_structures = []
        unfinished_structures = []

        for calc_name in structures_list:
            try:
                res = res_loop(calc_name, setlist, 1, up='up2')
                if res != ({}, []):
                    
                    siman_key = str(calc_name) + f'.{setlist}.1'
                    self.siman_keys.append(siman_key)
                    self.siman_keys = list(set(self.siman_keys))

                    calc = db[siman_key]
                    calculated_structures.append(calc_name)
                    if required_files:
                        for file in required_files:
                            calc.get_file(file, nametype='asoutcar')
                            calc.get_file(file) #костыль, чтобы подтягивалось и WAVECAR, и 1.WAVECAR
                            # SimanDefectsAnalyzer.remove_prefix_os(file)
                    else:
                        print(f'{calc_name} relaxation is unfinish')
                        unfinished_structures.append(calc_name)

            except Exception as e:
                print(f"Error {e}")
        
        return calculated_structures, unfinished_structures

    
    def download_data_from_MP(self):
        from mp_api.client import MPRester
        import numpy as np

        with MPRester(self.api_key) as mpr:
                elasticity_doc = mpr.materials.elasticity.search(material_ids=self.mp_id)
                dielectric_doc = mpr.materials.dielectric.search(material_ids=self.mp_id)

        if dielectric_doc:
            self.high_frequency_dielectric = np.array(dielectric_doc[0].electronic)
            self.static_dielectric = np.array(dielectric_doc[0].total)
            print(f'\nDielectric tensors succesfully dowloaded\n\nhigh_frequency = \n {self.high_frequency_dielectric}, \nstatic = \n {self.static_dielectric}')
        else:
            print('\nNo dielectric data found in Materials Project')
            return None
        
        if elasticity_doc:
            self.elastic_constant = np.array(elasticity_doc[0].elastic_tensor)
            print(f'\nElastic_tensor succesfully dowloaded\n{self.elastic_constant}')
        else:
            print('\nNo elastic data found in Materials Project')
            return None
    

    def prepare_wavefunctions(self):
        if not self.wavecar_path:
            print('No path to WAVECCAR; add it to self.wavecar_path')
            return 0

        import subprocess
        import shutil
        import os

        folder_path = '/'.join(self.wavecar_path.split('/')[:-1])

        if os.path.exists(self.wavecar_path):
            if not os.path.exists(f'{folder_path}/vasprun.xml'):
                shutil.copy(f'{folder_path}/1.vasprun.xml', f'{folder_path}/vasprun.xml') #костыль - исправить на уровне симана в SDA
            subprocess.run(['amset', 'wave'], cwd=folder_path, check=True)
            os.remove(self.wavecar_path)
            self.wavecar_path = None
        else:
            print(f'File {self.wavecar_path} does not exist')
        
        if not os.path.exists(self.AMSET_settings_path):
            os.makedirs(self.AMSET_settings_path)
        
        shutil.move(f'{folder_path}/wavefunction.h5', f'{self.AMSET_settings_path}/wavefunction.h5')
        shutil.copy(f'{folder_path}/vasprun.xml', f'{self.AMSET_settings_path}/vasprun.xml')
        shutil.copy(f'{folder_path}/POTCAR', f'{self.AMSET_settings_path}/POTCAR')

        self.wavefunction_file = f'{self.AMSET_settings_path}/wavefunction.h5'
        self.vasprun_dos_file = f'{self.AMSET_settings_path}/vasprun.xml'
        self.POTCAR_file = f'{self.AMSET_settings_path}/POTCAR'

        
    def prepare_amset_deformations(self, poscar_file):
        """
        Создаёт папку 'deformations' внутри self.base_dir,
        копирует туда POSCAR, и запускает 'amset deformations create'.

        Parameters:
        - base_dir (str): путь к рабочей директории, где будет создана поддиректория.
        - poscar_path (str): путь к исходному POSCAR файлу.
        """
        import os
        import shutil
        import subprocess

        deformations_dir = os.path.join(self.base_dir, 'deformations')
        os.makedirs(deformations_dir, exist_ok=True)

        self.deform_base_dir = deformations_dir
        self.siman_dir_deforms = os.path.join(self.base_dir, 'siman_deforms')
        self.input_deform_folder = os.path.join(self.base_dir, 'deforms_input')

        def_poscar = os.path.join(deformations_dir, 'POSCAR')
        shutil.copy(poscar_file, def_poscar)

        subprocess.run(['amset', 'deform', 'create'], cwd=deformations_dir, check=True)

        print(f"✔️ Deformations prepared in {deformations_dir}")
    

    def calc_deformations(self, setlist):
        import os
        from siman.calc_manage import smart_structure_read

        if not self.deform_base_dir:
            print('Deformation base directory not set. Run prepare_amset_deformations() first.')
            return 0
        
        structures_dict = {}
        for filename in os.listdir(self.deform_base_dir):
            if "POSCAR" in filename and os.path.isfile(os.path.join(self.deform_base_dir, filename)):
                num = 0
                if filename != 'POSCAR':
                    num = filename.split('-')[1]
                    if len(num) == 1:
                        num = '0' + num
                st_siman = smart_structure_read(os.path.join(self.deform_base_dir, filename))
                calc_name = f'{self.st_name}_{num}'
                structures_dict[calc_name] = {'st_siman': st_siman, 'params': {}}

                self.deforms_for_checker.append(calc_name)

        self.siman_runner(base_dir=self.siman_dir_deforms, setlist=setlist, structures_dict=structures_dict)
    

    def check_deformations(self, setlist):
        import os
        import shutil

        calculated_structures, unfinished_structures = self.siman_checker(base_dir=self.siman_dir_deforms, setlist=setlist, 
                                                   structures_list=self.deforms_for_checker, required_files=['vasprun.xml'])
        
        if calculated_structures:
            self.deforms_for_checker = list(set(self.deforms_for_checker) - set(calculated_structures) - set(unfinished_structures))
            self.calculated_deforms = list(set(self.calculated_deforms + calculated_structures))
            
            for root, dirs, files in os.walk(self.siman_dir_deforms):
                for dir_name in dirs:
                    if setlist in dir_name:
                        calc_name = dir_name.replace(f'.{setlist}', '')
                        if calc_name in calculated_structures:
                            deform_num = calc_name.split('_')[-1]
                            if len(deform_num) == 1:
                                deform_num = '0' + deform_num
                            input_folder = os.path.join(root, dir_name)
                            output_folder = os.path.join(self.input_deform_folder, f'def-{deform_num}')

                            for file in os.listdir(input_folder):
                                try:
                                    file_path = os.path.join(input_folder, file)
                                    if os.path.isfile(file_path):
                                        os.makedirs(output_folder, exist_ok=True)
                                        if 'vasprun' in file:
                                            shutil.copy2(file_path, output_folder + '/vasprun.xml')
                                        if 'OUTCAR' in file:
                                            shutil.copy2(file_path, output_folder + '/OUTCAR')
                                except:
                                    pass
            
            return calculated_structures, unfinished_structures
    

    def run_amset_deform_read(self, folder_name, calc_names):
        """
        Выполняет команду:
        amset deform read def_00 def_01 ... в указанной папке.

        Parameters:
        - folder_name (str): путь к рабочей папке
        """
        import subprocess
        import os
        import shutil

        nums = [name.split('_')[-1] for name in calc_names]
        nums.sort()
        deformation_files = [f"def-{num}" for num in nums]
            
        command = ['amset', 'deform', 'read'] + deformation_files

        subprocess.run(command, cwd=folder_name, check=True)

        deformation_pots_file = os.path.join(folder_name, 'deformation.h5')

        print("✔️ Команда выполнена успешно:", ' '.join(command))
        print(f"Результаты сохранены в файле: {deformation_pots_file}")

        shutil.copy(deformation_pots_file, f'{self.AMSET_settings_path}/deformation.h5')
        self.deformation_pots_file = os.path.join(self.AMSET_settings_path, 'deformation.h5')
    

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


    def _parse_3x3_block(self, lines, start_idx):
        """
        Parse 3 consecutive lines with 3 floats each.
        """
        block = []
        for i in range(start_idx, start_idx + 3):
            nums = [float(x) for x in lines[i].split()]
            if len(nums) < 3:
                raise ValueError(f"Cannot parse 3x3 block at line {i + 1}: {lines[i]!r}")
            block.append(nums[:3])
        return block


    def parse_dielectric_tensor(self, outcar_path):
        """
        Extract the ion-clamped dielectric tensor from OUTCAR:
        MACROSCOPIC STATIC DIELECTRIC TENSOR (including local field effects in DFT)

        Returns:
            3x3 list of floats
        """
        import re
        from pathlib import Path

        lines = Path(outcar_path).read_text(encoding="utf-8", errors="ignore").splitlines()

        pattern = "MACROSCOPIC STATIC DIELECTRIC TENSOR (including local field effects in DFT)"

        for i, line in enumerate(lines):
            if pattern in line:
                # Usually after title comes dashed line, then 3 data lines
                for j in range(i + 1, min(i + 6, len(lines))):
                    if re.match(r"^\s*-+\s*$", lines[j]):
                        return self._parse_3x3_block(lines, j + 1)

        raise ValueError("Dielectric tensor block not found in OUTCAR.")


    def parse_born_charges(self, outcar_path):
        """
        Extract Born effective charges from OUTCAR:
        BORN EFFECTIVE CHARGES (including local field effects)

        Returns:
            List of 3x3 tensors, one per ion:
            [
                [[...], [...], [...]],   # ion 1
                [[...], [...], [...]],   # ion 2
                ...
            ]
        """
        import re
        from pathlib import Path

        text = Path(outcar_path).read_text(encoding="utf-8", errors="ignore")
        lines = text.splitlines()

        header_regex = re.compile(
            r"BORN EFFECTIVE CHARGES\s*\(including local field effects\)", re.IGNORECASE
        )
        ion_regex = re.compile(r"^\s*ion\s+\d+\s*$", re.IGNORECASE)

        start_idx = None
        for i, line in enumerate(lines):
            if header_regex.search(line):
                start_idx = i
                break

        if start_idx is None:
            raise ValueError("Born effective charges block not found in OUTCAR.")

        born_tensors = []
        i = start_idx + 1

        while i < len(lines) and not ion_regex.match(lines[i]):
            i += 1

        while i < len(lines):
            if not ion_regex.match(lines[i]):
                break

            tensor = []
            for j in range(i + 1, i + 4):
                if j >= len(lines):
                    raise ValueError("Unexpected end of file while reading Born charges.")
                nums = [float(x) for x in lines[j].split()]
                if len(nums) < 3:
                    raise ValueError(f"Cannot parse Born tensor row at line {j + 1}: {lines[j]!r}")
                tensor.append(nums[1:4])

            born_tensors.append(tensor)
            i += 4

            while i < len(lines) and not lines[i].strip():
                i += 1

        if not born_tensors:
            raise ValueError("No Born tensors parsed from OUTCAR.")

        return born_tensors


    def format_phon_dielectric(self, diel):
        """
        Format dielectric tensor for INCAR PHON_DIELECTRIC.
        """
        flat = [f"{x:.8f}" for row in diel for x in row]
        return "PHON_DIELECTRIC = " + " ".join(flat)


    def format_phon_born_charges(self, borns):
        """
        Format Born charges for INCAR PHON_BORN_CHARGES.
        """
        flat = [f"{x:.8f}" for tensor in borns for row in tensor for x in row]
        return "PHON_BORN_CHARGES = " + " ".join(flat)


    def calc_piezoelectric_constant(self, setlist='piezo'):
        import os
        from siman.calc_manage import smart_structure_read

        os.makedirs(self.siman_dir_piezo, exist_ok=True)

        structures_dict = {}
        st_siman = smart_structure_read(self.POSCAR_file)
        calc_name = f'{self.st_name}_piezo'
        structures_dict[calc_name] = {'st_siman': st_siman, 'params': {}}

        self.siman_runner(base_dir=self.siman_dir_piezo, setlist=setlist, structures_dict=structures_dict)


    def check_piezoelectric_constant(self, setlist='piezo'):
        import os
        import shutil

        # calculated_structures, unfinished_structures = self.siman_checker(base_dir=self.siman_dir_piezo, setlist='piezo', 
        #                                            structures_list=[f'{self.st_name}_piezo'], required_files=['vasprun.xml'])
        
        from siman.calc_manage import res_loop
        from siman import header
        from siman.header import db
        from siman.database import read_database
        from siman.header import _update_configuration

        base_dir = self.siman_dir_piezo

        _update_configuration(self.siman_config, pfolder=base_dir)

        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()

        calc_name = f'{self.st_name}_piezo'
        try:
            res = res_loop(calc_name, setlist, 1, up='up2')
            if res != ({}, []):
                
                siman_key = str(calc_name) + f'.{setlist}.1'
                self.siman_keys.append(siman_key)
                self.siman_keys = list(set(self.siman_keys))

                calc = db[siman_key]
                calc.get_file('vasprun.xml', nametype='asoutcar')
                self.piezo_outcar_path = calc.path['output']
                self.piezo_vasprun_path = calc.path['xml']
                # SimanDefectsAnalyzer.remove_prefix_os('vasprun.xml')

                from pymatgen.io.vasp import Outcar
                import numpy as np

                out = Outcar(calc.path['output'])
                self.piezo_constant = out.piezo_tensor

                # # электронный вклад
                # out.read_piezo_tensor()
                # piezo_el = np.array(out.piezo_tensor)

                # # ионный вклад (заодно читает ionic dielectric)
                # out.read_lepsilon_ionic()
                # piezo_ion = np.array(out.piezo_ionic_tensor)

                # # полный пьезоэлектрический тензор
                # piezo_total = piezo_el + piezo_ion
                # AMSET_Li2Ta2OCl10.piezo_constant = piezo_total

                # print("electronic piezo tensor:")
                # print(piezo_el)

                # print("ionic piezo tensor:")
                # print(piezo_ion)

                # print("total piezo tensor:")
                # print(piezo_total)

        except Exception as e:
            print(f"Error {e}")


    def obtain_phonon_freq(self, folder_path):
        import subprocess
        import shutil

        shutil.copy(f'{self.piezo_outcar_path}', f'{folder_path}/OUTCAR')
        shutil.copy(f'{self.piezo_vasprun_path}', f'{folder_path}/vasprun.xml')

        result = subprocess.run(
            ["amset", "phonon-frequency"],
            cwd=folder_path,
            check=True,
            text=True,
            capture_output=True,
        )

        return result
    

    def calc_elastic(self, setlist='elastic', st_siman=None):
            import os
            from siman.calc_manage import smart_structure_read

            os.makedirs(self.siman_dir_elastic, exist_ok=True)

            structures_dict = {}

            if not st_siman:
                st_siman = smart_structure_read(self.POSCAR_file)

            calc_name = f'{self.st_name}_elastic'
            structures_dict[calc_name] = {'st_siman': st_siman, 'params': {}}

            self.siman_runner(base_dir=self.siman_dir_elastic, setlist=setlist, structures_dict=structures_dict)
    

    def check_elastic(self, setlist='elastic'):
        import os
        import shutil        
        from siman.calc_manage import res_loop
        from siman import header
        from siman.header import db
        from siman.database import read_database
        from siman.header import _update_configuration

        base_dir = self.siman_dir_elastic

        _update_configuration(self.siman_config, pfolder=base_dir)

        header.PATH2SHELVE_DBSUP = f'{base_dir}/calc.gdbm3'
        header.PATH2SHELVE_DB = f'{base_dir}/only_calc.gdbm3'

        read_database()

        calc_name = f'{self.st_name}_elastic'
        try:
            res = res_loop(calc_name, setlist, 1, up='up2')
            if res != ({}, []):
                
                siman_key = str(calc_name) + f'.{setlist}.1'
                self.siman_keys.append(siman_key)
                self.siman_keys = list(set(self.siman_keys))

                calc = db[siman_key]
                self.elastic_constant = calc.eltensor
                print("elastic tensor:")
                print(self.elastic_constant)

        except Exception as e:
            print(f"Error {e}")


    def save_results(self, root_dir, file_name):
        import os
        import pickle

        os.makedirs(root_dir, exist_ok=True)
        file_path = os.path.join(root_dir, file_name)

        with open(file_path, "wb") as f:
            pickle.dump(self, f)


    @staticmethod
    def load_results(file_path):
        import pickle
        with open(file_path, "rb") as f:
            return pickle.load(f)
    

    @staticmethod
    def _tolist(x: Any) -> Any:
        return x.tolist() if hasattr(x, "tolist") else x


    @staticmethod
    def _drop_none(d: dict) -> dict:
        return {k: v for k, v in d.items() if v is not None and v != [] and v != {}}


    @staticmethod
    def _dielectric_to_yaml(x: Any) -> float | list[list[float]]:
        """
        AMSET принимает или скаляр (изотропный случай), или 3x3 тензор.
        Если матрица == eps * I (и вне диагонали 0) → возвращаем eps.
        """
        x = AMSETConduct._tolist(x)
        if not (isinstance(x, list) and len(x) == 3 and all(isinstance(r, list) and len(r) == 3 for r in x)):
            return float(x) if isinstance(x, (int, float)) else x

        d = [float(x[i][i]) for i in range(3)]
        offdiag_zero = all(float(x[i][j]) == 0.0 for i in range(3) for j in range(3) if i != j)
        if offdiag_zero and d[0] == d[1] == d[2]:
            return float(d[0])

        return [[float(v) for v in row] for row in x]


    # @staticmethod
    # def _elastic_6x6(x: Any) -> list[list[float]]:
    #     """
    #     Вытаскиваем 6x6 Voigt:
    #     - если есть ieee_format → берём его
    #     - иначе raw
    #     - иначе ожидаем уже 6x6 список/массив
    #     """
    #     x = AMSETConduct._tolist(x)

    #     if isinstance(x, list) and len(x) == 1:
    #         x = x[0]

    #     for attr in ("ieee_format", "raw"):
    #         if hasattr(x, attr):
    #             m = getattr(x, attr)
    #             return [[float(v) for v in row] for row in m]

    #     # уже матрица
    #     if isinstance(x, list) and len(x) == 6 and all(isinstance(r, list) and len(r) == 6 for r in x):
    #         return [[float(v) for v in row] for row in x]

    #     raise ValueError("elastic_constant: cannot convert to 6x6 matrix for AMSET")


    @staticmethod
    def _to_6x6_float_matrix(x: Any, *, name: str = "elastic_constant") -> list[list[float]]:
        """
        Internal helper: converts list/array-like object to a strict 6x6 float matrix.
        """
        x = AMSETConduct._tolist(x)

        if isinstance(x, list) and len(x) == 1:
            x = x[0]

        if (
            isinstance(x, list)
            and len(x) == 6
            and all(isinstance(r, list) and len(r) == 6 for r in x)
        ):
            return [[float(v) for v in row] for row in x]

        raise ValueError(f"{name}: cannot convert to 6x6 matrix")


    @staticmethod
    def _vasp_elastic_to_amset_voigt(m: list[list[float]]) -> list[list[float]]:
        """
        Convert VASP OUTCAR elastic tensor order to AMSET standard Voigt order.

        VASP OUTCAR prints elastic constants as:
            XX YY ZZ XY YZ ZX

        AMSET expects the standard Voigt notation:
            XX YY ZZ YZ ZX XY

        Therefore the required permutation is:
            [XX, YY, ZZ, YZ, ZX, XY] = [0, 1, 2, 4, 5, 3]

        Source / developer clarification:
        Alex Ganose, AMSET developer, wrote on matsci.org:
        "The unit is GPa, so you will need to convert the VASP output from kbar.
        The format is the standard Voigt tensor notation. ...
        This means the VASP output will need to be reordered a little."
        https://matsci.org/t/the-elastic-constant-matrix-in-setting-yaml/36325
        """
        perm = [0, 1, 2, 4, 5, 3]
        return [[float(m[i][j]) for j in perm] for i in perm]


    @staticmethod
    def _elastic_6x6(
        x: Any,
        *,
        assume_vasp_order: bool = True,
    ) -> list[list[float]]:
        """
        Extract elastic constants as a 6x6 matrix for AMSET.

        Logic:
        1. If the object has `ieee_format`, use it directly.
           This is assumed to already be in standard Voigt notation.

        2. Else if the object has `raw`, treat it as raw VASP-like output and reorder:
              VASP:  XX YY ZZ XY YZ ZX
              AMSET: XX YY ZZ YZ ZX XY

        3. Else if a plain 6x6 list/array is provided:
           - if assume_vasp_order=True, treat it as VASP OUTCAR order and reorder;
           - if assume_vasp_order=False, treat it as already AMSET-ready standard Voigt.

        Important:
        AMSET expects elastic constants in GPa, not kBar.

        Developer clarification:
        Alex Ganose, AMSET developer, wrote that AMSET uses standard Voigt notation
        and that VASP OUTCAR elastic constants need to be reordered.
        https://matsci.org/t/the-elastic-constant-matrix-in-setting-yaml/36325
        """
        # Do not call _tolist before checking attributes:
        # otherwise objects with .ieee_format / .raw may be converted to plain lists
        # and the metadata will be lost.
        if isinstance(x, list) and len(x) == 1:
            x = x[0]

        # Preferred case: already standardized tensor.
        if hasattr(x, "ieee_format"):
            m = getattr(x, "ieee_format")
            return AMSETConduct._to_6x6_float_matrix(m, name="elastic_constant.ieee_format")

        # Raw elastic tensor, usually VASP-like order.
        if hasattr(x, "raw"):
            m = getattr(x, "raw")
            m = AMSETConduct._to_6x6_float_matrix(m, name="elastic_constant.raw")
            return AMSETConduct._vasp_elastic_to_amset_voigt(m)

        # Plain 6x6 matrix.
        m = AMSETConduct._to_6x6_float_matrix(x, name="elastic_constant")

        if assume_vasp_order:
            return AMSETConduct._vasp_elastic_to_amset_voigt(m)

        return m


    @staticmethod
    def _doping_list(e_conc: float | None, h_conc: float | None) -> list[float] | None:
        """
        Конвенция AMSET: дырки (+), электроны (-).
        """
        doping: list[float] = []
        if h_conc is not None:
            doping.append(+abs(float(h_conc)))
        if e_conc is not None:
            doping.append(-abs(float(e_conc)))
        return doping or None


    def amset_settings_dict(self) -> dict:
        """
        Возвращает dict, соответствующий settings.yaml AMSET.
        None/пустые значения не включаются.
        """
        settings = {
            "elastic_constant": None if self.elastic_constant is None else self._elastic_6x6(self.elastic_constant),
            "piezoelectric_constant": None if self.piezoelectric_constant is None else self._tolist(self.piezoelectric_constant),

            # "doping": self._doping_list(self.e_conc, self.h_conc),
            "doping": None if self.doping is None else self.doping,
            "temperatures": None if self.temperatures is None else list(self.temperatures),

            "static_dielectric": None if self.static_dielectric is None else self._dielectric_to_yaml(self.static_dielectric),
            "high_frequency_dielectric": None if self.high_frequency_dielectric is None else self._dielectric_to_yaml(self.high_frequency_dielectric),

            "deformation_potential": './deformation.h5',
            "wavefunction_coefficients": './wavefunction.h5',

            "interpolation_factor": self.interpolation_factor,
            "zero_weighted_kpoints": None if self.zero_weighted_kpoints is None else str(self.zero_weighted_kpoints),
            "symprec": None if self.symprec is None else float(self.symprec),

            "soc": None if self.soc is None else bool(self.soc),

            "pop_frequency": None if self.phonon_freq is None else float(self.phonon_freq),

            "scattering_type": self.scattering_type,

            "bandgap": None if self.bandgap is None else self.bandgap
        }
        return self._drop_none(settings)


    def write_amset_settings(self, folder_path):
        """
        folder_path: путь к папке, в которой будет создан settings.yaml
        """
        import yaml
        from pathlib import Path

        folder_path = Path(folder_path)
        folder_path.mkdir(parents=True, exist_ok=True)

        out_path = folder_path / "settings.yaml"

        with out_path.open("w", encoding="utf-8") as f:
            yaml.safe_dump(
                self.amset_settings_dict(),
                f,
                sort_keys=False,
                default_flow_style=False,
            )

        return out_path
    

    def run_amset(self, folder_path, chdir: bool = True, **run_kwargs):
        """
        Запускает AMSET в папке `folder_path` (там должен лежать settings.yaml и остальные входные файлы).

        Args:
            folder_path: путь к директории AMSET input/output.
            chdir: если True — временно делает os.chdir(folder_path) на время запуска
                (иногда удобно, если AMSET/зависимости ожидают относительные пути).
            **run_kwargs: пробрасывается в runner.run(**run_kwargs)

        Returns:
            amset_data: результат runner.run()
        """
        from pathlib import Path
        from amset.core.run import Runner

        folder_path = Path(folder_path).expanduser().resolve()
        if not folder_path.is_dir():
            raise NotADirectoryError(f"AMSET directory does not exist: {folder_path}")

        runner = Runner.from_directory(directory=str(folder_path))

        if not chdir:
            return runner.run(**run_kwargs)

        import os
        old_cwd = os.getcwd()
        try:
            os.chdir(folder_path)
            return runner.run(**run_kwargs)
        finally:
            os.chdir(old_cwd)



