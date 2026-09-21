# -*- coding: utf-8 -*-
import copy

from siman import header
from siman.set_functions import InputSet, inherit_iset, make_sets_for_conv, init_default_sets


# 0 or 8 - no relaxation
# 1 or 9 - only atoms
# 2 - full relax; 


#set_potential uses relative paths

"""List of user VASP sets obtained on inheritance principle """
"""Syntax:  ("set_new", "set_old", {"param1":value1, "param2":value2, ...})
        - set_new - name of new set
        - set_old - name of base set used for creating new set
        - {} -      dictionary of parameters to be updated in set_new
"""
  # Ueff::list(string=numeric):=["V"=3.1,"Cr"=3.5,"Mn"=3.9,"Fe"=4.0,"Co"=3.4,"Ni"=6.0,"Cu"=4.0,"Mo"=3.5,"Ag"=1.5]
dftu_packet = {'ISTART'   :1,   'ICHARG':1,  'LDAUTYPE':2, 'LASPH':'.TRUE.', 
                'LDAUPRINT':2, 'LMAXMIX' :4, 'LDAU' :'.TRUE.',
                'LDAUL':{'Ti':2,   'Co':2  , 'Fe':2  , 'Ni':2  , 'Mn':2  , 'V':2   , 'Cr':2 },
                'LDAUU':{'Ti':0,   'Co':3.4, 'Fe':4.0, 'Ni':6.2, 'Mn':3.9, 'V':3.1 , 'Cr':3.5, 'Fe/S':1.9 },
                'LDAUJ':{'Ti':0.0, 'Co':0.0, 'Fe':0.0, 'Ni':0.0, 'Mn':0.0, 'V':0.0 , 'Cr':0.0, 'Fe/S':0   } } # universal set, Jain2011 azh values, Ni from genome

dftu_packet_off = {'LDAU' :None, 'LASPH':None, 'LDAUPRINT':None, 'LDAUTYPE':None,  'LDAUL':None, 'LDAUU':None, 'LDAUJ':None, }

mag_packet = {
    'GGA_COMPAT': '.FALSE.',
    'ISPIN':2,
    'LORBIT':11, #more info
    'magnetic_moments':{'Ti':0.6, 'V':5, 'Fe':5, 'Co':5, 'Mn':5, 'Ni':5, 'Cr':5 }

}


#hybrid packet
hse6_pack = {'ISTART':1, 'LHFCALC':'.TRUE.', 'HFSCREEN':0.2, 'ALGO':'All', 'TIME':0.4, 'LREAL': '.FALSE.',}
hse6_pack_low = hse6_pack.copy()
hse6_pack_low.update({'PRECFOCK':'Fast', 'NKRED':None})

ion_relax_packet = {'NSW':25, 'EDIFFG':-0.025, 'EDIFF':0.00001, 'ISIF':2}
ion_shape_packet = {'NSW':25, 'EDIFFG':-0.025, 'EDIFF':0.0001, 'ISIF':4}
static_run_packet = {'NSW':0, 'EDIFF': 6e-06, 'NELM':50}
my_low_pack = {'KSPACING':0.3, 'ENCUT':400, 'ENAUG':400*1.75, 'POTIM':0.2, 'NELM':20, 'EDIFFG':-0.05 }
acc_pack  = {'PREC':'Accurate', 'ADDGRID':'.TRUE.', 'EDIFF':6e-6, 'EDIFFG':-0.010, 'NSW':50, 'ISTART':1, 'ICHARG':0 }

dos_full_tests = {'EDIFF': 1e-7, 'ENCUT': 400, 'ISYM': 0, 'NEDOS':2000, 'savefile':'dox', 'NCORE': 5, 'KPAR':2}

dos_pack = {'NSW':0, 'LORBIT':12, 'ISMEAR':-5, 'SIGMA':None, 'LAECHG':'.TRUE.', 'EMIN':-10, 'EMAX':14, 'NEDOS':2000, 'KSPACING':0.15, 'savefile':'dox'}
bader_pack = {'PREC':'Accurate', 'ADDGRID':'.TRUE.', 'EDIFF':1e-08, 'LAECHG':'.TRUE.', 'NELM':100, 'savefile' : 'acox'}
surface_pack = {'AMIN':0.01, 'AMIX':0.2, 'BMIX':0.001, 'NELMIN':8, 'IDIPOL':3, 'LDIPOL':'.TRUE.'} # from pymatgen


dos_pack3 = dos_pack.copy()
dos_pack3.update({'PREC':'Accurate', 'ADDGRID':'.TRUE.', 'EDIFF':6e-6, 'NELM':50, })

mag_relax = mag_packet.copy()
mag_relax.update(ion_relax_packet)

sv_pot_pack = {'set_potential':{3:"Li_sv2",    8:"O", 9:"F", 11:'Na_sv', 37:'Rb_sv',  15:"P", 16:'S', 19:'K_sv', 22:"Ti_sv_new", 23:"V_sv_new", 25:"Mn_sv",    26:"Fe_sv",     27:"Co_sv" , 28:"Ni_pv", 33:'As_d'  }} #except O_sv, which requires 1000 eV ecut at least
# pot_pack = {'set_potential':{1:'H', 3:"Li",  5:'B', 6:'C',  8:"O", 9:"F", 11:'Na', 15:"P", 16:'S', 19:'K_pv',              22:"Ti",        23:"V", 24:'Cr',   25:"Mn",       26:"Fe",        27:"Co", 28:"Ni_new", 33:'As', 37:'Rb_pv', 38:"Sr_sv", 39:'Y_sv', 40: 'Zr_sv', 56:'Ba_sv',   83:'Bi_pv', 34:'Se',  41: 'Nb_sv', 55: 'Sc_sv'  }  }
pot_pack = {'set_potential':{1:'H', 3:"Li",  5:'B', 6:'C',  8:"O", 9:"F", 11:'Na', 15:"P", 16:'S', 38:'Sr_sv', 14:'Si'}  }
over = ''

sp_pack = {'PREC':'Normal', 'KSPACING': 0.2, 'NPAR':None,'ISTART':None,'NELM':None,'PREC':None,'ALGO':None, 'ENCUT':600,  #'ENCUT':450,
           'ISMEAR':0, 'SIGMA':0.1,'LPLANE':None, 'LREAL':'Auto', 'EDIFF': 1.e-8, 'ISYM': 0, 'KGAMMA': '.TRUE.', **pot_pack}

sp_pack_small = {'PREC':'Normal', 'KSPACING': 0.5, 'KGAMMA':'.TRUE.', 'ENCUT':400,  #'ENCUT':450,
           'ISMEAR':0, 'SIGMA':0.1,'LPLANE':None, 'EDIFF': 1.e-7, 'ISYM': 0, **pot_pack}

dos_pack = {'ISMEAR': 0, 'SIGMA':0.1, 'ISYM': 2, 'ICHARG': 11, 'NSW': 0, 'PREC':'Normal', #'PREC':'Accurate'
             'LREAL': 'Auto', 'LCHARG': '.FALSE.', 'KSPACING': 0.15, 
             'NEDOS': 3000, 'LWAVE':'.TRUE.', 'KGAMMA': '.TRUE.'} #'NEDOS': 3000 по рекоментациям туториала doped ; 'KGAMMA': '.TRUE.'?

dielectric_pack = {'LEPSILON': '.TRUE.', 'IBRION': 8, 'ISIF':2, 'LREAL': '.FALSE.', 'PREC': 'Accurate', 'KSPACING': 0.2}

# ion_relax_packet_new = {
#     'NSW': 40,     
#     'add_nbands': 1.5,      
#     'EDIFFG': -0.025,    
#     'EDIFF': 1e-4,      
#     'ISIF': 2,
#     'IBRION': 2,         
#     'POTIM': 0.5,       
#     'ISYM': 0,          
#     'LREAL': 'Auto',
#     'KSPACING': 0.3   
# }

dos_damped = {
    'ALGO': 'Damped',
    'EDIFF': 1e-07,
    'ENCUT': 400,
    'KGAMMA': '.TRUE.',
    'KSPACING': 0.2,

    'ISMEAR': 0,
    'SIGMA': 0.1,
    'ISYM': 0,

    'LCHARG': '.TRUE.',
    'LWAVE': '.TRUE.',

    'LHFCALC': '.TRUE.',
    'AEXX': 0.25,
    'GGA': 'PE',
    'HFSCREEN': 0.2,

    'NCORE': 5,
    'KPAR': 2,
    'NEDOS': 2000,

    'PRECFOCK': 'Fast',
    'TIME': 0.4,
    'savefile':'doxwc',
    'LREAL': None,
    'NBANDS':13,
    'NSW':None,
}

dos_none = {
    'ALGO': 'None',
    'EDIFF': 1e-07,
    'ENCUT': 400,
    'KGAMMA': '.TRUE.',
    'KSPACING': 0.2,

    'ISMEAR': -5,
    'SIGMA': None,
    'ISYM': 0,
    'ISTART':  1,

    'LCHARG': '.FALSE.',
    'LWAVE': '.FALSE.',

    'LHFCALC': '.TRUE.',
    'AEXX': 0.25,
    'GGA': 'PE',
    'HFSCREEN': 0.2,

    'NCORE': 5,
    'KPAR': 2,
    'NEDOS': 2000,

    'PRECFOCK': 'Fast',
    'TIME': 0.4,
    'savefile':'doxwc',
    'LREAL': None,
    'NBANDS':13,
    'NSW':None,
}

ion_relax_packet_new = {
    'NSW': 200,     
    'EDIFFG': -0.025,    
    'EDIFF': 1e-6,      
    'ISIF': 2,
    'IBRION': 2,         
    'POTIM': 0.25,       
    'ISYM': 0,          
    'LREAL': 'Auto',  
    'KSPACING': 0.3, #???
    'NCORE': 5,
    'KPAR': 2,
    'KGAMMA': '.True.',
    'ENCUT': 400
}

ion_relax_Si = {
    'NSW': 200,     
    'EDIFFG': -0.025,    
    'EDIFF': 1e-7,      
    'ISIF': 2,
    'IBRION': 2,         
    'POTIM': 0.25,       
    'ISYM': 0,          
    'LREAL': 'Auto',  
    'KSPACING': 0.2,
    'NCORE': 4,
    'KGAMMA': '.True.',
    'ENCUT':400
}

ion_relax_packet_small = {
    'NSW': 200,     
    'EDIFFG': -0.025,    
    'EDIFF': 1e-4,      
    'ISIF': 2,
    'IBRION': 2,         
    'POTIM': 0.25,       
    'ISYM': 0,           
    'KSPACING': 0.5, 
    'NCORE': 4,
    'KGAMMA': '.True.'
}

relax_SnakeN_small = {
    'NSW': 200,     
    'EDIFFG': -0.025,    
    'EDIFF': 1e-4,      
    'ISIF': 2,
    'IBRION': 2,         
    'POTIM': 0.25,       
    'ISYM': 0,           
    'KSPACING': 0.7, 
    'NCORE': 4,
    'KGAMMA': '.True.',
    'ENCUT':400,
    'IVDW': None,
    'PREC':'Normal',
    'LREAL':'Auto'
}

elastic_pack = {'ENCUT': 600, 'PREC': 'High', 'ISMEAR': 0, 
                'SIGMA': 0.1, 'EDIFF': 1E-8,'IBRION': 6,
                'ISIF': 3, 'KSPACING': 0.1, 'NSW': None,}

# '0' - single point
# '1' - relax position
# '4' - shape optimisation
# '2' - full
# m - magnetic, u -hubbard, 1u, 1m
#over = 'over'
over = ''
for_f = {'LMAXMIX': 6, 'SIGMA': 0.01, 'NELM': 70}
user_vasp_sets = [
('0', 'static', pot_pack),
('0m', '0', mag_packet),
('1', '0', ion_relax_packet),
('1m', '1', mag_packet),
('1mm', '1m', {'KSPACING':0.3, 'NSW':70, 'IBRION': 2}, 'over'),
('4', '0', ion_shape_packet),
('1a', '1', {'NSW':50, 'EDIFFG':-0.010, 'ISIF':2}), #accurate relaxation 10 meV/A

('4_l', '4', for_f),
('0_l', '0', for_f),
('1_l', '1', for_f),
('1a_l', '1a', for_f),

('0_lm', '0_l', mag_packet),
('4_lm', '4_l', mag_packet),
('1a_lm', '1a_l', mag_packet),
('1_lm', '1_l', mag_packet),
('0_al', '0_lm', {'ALGO':'All', 'TIME': 0.1} ),

# ('relax_sur', '4',  surface_pack, 'over'),

('sp', 'static', sp_pack),
('sp_small', 'static', sp_pack_small),
('sp_small_vand', 'sp_small', {'IVDW': 11}),
('sp_small_vand_hybrid', 'sp_small', hse6_pack_low),

('relax_small', 'sp_small', ion_relax_packet_small),
('relax_small_vand', 'relax_small', {'IVDW': 11}),

('relax_optimal', 'sp_small', ion_relax_packet_new),
('relax_optimal_vand', 'relax_optimal', {'IVDW': 11}),

('relax_Si', 'sp', ion_relax_Si),

('relax_new_3', 'sp', ion_relax_packet_new),
('relax_new_10', 'sp', ion_relax_packet_new),
('relax_new_3_vand', 'relax_new_3', {'IVDW': 11}),
('relax_new_3_vand_1kpoint', 'relax_new_3_vand', {'KSPACING':0.7, 'KGAMMA': '.TRUE.'}),

('dos', 'sp', dos_pack),
('dielectric', 'sp', dielectric_pack),

('relax_phase_metalic', 'relax_new_3', {'KSPACING':0.2, 'ISMEAR': 2, 'SIGMA': 0.2}),
('relax_phase_non-metalic', 'relax_new_3', {'KSPACING':0.2, 'ISMEAR': 0, 'SIGMA': 0.1}),
('relax_phase_molecular', 'relax_new_3', {'KSPACING':0.2, 'ISPIN': 2, 'KPAR': 1, 'KGAMMA': '.TRUE.'}),

('relax_SnakeN', 'relax_new_3', {'KSPACING':0.5, 'KGAMMA': '.TRUE.'}),

('relax_SnakeN_small', 'sp', relax_SnakeN_small),

('def_norm', 'dos', {'ADDGRID': '.TRUE.', 'ICHARG': None, 'ISYM': 0}), #'ICORELEVEL': 1,
('def_accurate', 'def_norm', {'NSW': 0, 'PREC': 'Accurate'}), #'ICORELEVEL': 1, 
('def_hybrid', 'def_norm',  hse6_pack),

('piezo', 'sp', {'PREC': 'Accurate', 'ADDGRID': '.TRUE.', 'IBRION': 8, 'NSW': 1, 'LEPSILON': '.TRUE.', 'KSPACING': 0.15}), 

('sp_hybrid', 'sp', hse6_pack),
('dos_hybrid', 'dos', hse6_pack),

('dos_small_hybrid', 'sp_small_vand_hybrid', dos_pack),
('def_small_hybrid', 'dos_small_hybrid', {'ADDGRID': '.TRUE.', 'ICHARG': None, 'ISYM': 0, 'NSW': 0, 'PREC': 'Normal', 'KSPACING': 0.25}),

('elastic', 'sp_small', elastic_pack),

('elastic_van', 'elastic', {'IVDW': 11}),
('piezo_van', 'piezo', {'IVDW': 11}), 
('def_small_hybrid_van', 'def_small_hybrid', {'IVDW': 11}),
('dos_small_hybrid_van', 'dos_small_hybrid', {'IVDW': 11}),



('dos_full_tests', 'sp', dos_full_tests),
('dos_full_tests_HSE06', 'dos_full_tests', hse6_pack_low),


('dos_HSE06_damped', 'dos_full_tests_HSE06', dos_damped),
('dos_HSE06_none', 'dos_HSE06_damped', dos_none)
]
