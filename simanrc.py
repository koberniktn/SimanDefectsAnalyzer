"""
User-related settings for siman
"""

local_path = '/Users/irinabrodyagina/Desktop/electrolyties/'
PATH2POTENTIALS = local_path+'POT_GGA_PAW_PBE'
PATH2NEBMAKE = local_path+'tools/vts/nebmake.pl'
cluster_tools = local_path+'tools/'
PATH2JMOL = 'java -jar Jmol.jar'
AUTO_UPDATE_DB = True
pmgkey = "8TZ6AudDxDMLu8h9eCu7LUKMCAA7sTOM"#API_KEY can be generated in the following webpage: https://materialsproject.org/dashboard 


"""Cluster settings"""
DEFAULT_CLUSTER = 'razor128' #short name of cluster

from siman.header import CLUSTERS



CLUSTERS['razor128'] = {
'address':'t.kobernik@10.30.98.103',
'vasp_com':'srun vasp_std',
'homepath':'/home/t.kobernik/',
'schedule':'SLURM',
'corenum':10,
'modules': 'source /etc/profile.d/modules.sh; \
module load devtools/mpi/mpich/4.2.1/gcc/11.2; \
module load devtools/math/mkl/2024.1.0.695; \
module load q-ch/vasp/5.4.4_mpich_mkl; \
\nulimit -s unlimited\n\
'
}

# """
# User-related settings for siman
# """

# local_path = '/Users/irinabrodyagina/Desktop/electrolyties/'
# PATH2POTENTIALS = local_path+'POT_GGA_PAW_PBE'
# PATH2AFLOW = "/Users/irinabrodyagina/src/AFLOW/aflow.3.2.14/aflow"
# # PATH2PROJECT = "defects/"
# AUTO_UPDATE_DB = True
# pmgkey = "8TZ6AudDxDMLu8h9eCu7LUKMCAA7sTOM"


# """Cluster settings"""
# # DEFAULT_CLUSTER = 'razor128' #short name of cluster
# # user = "t.kobernik"
# # host = "10.30.98.103"
# DEFAULT_CLUSTER = 'razor128'
# user = "tatiana.kobernik"
# host = "10.30.16.180"

# from siman.header import CLUSTERS

# CLUSTERS['geo'] = {'address':user+'@'+host,
# 'vasp_com':'mpirun vasp_std',
# 'homepath':'/Users/irinabrodyagina/',
# 'schedule':'SLURM',
# 'corenum':4,
# 'modules':'devtools/compiler/nvhpc/20.11; \
# module load q-ch/vasp/5.4.4 ; \
# \nulimit -s unlimited\n\
# '
# }

# CLUSTERS['razor128'] = {
# 'address':'t.kobernik@10.30.98.103',
# 'vasp_com':'srun vasp_std',
# 'homepath':'/home/t.kobernik',
# 'schedule':'SLURM',
# 'corenum':10,
# 'modules': 'source /etc/profile.d/modules.sh; \
# module load devtools/mpi/mpich/4.2.1/gcc/11.2; \
# module load devtools/math/mkl/2024.1.0.695; \
# module load q-ch/vasp/5.4.4_mpich_mkl; \
# \nulimit -s unlimited\n\
# '
# }

# CLUSTERS['ccmm'] = {
# 'address':'tatiana.kobernik@10.30.16.180',
# 'vasp_com':'vasp_std',
# 'homepath':'/Users/irinabrodyagina/',
# 'schedule':'SLURM',
# 'corenum':1,
# 'modules':
# '\nulimit -s unlimited\n\
# '
# }

# CLUSTERS['AIRI'] = {
# 'address':'Kobernik@192.168.17.105',
# 'vasp_com':'mpiexec -n 24 vasp_std',
# 'homepath':'/mnt/matsim_nmd/kobernik',
# 'schedule':'SLURM',
# 'corenum':24,
# 'modules':
# '\nulimit -s unlimited\n\
# '
# }
