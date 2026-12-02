import torch 
import numpy as np
import pandas as pd
import os 
import subprocess
from cdft.lj_eos import lj_eos

kB = 1.380649e-23
NA = 6.02214076e23

torch.set_default_dtype(torch.float64)

def write_inp(pressure,fugacity_coefficient):
    with open('simulation.input', 'w+') as f:
        f.write("""NumberOfInitializationCycles 10000      
NumberOfEquilibrationCycles  0
NumberOfProductionCycles     20000

UseMaxStep  no
MaxStepPerCycle 1

RestartFile no
RandomSeed  0

NumberOfTrialPositions 10
NumberOfTrialOrientations 10

AdsorbateAllocateSpace 10240
NumberOfSimulations 1
SingleSimulation yes

InputFileType cif
FrameworkName MOF-210
UnitCells 0 1 1 1

ChargeMethod None
Temperature 298""")
        f.write('\n')
        f.write('Pressure    'f'{pressure:.1f} \n')
        f.write('\n')
        f.write("""OverlapCriteria 1e5
CutOffVDW 12.9

SaveOutputToFile yes

Component 0 MoleculeName             methane
            IdealGasRosenbluthWeight 1.0""")
        f.write('\n')
        f.write('            FugacityCoefficient      'f'{fugacity_coefficient:.4f} \n')
        f.write("""            TranslationProbability   1.0
            ReinsertionProbability   1.0
            SwapProbability          1.0
            CreateNumberOfMolecules  0""")
        
sigma = 3.73
epsilon = 148.0
parameters = {'sigma':sigma, 'epsilon':epsilon}

T = 298.0
data = pd.read_csv('../../data/CH4_MOF-210_298K_Furukawa(2010).csv',skiprows=106)
pressure = torch.tensor(data['pressure'].to_numpy())*1e5

eos = lj_eos(parameters, T)
bulk_density = torch.empty_like(pressure)
fugacity_coefficient = torch.empty(len(bulk_density))
bulk_density[0] = eos.density(pressure[0],'vap')
fugacity_coefficient[0] = eos.fugacity_coefficient(bulk_density[0])
for i in range(1,len(pressure)):
    bulk_density[i] = eos.density(pressure[i],bulk_density[i-1])
    fugacity_coefficient[i] = eos.fugacity_coefficient(bulk_density[i])

current_dir = os.getcwd()

for i in range(len(pressure)):

    new_dirn = f'pressure_{1e-5*pressure[i].numpy():.1f}_bar'
    os.mkdir(new_dirn)
    os.chdir(new_dirn)
    subprocess.run('cp ../force_field_mixing_rules.def ../force_field.def ../MOF-210.cif ../methane.def ../pseudo_atoms.def ../run .', 
                   shell=True, check=True, text=True)

    write_inp(pressure[i].numpy(),fugacity_coefficient[i].numpy())
    subprocess.run('bash run', shell=True, check=True, text=True)

    os.chdir(current_dir)
