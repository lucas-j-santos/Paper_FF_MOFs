import torch 
import numpy as np
import pandas as pd
import os 
import re
import subprocess
from cdft.lj_eos import lj_eos

torch.set_default_dtype(torch.float64)

kB = 1.380649e-23
NA = 6.02214076e23
MM = 12.011+4*1.008
Vid = 1e6*(NA*kB*273.15)/(101325)

def write_inp(framework_name,temperature,pressure,rc,molecule_name,fugacity_coefficient,create_molecules):

    with open('simulation.input', 'w+') as f:

        f.write(f"""NumberOfInitializationCycles 10000      
NumberOfEquilibrationCycles  0
NumberOfProductionCycles     20000

UseMaxStep  no
MaxStepPerCycle 1

UseChargesFromCIFFile no

RestartFile no
RandomSeed  0

NumberOfTrialPositions 10
NumberOfTrialOrientations 10

AdsorbateAllocateSpace 10240
NumberOfSimulations 1
SingleSimulation yes

InputFileType cif
FrameworkName {framework_name}
UnitCells 0 1 1 1

ChargeMethod None
Temperature {temperature:.1f}
Pressure    {pressure:.1f}

OverlapCriteria 1e5
CutOffVDW {rc:.2f}
CutOffCoulomb {rc:.2f}
EwaldPrecision 1e-6

SaveOutputToFile yes

Component 0 MoleculeName             {molecule_name}
            IdealGasRosenbluthWeight 1.0
            FugacityCoefficient      {fugacity_coefficient:.4f}
            TranslationProbability   1.0
            ReinsertionProbability   1.0
            SwapProbability          1.0
            CreateNumberOfMolecules  {create_molecules}
""")
        
framework_name = 'IRMOF-8'
T = 273.0
data1 = pd.read_csv('../../data/CH4_IRMOF-8_273K_Orefuwa(2013).csv',skiprows=92) # wt
data2 = pd.read_csv('../../data/CH4_IRMOF-8_273K_2_Orefuwa(2013).csv',skiprows=85) # cm3(STP)/g

def merge_low_high(low, high, cut=True, cols=('pressure', 'total_adsorption')):
    cols = list(cols)
    low, high = low[cols].copy(), high[cols].copy()
    if cut:
        high = high[high['pressure'] > low['pressure'].max()]
    out = pd.concat([low, high], ignore_index=True)
    return out.sort_values('pressure').reset_index(drop=True)
    
data = merge_low_high(data1, data2)

pressure = torch.tensor(data['pressure'].to_numpy())*1e5
rc = 12.9
molecule_name = 'methane'

sigma = 3.73
epsilon = 148.0
parameters = {'sigma':sigma, 'epsilon':epsilon}
eos = lj_eos(parameters, T)
bulk_density = torch.empty_like(pressure)
fugacity_coefficient = torch.empty(len(bulk_density))
bulk_density[0] = eos.density(pressure[0],'vap')
fugacity_coefficient[0] = eos.fugacity_coefficient(bulk_density[0])
for i in range(1,len(pressure)):
    bulk_density[i] = eos.density(pressure[i],bulk_density[i-1])
    fugacity_coefficient[i] = eos.fugacity_coefficient(bulk_density[i])
     
mol = 0
Nads = np.zeros_like(pressure.numpy())

current_dir = os.getcwd()

for i in range(len(pressure)):

    new_dirn = f'pressure_{1e-5*pressure[i].numpy():.2f}_bar'
    os.mkdir(new_dirn)
    os.chdir(new_dirn)
    subprocess.run(f'cp ../force_field_mixing_rules.def ../force_field.def ../{framework_name}.cif ../{molecule_name}.def ../pseudo_atoms.def ../run .', 
                   shell=True, check=True, text=True)

    write_inp(framework_name,T,pressure[i].numpy(),rc,molecule_name,fugacity_coefficient[i].numpy(),mol)
    subprocess.run('bash run', shell=True, check=True, text=True)
    
    with open(f'output.data', 'r') as file:
        content = file.read()

    loading_pattern = re.compile(r'# MOLECULES')
    average_pattern = re.compile(r'Overall: Average:\s+([-+]?[0-9]*\.?[0-9]+)')
    match = loading_pattern.search(content)
    matches = list(average_pattern.finditer(content, match.end()))
    Nads[i] = float(matches[1].group(1)) 
    mol = int(np.round(Nads[i]))

    os.chdir(current_dir)
