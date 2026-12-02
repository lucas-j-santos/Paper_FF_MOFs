import numpy as np
import pandas as pd
import os 
import re
import subprocess
import matplotlib.pyplot as plt

kB = 1.380649e-23
NA = 6.02214076e23

plt.rcParams.update({'text.usetex':True, 
'font.family':'serif', 
'font.size':18, 
'axes.linewidth':1.1, 
'lines.linewidth':1.0,
'legend.fontsize': 18,
'legend.frameon':False,
# 'figure.figsize':(6.4, 4.8)
})

def write_inp(framework,temperature,pressure,fugacity_coefficient,rc,mol):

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
FrameworkName {framework}
UnitCells 0 1 1 1

ChargeMethod Ewald
Temperature {temperature:.1f}
Pressure    {pressure:.1f}

OverlapCriteria 1e5
CutOffVDW {rc:.2f}
CutOffCoulomb {rc:.2f}
EwaldPrecision 1e-6

SaveOutputToFile yes

Component 0 MoleculeName             CO2
            IdealGasRosenbluthWeight 1.0
            FugacityCoefficient      {fugacity_coefficient:.4f}
            TranslationProbability   1.0
            RotationProbability      1.0
            ReinsertionProbability   1.0
            SwapProbability          1.0
            CreateNumberOfMolecules  {mol}
""")

raspa_dir = '/home/lucas/Programs/gRASPA'
framework = 'IRMOF-1'
temperature = 298.0
rc = 12.9

# pressure = np.hstack((np.array([5e4]), np.arange(1e5,1e6,1e5), np.arange(1e6,2e6,1e5), np.arange(2e6,6e6,2e5)))
exp_data = pd.read_csv(f'../../data/CO2_IRMOF-1_{temperature:.0f}K_Furukawa(2010).csv',skiprows=120)
pressure = exp_data['pressure'].to_numpy()*1e5

gcmc_bulk = pd.read_csv(f'../CO2_bulk/{temperature:.0f}K/co2_bulk.csv')
fugacity = np.interp(1e-5*pressure, gcmc_bulk['Pressure (bar)'], gcmc_bulk['Fugacity (bar)'])
fugacity_coefficient = fugacity/(1e-5*pressure)
bulk_density = np.interp(1e-5*pressure, gcmc_bulk['Pressure (bar)'], gcmc_bulk['Density (kg/m^3)'])

plt.plot(gcmc_bulk['Pressure (bar)'], gcmc_bulk['Fugacity (bar)'], 's', linewidth=2.0, label='GCMC bulk')
plt.plot(pressure*1e-5, fugacity, 'o', linewidth=2.0, label='Interpolated')
plt.xlabel(r'Pressure (bar)')
plt.ylabel(r'Fugacity (bar)')
plt.legend(fontsize=16, frameon=True, edgecolor='k')
plt.show(block=False)
plt.pause(1)
plt.close('all')

plt.plot(gcmc_bulk['Pressure (bar)'], gcmc_bulk['Density (kg/m^3)'], 's', linewidth=2.0, label='GCMC bulk')
plt.plot(pressure*1e-5, bulk_density, 'o', linewidth=2.0, label='Interpolated')
plt.xlabel(r'Pressure (bar)')
plt.ylabel(r'Density (kg m$^{-3}$)')
plt.legend(fontsize=16, frameon=True, edgecolor='k')
plt.show(block=False)
plt.pause(1)
plt.close('all')

Nads = np.zeros_like(pressure) 

current_dir = os.getcwd()

mol = 0
for i in range(len(pressure)):

    new_dirn = f'pressure_{1e-5*pressure[i]:.2f}_bar'
    os.mkdir(new_dirn)
    os.chdir(new_dirn)
    subprocess.run(f'cp ../force_field_mixing_rules.def ../force_field.def ../{framework}.cif ../CO2.def ../pseudo_atoms.def ../run .', 
                   shell=True, check=True, text=True)

    write_inp(framework,temperature,pressure[i],fugacity_coefficient[i],rc,mol)
    subprocess.run(f'{raspa_dir}/src_clean/nvc_main.x', shell=True, check=True, text=True)
    subprocess.run(f'mv Output/*.data output.data', shell=True, check=True, text=True)
    subprocess.run('rm -r AllData FirstBead Lambda Movies Output Restart TMMC', shell=True, check=True, text=True)

    with open(f'output.data', 'r') as file:
        content = file.read()

    loading_pattern = re.compile(r'# MOLECULES')
    average_pattern = re.compile(r'Overall: Average:\s+([-+]?[0-9]*\.?[0-9]+)')
    match = loading_pattern.search(content)
    matches = list(average_pattern.finditer(content, match.end()))
    Nads[i] = float(matches[1].group(1)) 
    mol = int(np.round(Nads[i]))

    os.chdir(current_dir)
