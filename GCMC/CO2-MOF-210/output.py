import numpy as np 
import pandas as pd
import re
from pymatgen.core import Structure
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

def solid_properties(structure,void_fraction):

    forcefield = pd.DataFrame()
    forcefield['type'] = ['Zn','H','C','O']
    forcefield['mass'] = np.array([65.38,1.008,12.011,15.999]) 

    mass = 0.0

    for k, site in enumerate(structure):

        atom_idx = forcefield["type"]==site.species_string
        mass += float(forcefield["mass"][atom_idx].iloc[0])
        
    Vp = void_fraction*structure.lattice.volume

    return mass, Vp

MM = 15.999*2+12.011
framework_name = 'MOF-210'

structure = Structure.from_file(f'{framework_name}-primitive.cif')
void_fraction = 0.92

T = 298.0
exp_data = pd.read_csv('../../data/CO2_MOF-210_298K_Furukawa(2010).csv',skiprows=99)
pressure = exp_data['pressure'].to_numpy()*1e5
# pressure = np.hstack((np.array([5e4]), np.arange(1e5,1e6,1e5), np.arange(1e6,2e6,1e5), np.arange(2e6,6e6,2e5)))

gcmc_bulk = pd.read_csv(f'../CO2_bulk/{T:.0f}K/co2_bulk.csv')
bulk_density = np.interp(1e-5*pressure, gcmc_bulk['Pressure (bar)'], gcmc_bulk['Density (kg/m^3)'])
    
nist = pd.read_csv('../../data/CO2_298K_NIST.txt', sep='\s+', skiprows=1, 
                    usecols=[1,2], names=['Pressure (bar)','Density (mol/m3)'])

plt.plot(gcmc_bulk['Pressure (bar)'], gcmc_bulk['Density (kg/m^3)'], 's', linewidth=2.0, label='GCMC bulk')
plt.plot(pressure*1e-5, bulk_density, 'o', linewidth=2.0, label='GCMC')
plt.plot(nist['Pressure (bar)'],1e-3*MM*nist['Density (mol/m3)'], 'C0--', linewidth=2.0, label='NIST')
plt.xlim(0.0, 60.)
plt.ylim(0.0, 170.)
plt.xlabel(r'Pressure (bar)')
plt.ylabel(r'Density (kg m$^{-3}$)')
plt.legend(fontsize=16, frameon=True, edgecolor='k')
plt.show()

Nads = np.empty_like(pressure) 
Nexc = np.empty_like(pressure) 
error_bar = np.empty_like(pressure)
computation_time = np.empty_like(pressure) 

framework_mass, Vp = solid_properties(structure, void_fraction)

for i in range(len(pressure)):

    with open(f'pressure_{1e-5*pressure[i]:.2f}_bar/output.data', 'r') as file:
        content = file.read()

    production_pattern = re.compile(r'PRODUCTION Cycle:\s+([-+]?[0-9]*\.?[0-9]+),\s+([-+]?[0-9]*\.?[0-9]+)')
    matches = list(production_pattern.finditer(content))

    step = np.zeros(len(matches))
    molecules = np.zeros(len(matches)) 
    k = 0
    for match in matches:
        step[k] = match.group(1) 
        molecules[k] = match.group(2)
        k = k+1

    loading_pattern = re.compile(r'# MOLECULES')
    average_pattern = re.compile(r'Overall: Average:\s+([-+]?[0-9]*\.?[0-9]+),\sErrorBar:\s+([-+]?[0-9]*\.?[0-9]+)')
    time_pattern = re.compile(r'Work took\s+([-+]?[0-9]*\.?[0-9]+)\s+seconds')
    match = loading_pattern.search(content)
    matches = list(average_pattern.finditer(content, match.end()))
    time_match = time_pattern.search(content)
    Nads[i] = float(matches[1].group(1)) 
    error_bar[i] = float(matches[1].group(2))
    Nexc[i] = (Nads[i]-Vp*bulk_density[i]*1e-27*NA/MM)
    computation_time[i] = float(time_match.group(1))

    plt.plot(step,molecules,'o')
    plt.axhline(y=np.mean(molecules), color="k", linestyle="--", linewidth=1.5)
    plt.xlabel("Steps")
    plt.ylabel("Molecules")

plt.show()

plt.errorbar(1e-5*pressure,Nads,yerr=error_bar, fmt='o', label=r'GCMC',
             mfc='C0', mew=1.0, ms=8, mec='k',elinewidth=1.0, capsize=4,ecolor='k')
plt.xlabel('Pressure (bar)')
plt.ylabel('Absolute adsorption (molecules/uc)')
plt.show()

plt.plot(1e-5*pressure, Nexc*(1e3*MM/framework_mass),'C0s', markersize=6)
plt.plot(exp_data['pressure'], exp_data['total_adsorption'],'C0o', markersize=7, markeredgewidth=1.5, mfc = 'none')
plt.xlabel('Pressure (bar)')
plt.ylabel('Excess adsorption (mg/g)')
plt.show()

df = pd.DataFrame()
df['Pressure (bar)'] = pressure*1e-5
df['Absolute adsorption (molecues/uc)'] = Nads
df['Absolute adsorption (mg/g)'] = Nads*(1e3*MM/framework_mass)
df['Excess adsorption (molecules/uc)'] = Nexc
df['Excess adsorption (mg/g)'] = Nexc*(1e3*MM/framework_mass)
df['Computation time (s)'] = computation_time
df.to_csv(f'CO2_{framework_name}_{T:.2f}K.csv')
