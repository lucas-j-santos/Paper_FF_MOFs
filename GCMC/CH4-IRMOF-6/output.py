import torch
import numpy as np 
import pandas as pd
import re
from pymatgen.core import Structure
from cdft.lj_eos import lj_eos
from cdft.dft3d import dft_core
import matplotlib.pyplot as plt
import seaborn as sns

kB = 1.380649e-23
NA = 6.02214076e23

colors = sns.color_palette("mako")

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

sigma = 3.73
epsilon = 148.0
parameters = {'sigma':sigma, 'epsilon':epsilon}

MM = 12.011+4*1.008
M_cell = 32*65.38+144*1.008+240*12.011+104*15.999
V_cell = 1e-24*25.8421**3
rho_cell = M_cell/(V_cell*NA)
Vid = 1e6*(NA*kB*273.15)/(101325)

T = 298.0
exp_data = pd.read_csv('../../data/CH4_IRMOF-6_298K_Eddaoudi(2002).csv',skiprows=11)
exp_data['total_adsorption'] = 1e3*exp_data['total_adsorption']*MM/(Vid*rho_cell)
exp_data['pressure'] = exp_data['pressure']*1.01325e5
pressure = torch.tensor(exp_data['pressure'].to_numpy())

eos = lj_eos(parameters, T)
bulk_density = torch.empty_like(pressure)
fugacity_coefficient = torch.empty(len(bulk_density))
bulk_density[0] = eos.density(pressure[0],'vap')
fugacity_coefficient[0] = eos.fugacity_coefficient(bulk_density[0])
for i in range(1,len(pressure)):
    bulk_density[i] = eos.density(pressure[i],bulk_density[i-1])
    fugacity_coefficient[i] = eos.fugacity_coefficient(bulk_density[i])

MM = 16.043
framework_name = 'IRMOF-6'
structure = Structure.from_file(f'{framework_name}.cif')
void_fraction = 0.787

Nads = np.empty_like(pressure) 
Nexc = np.empty_like(pressure) 
error_bar = np.empty_like(pressure)
computation_time = np.empty_like(pressure)

framework_mass, Vp = solid_properties(structure,void_fraction)

for i in range(len(pressure)):

    with open(f'pressure_{1e-5*pressure[i]:.1f}_bar/output.data', 'r') as file:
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
    Nexc[i] = (Nads[i]-Vp*bulk_density[i].numpy())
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
plt.plot(1e-5*exp_data['pressure'], exp_data['total_adsorption'],'C0o', markersize=7, markeredgewidth=1.5, mfc = 'none')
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
df.to_csv(f'methane_{framework_name}_{T:.2f}K.csv')
