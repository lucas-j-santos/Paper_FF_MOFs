import os
import re
import numpy as np
import torch
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from cdft.lj_eos import lj_eos

NA = 6.02214076e23
MM = 16.04246

plt.rcParams.update({'text.usetex':True, 
'font.family':'sans-serif', 
'font.size':18, 
'axes.linewidth':1.1,
'text.latex.preamble': r'\usepackage{sfmath}'
})

colors = sns.color_palette(palette='mako')

fugacity = np.hstack((np.arange(1e3,1e4,1e3),np.arange(1e4,1e5,1e4),np.arange(1e5,1e6,1e5),np.arange(1e6,6e6,1e5)))
pressure_mc = np.empty_like(fugacity)
pressure_mc_err = np.empty_like(fugacity)
density_mc = np.empty_like(fugacity)
density_mc_err = np.empty_like(fugacity)

for i in range(len(fugacity)):

    filename = f'fugacity_{1e-5*fugacity[i]:.2f}_bar/output/output.txt'
    os.remove(f'fugacity_{1e-5*fugacity[i]:.2f}_bar/restart_data.bin')

    with open(filename, "r") as f:
        for line in f:
        # Pressure in bar
            p_match = re.search(r"Pressure:\s+([0-9.eE+-]+)\s+\+/\s+([0-9.eE+-]+)\s+\[bar\]", line)
            if p_match:
                pressure_avg = float(p_match.group(1))
                pressure_err = float(p_match.group(2))

        # Density in kg/m^3
            d_match = re.search(
                r"density:\s+[0-9.eE+-]+\s+kg/m\^3\s+\(\s*([0-9.eE+-]+)\s+\+/-\s+([0-9.eE+-]+)\)",
                line,
            )
            if d_match:
                density_avg = float(d_match.group(1))
                density_err = float(d_match.group(2))

    density_mc[i] = density_avg
    density_mc_err[i] = density_err
    pressure_mc[i] = pressure_avg
    pressure_mc_err[i] = pressure_err

sigma = 3.73
epsilon = 148.0
parameters = {'sigma':sigma, 'epsilon':epsilon}
T = 253.0
P = torch.hstack((torch.arange(1e4,1e5,1e4), torch.arange(1e5,1e6,1e5), torch.arange(1e6,7.5e6,1e5)))
bulk_density = torch.empty_like(P)
eos = lj_eos(parameters, T)
bulk_density[0] = eos.density(P[0],'vap')
for i in range(1,len(P)):
    bulk_density[i] = eos.density(P[i],bulk_density[i-1])

plt.plot(1e-5*P, bulk_density*MM*1e27/(NA), label=r'LJ EOS', color='k', lw=2)
plt.errorbar(pressure_mc,density_mc,xerr=pressure_mc_err,yerr=density_mc_err, fmt='o', label=r'GCMC',
             mfc=colors[2], mew=1.0, ms=8, mec='k',elinewidth=1.75,capsize=4,ecolor='k')
plt.xlabel('Pressure (bar)', fontsize=18)
plt.ylabel(r'Density (kg/m$^3$)', fontsize=18)
# plt.xlim((25., 620.))
# plt.ylim((25.60, 25.95))
plt.minorticks_on()
# plt.xscale('log')
plt.tick_params(direction='in',right=True, top=True)
plt.tick_params(labelsize=18)
plt.tick_params(labelbottom=True, labeltop=False, labelright=False, labelleft=True)
plt.tick_params(direction='in',which='minor', length=4, bottom=True, top=True, left=True, right=True)
plt.tick_params(direction='in',which='major', length=8, bottom=True, top=True, left=True, right=True)
plt.legend(fontsize=16, frameon=False, edgecolor='k')
plt.show()

df = pd.DataFrame({'Pressure (bar)': pressure_mc, 'Fugacity (bar)': 1e-5*fugacity, 'Density (kg/m^3)': density_mc})
df.to_csv('methane_bulk.csv', index=False)
