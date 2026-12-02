import numpy as np
import pandas as pd
import json
import os 
import subprocess

kB = 1.380649e-23
NA = 6.02214076e23

temperature = 92.0
# data = pd.read_csv('../../../data/CH4_IRMOF-1_92K_Mazur(2022).csv',skiprows=11)
# pressure = data['pressure'].to_numpy()*1e3
fugacity = np.hstack((np.arange(1e0,1e1,1e0), np.arange(1e1,1e2,1e1), np.arange(1e2,1e3,1e2), np.arange(1e3,1e4,1e3),
                  np.arange(1e4,4e4,5e3)))

with open('simulation.json', 'r') as file:
    data = json.load(file)
    
data['Systems'][0]['ExternalTemperature'] = temperature

current_dir = os.getcwd()

for i in range(len(fugacity)):

    new_dirn = f'fugacity_{fugacity[i]:.2f}_Pa'
    os.mkdir(new_dirn)
    os.chdir(new_dirn)
    subprocess.run(f'cp ../methane.json ../force_field.json .', shell=True, check=True, text=True)
    
    if i>0:
        subprocess.run(f' mv ../fugacity_{fugacity[i-1]:.2f}_Pa/output/restart* restart.so.json', shell=True, check=True, text=True)
        data['Systems'][0]['RestartFileName'] = 'restart.so'
    
    data['Systems'][0]['ExternalPressure'] = fugacity[i]

    with open('simulation.json', 'w') as file:
        json.dump(data, file, indent=4)

    subprocess.run('raspa3', shell=True, check=True, text=True)
    subprocess.run('mv output/*.txt output/output.txt', shell=True, check=True, text=True)
    subprocess.run('rm -r bias_factors', shell=True, check=True, text=True)

    os.chdir(current_dir)
