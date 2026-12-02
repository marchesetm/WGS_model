# -*- coding: utf-8 -*-
"""
Created on Wed Nov 18 14:20:11 2026

@author: march
"""

import numpy as np
from scipy.integrate import ode,odeint
import matplotlib.pyplot as plt

species = ['H2','H2O','CO','CO2']#,'CH4']
sp_str = ['$H_2$','$H_2O$','CO','$CO_2$']#,'$CH_4$'

p0_raw = [0,5.1,1,0] #gets normalized to 1 atm in next line, ratio is what's preserved
p0 = [p/(sum(p0_raw)) for p in p0_raw]
h2 = p0[0]
h2o = p0[1]
co = p0[2]
co2 = p0[3]
zspan = np.linspace(0,0.1,100)
dz = 1e-5
u = 0.286 #linear velocity, cm/s, calculated based on experimental

def model(z,p):
    H2,H2O,CO,CO2 = p
    if H2 <= 0:
        H2 = 1e-9
    if H2O <=0:
        H2O = 1e-9
    if CO <= 0:
        CO = 1e-9
    if CO2 <=0:
        CO2 = 1e-9
    #these should be copy pasted from results of previous script:
    dH2=(1905128.61192638*H2O**0.75/CO**0.21+0)
    dH2O=(-1.52777777777778e-5*CO2**0.323*H2**0.702+0)
    dCO=(-1.52777777777778e-5*CO2**0.323*H2**0.702+0)
    dCO2=(1905128.61192638*H2O**0.75/CO**0.21+-18.8015623031766*CO2)
    dH2 /= u; dH2O /= u; dCO /= u; dCO2 /= u
    return dH2,dH2O,dCO,dCO2

mod = ode(model)
mod.set_initial_value(p0)

h2sol = []
h2osol = []
cosol = []
co2sol = []
zsol = []
count = 0
while mod.successful() and mod.t < zspan[-1]:
    zsol.append(mod.t+dz)
    h2sol.append(mod.integrate(mod.t+dz)[0])
    h2osol.append(mod.integrate(mod.t+dz)[1])
    cosol.append(mod.integrate(mod.t+dz)[2])
    co2sol.append(mod.integrate(mod.t+dz)[3])
    count += 1

fig,ax = plt.subplots()
ax2 = ax.twinx()
ax.plot(zsol,h2sol,'k-',label = sp_str[0])
ax.plot(zsol,co2sol,'magenta',label=sp_str[3])

ax2.plot(zsol,h2osol,'b--',label=sp_str[1])
ax2.plot(zsol,cosol,'green',label=sp_str[2])

ax.legend()
ax2.legend()
ax.set_xlabel('Distance along packed bed (cm)')
ax.set_ylabel('Partial pressure, $H_2$ & $CO_2$ (atm)')
ax2.set_ylabel('Partial pressure, $H_2O$ & CO (atm)')