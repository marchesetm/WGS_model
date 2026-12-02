# -*- coding: utf-8 -*-
"""
Created on Fri Nov  6 10:20:34 2026

@author: march
"""

import numpy as np
# import matplotlib.pyplot as plt
import math
import sympy
from sympy import symbols,Eq,dsolve,Function
from sympy.abc import z #z is length along bed
import matplotlib.pyplot as plt

#constants
R = 8.314 #J/molK
norxn = sympy.core.numbers.Zero()
T = 650 #degC
T += 273.15 #K

#inputs
L = 1 #bed length, m
mcat = 1 #g
mlos = 1 #g

K_wgs = (1.767/100) * math.exp(4400/float(T))

# setting up reaction species
species = ['H2','H2O','CO','CO2']#,'CH4']
sp_str = ['$H_2$','$H_2O$','CO','$CO_2$']#,'$CH_4$']
nu_wgs = np.array([1,-1,-1,1])#,0])
# nu_smr = np.array([4,-2,0,1,-1])
count = 0
syms = np.array(symbols('C:%d'%len(species)))
for i in species:
    exec(species[count] + '= symbols(i)')
    count += 1

# defining rxn variable type
class rxn():
    def __init__(self,rev,fwd,nu):
        self.rev = rev
        self.fwd = fwd
        self.nu = nu

# defining r_wgs, Graven 1953
# rev = ((9.5E10*math.exp(-57000/(R*T))*(H2**0.5)*CO2)/(1+3600*CO))
# fwd = ((5E12*math.exp(-67300/(R*T)))*(CO**0.5)*H2O)/((1+1.2E4*H2)**0.5) #ignore these errors its just bc of line 24 defining symbols without having them explicitly written as code
# r_wgs_nocat = rxn(rev,fwd,nu_wgs)
# del rev, fwd

# defining r_los, Smith 2020
fwd = norxn
k0 = 18.5
Ea = 124.1
rev = k0*math.exp(Ea/(R*T))*(CO2)
r_los = rxn(rev,fwd,[0,0,0,-1])
del rev, fwd, k0, Ea

#defining r_wgs 1% Pt/Al2O3, Phatak 2007
# Ea = 84 #kJ/mol, 285-345degC
# order = [-0.44,1.1,0.1,-0.07] #H2, H2O, CO, CO2
# β = (CO2*H2)/(K_wgs*CO*H2O) #approach to equilibrium
# del Ea,order,β

#defining r_wgs 1% Pt/Al2O3, Kim 2012 (rev)
# defining r_wgs 2%pt/al2o3, fwd from grenoble
fwd = (1.91E6) * math.exp(-19.6/(R*T)) * (CO**-0.21) * (H2O**0.75) #molecules/s/activesite
# fwd *= 1/(6.022E-23)
k = 0.055/3600
α = 0.323
β = 0.702
rev = k*(CO2**α)*(H2**β) #mol/s/active site, powerlaw from Kim 2012
# k = 0.308 #mol/h/gcat/atm
# k *= mcat
# K1 = 0.160
# K2 = 1.254
# rev = k*(CO2*H2 - (CO*H2O/K_wgs))/((1+K1*CO2 + K2*H2 + (CO/K4) + (H2O/K5))**2) #kim 2012, associative mechanism
r_wgs_cat = rxn(rev,fwd,nu_wgs)
del k,α,β,rev,fwd

r_wgs = r_wgs_cat

spec = 0
for i in species:  
    string = str('d'+i + '=')
    wgspart = str()
    lospart = str()
    count1 = 0
    for j in [r_wgs,r_los]:
        # print(i +':'+ str(j.nu[spec]))
        if j.nu[spec]>0:
            part = j.nu[spec] * j.fwd
        if j.nu[spec]<0:
            part = j.nu[spec] * j.rev
        if j.nu[spec]==0:
            part = norxn
        # print(part)            
        if count1 == 0:
            wgspart = part
        if count1 == 1:
            lospart = part
        count1 += 1
        
    string += str(str(wgspart) + '+' + str(lospart))
    print(string + '\n')
    exec(string)
    if i != species[-1]:
        spec += 1