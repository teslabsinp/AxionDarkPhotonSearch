import numpy as np
from scipy import integrate
from scipy.integrate import quad, simpson
from scipy.integrate import nquad
import matplotlib.pyplot as plt
from scipy.special import erf
import pandas as pd
from matplotlib.ticker import LogFormatterSciNotation 
#hello

# Physical constants
c = 3.0e8  # speed of light (m/s)
alpha = 1/137  # fine-structure constant
m_e = 0.511e3 # electron mass in KeV/c^2
rho_dm= 0.3 *1e12  # convert GeV/cm3 to keV/m3
print(f"Dark matter density rho_dm: {rho_dm:.4e} keV/m^3")
v0 = 220e3    # m/s
v_E = 232e3   # m/s
v_esc = 544e3 # m/s
mass_H=1.67 *1e-24 #mass of hydrogen atom in g
mass_C=1.99 *1e-23 #mass of carbon atom in g
mass_F=3.15 *1e-23 #mass of fluorine
eff=0.5 #efficiency of the detector
exp=10 #exposure in kg*day
pb=1e-36 #picobarn in cm^2

f_a=4e13 #axion decay constant in KeV
g_aee = 2*m_e/f_a #axion-photon coupling constant
print(f"Axion-electron coupling constant g_ae: {g_aee:.4e}")
check=g_aee
dr_deH= []
dr_deC= []
dr_deF= []
dr_deTotal= []

#velocity distribution function 
def kappa(vesc, v0):
    x_esc = vesc / v0
    return erf(x_esc) - (2/np.sqrt(np.pi)) * x_esc * np.exp(-x_esc**2)
#print(f"Normalization factor kappa: {kappa(v_esc, v0):.8e}")

v=np.linspace(1e-3, v_esc, 1000) #velocity range from 1E-3 m/s to escape velocity

def integrand(v,theta, v0, v_E):
    x0=v_E/v0
    x=v/v0
    return 1/(np.pi*v0**2)**(3/2) * (1/v**2)*np.exp(-(x**2+x0**2+2*x*x0*np.cos(theta)))*np.sin(theta)*v**2
limits=[(1e-3, v_esc), (0, np.pi)]
integration,error=nquad(integrand, limits, args=(v0, v_E))
print(f"First number (integral value): {integration:.6e}")
#print(f"Second number (estimated error): {error:.4e}")

def reduced_mass(m1, m2):
    return m1 * m2 / (m1 + m2) 
print(f"Reduced mass of axion-like particle and electron: {reduced_mass(1000, m_e):.4e} keV/c^2")

def DR_DE(m_a, sigma_pe):
    mu = reduced_mass(m_a, m_e)
    term=sigma_pe*m_a 
    prefactor = 3*c*(rho_dm/alpha) / (mu**2*m_e**2*256)
    return prefactor*g_aee*term/kappa(v_esc, v0)


sigma_H= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\hydrogenpa.csv") #read photoelectric cross section data for hydrogen from CSV file
sigma_peH= sigma_H["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section OF H in cm^2/g
xsectionH= sigma_peH*mass_H*1e-4   #photoelectric cross section of H in m^2
energyH = sigma_H["Energy_MeV"].to_numpy() #energy in MeV
energyH_keV = energyH * 1e3 #convert energy from MeV to keV

sigma_C= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\carbon ca.csv") #read photoelectric cross section data for carbon from CSV file
sigma_peC= sigma_C["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of C in cm^2/g
xsectionC= sigma_peC*mass_C*1e-4   #photoelectric cross section of C in m^2
energyC = sigma_C["Energy_MeV"].to_numpy() #energy in MeV 
energyC_keV = energyC * 1e3 #convert energy from MeV to keV

sigma_F= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\flourine pa.csv") #read photoelectric cross section data for fluorine from CSV file
sigma_peF= sigma_F["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of F in cm^2/g
xsectionF= sigma_peF*mass_F*1e-4   #photoelectric cross section of F in m^2
energyF = sigma_F["Energy_MeV"].to_numpy() #energy in MeV 
energyF_keV = energyF * 1e3 #convert energy from MeV to keV

xsection_total= 2*xsectionH + 2*xsectionC + 4*xsectionF

for i in range(len(energyH_keV)):
    dr_deH.append(5.4e20* (DR_DE(energyH_keV[i], xsectionH[i]))) # convert sec into days and one of the keV in the denominator into joules
    dr_deC.append(5.4e20 * (DR_DE(energyC_keV[i], xsectionC[i])))
    dr_deF.append(5.4e20 * (DR_DE(energyF_keV[i], xsectionF[i])))
    
    dr_deTotal.append(0.02 * dr_deH[i] + 0.235 * dr_deC[i] + 0.745 * dr_deF[i])
    
#print(f"Energy: {energyH_keV[5]:.2f} keV,photoelectric cross section: {xsectionH[5]} dR/dEH: {dr_deH[5]:.2e} events/kg/day/keV")
#print(f"Energy: {energyH_keV[5]:.2f} keV, dR/dE for H: {dr_deH[5]:.2e} events/kg/day/keV, dR/dE for C: {dr_deC[5]:.2e} events/kg/day/keV, dR/dE for F: {dr_deF[5]:.2e} events/kg/day/keV")
#print(f"Sample dR/dE for H at {energyH_keV[5]:.2f} keV: {dr_deH[5]:.2e} events/kg/day/keV")
#print(f"Sample dR/dE for C at {energyC_keV[5]:.2f} keV: {dr_deC[5]:.2e} events/kg/day/keV")
#print(f"Sample dR/dE for F at {energyF_keV[5]:.2f} keV: {dr_deF[5]:.2e} events/kg/day/keV")
print(f"Sample Total dR/dE at {energyH_keV[5]:.2f} keV: {dr_deTotal[5]:.2e} events/kg/day/keV")

rateH= integrate.simpson(dr_deH, x=energyH_keV)
rateC= integrate.simpson(dr_deC , x=energyC_keV)
rateF= integrate.simpson(dr_deF, x=energyF_keV)
rateT= integrate.simpson(dr_deTotal,x=energyH_keV)
print(f"the absorption rates for H: {rateH} ,C: {rateC},F:{rateF}, and total rate ={rateT}")




plt.figure(figsize=(18, 10))
plt.subplot(1, 3, 1)
plt.plot(energyC_keV, xsectionC, label='Carbon', color='orange')
plt.plot(energyH_keV, xsectionH, label='Hydrogen', color='blue')
plt.plot(energyF_keV, xsectionF, label='Fluorine', color='green')   
plt.plot(energyH_keV, xsection_total, label='Total', color='red', linestyle='--')
plt.xscale('log')
plt.yscale('log')
plt.xlabel('Energy (keV)', fontsize=15)
plt.ylabel('Photoelectric Cross Section (cm^2)', fontsize=15)
plt.title('Photoelectric Cross Section vs Energy', fontsize=15)
plt.grid(True, which="both", ls="--")
plt.legend(loc='upper right')

plt.subplot(1, 3, 2)
plt.plot(energyH_keV, reduced_mass(energyH_keV,m_e), label='reduced mass', color='blue')
highlight_y = 511
plt.axhline(y=highlight_y,label="511keV", color='black', 
            linestyle='--', linewidth=1.5, alpha=0.8)
plt.xscale('log')
plt.yscale('log')
plt.xlabel('mass of axion-like particle (keV)', fontsize=15)
plt.ylabel('reduced mass (keV)', fontsize=15)
plt.title('Reduced Mass vs mass of axion-like particle', fontsize=15)
plt.legend()
plt.grid(True, which="both", ls="--")


plt.subplot(1, 3, 3)
plt.plot(energyH_keV, dr_deH, label='Hydrogen', color='blue')
plt.plot(energyC_keV, dr_deC, label='Carbon', color='orange')
plt.plot(energyF_keV, dr_deF, label='Fluorine', color='green')
plt.plot(energyH_keV, dr_deTotal, label='Total', color='red', linestyle='--')
plt.xscale('log')
plt.yscale('log')
plt.xlabel('Energy (keV)', fontsize=15)
plt.ylabel(r'$dR/dE$ (events/kg/day/keV)', fontsize=15)
plt.grid(True, which="both", ls="--")
plt.legend(loc='upper right')
plt.title('Absorption Spectrum of Axion-like Particles', fontsize=15)
plt.tight_layout()
plt.show()

