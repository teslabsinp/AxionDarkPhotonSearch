#cross section calculation for axion like particle
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

#define constants
alpha = 1/137 #fine structure constant
c=3*1e10 #speed of light in cm/s
m_e=0.511 #electron mass in MeV

f_a=4*1e10 #axion decay constant in MeV
N_a=6.022*1e23 #Avogadro's number
rh_dm = 0.4 #local dark matter density in GeV/cm^3
epsilon = 1e-12 #kinetic mixing parameter for dark photon
barn=1e-24 #1 barn in cm^2
A_C= 12  #NUMBER OF NUCLEONS IN CARBON
A_H= 1 #NUMBER OF NUCLEONS IN HYDROGEN
A_F= 19 #NUMBER OF NUCLEONS IN FLUORINE
mass_H = 1.67 *1e-24 #mass of hydrogen atom in g
mass_C = 1.99 *1e-23 #mass of carbon atom in g
mass_F = 3.15 *1e-23 #mass of fluorine atom in g
mass_molecule = 1.69e-22 #mass of molecule in g
molar_mass = 102e-3 #molar mass of C2H2F4 in kg/mol
mass_a =10**-3 #mass of axion in kev

mass_DP=10**-2 #mass of dark photon in kev
#COUPLING CONSTANT
g_aee = 2*m_e/f_a #axion-photon coupling constant 
print(f"Axion-electron coupling constant (g_aee): {g_aee:.2e}")
sigma_H= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\hydrogenpa.csv") #read photoelectric cross section data for hydrogen from CSV file
sigma_peH= sigma_H["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section OF H in cm^2/g
energyH = sigma_H["Energy_MeV"].to_numpy() #energy in MeV
v= np.sqrt(1-(mass_a/energyH)**2)
energyH_keV = energyH * 1e3 #convert energy from MeV to keV

sigma_C= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\carbon ca.csv") #read photoelectric cross section data for carbon from CSV file
sigma_peC= sigma_C["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of C in cm^2/g
energyC = sigma_C["Energy_MeV"].to_numpy() #energy in MeV  
energyC_keV = energyC * 1e3 #convert energy from MeV to keV

sigma_F= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\flourine pa.csv") #read photoelectric cross section data for fluorine from CSV file
sigma_peF= sigma_F["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of F in cm^2/g
energyF = sigma_F["Energy_MeV"].to_numpy() #energy in MeV  
energyF_keV = energyF * 1e3 #convert energy from MeV to keV
total_rate=0

sigma_T=2*sigma_peH*mass_H + 2*sigma_peC*mass_C + 4*sigma_peF*mass_F #total photoelectric cross section in cm^2
#print(f"Total photoelectric cross section (sigma_T): {sigma_T} cm^2") 
#cross section calculation
term_1= 3/((16*np.pi)*v)
term_2= (g_aee**2/(alpha * m_e**2)) 
term_3= (1-v**(2/3)/3)

cross_section = []
cross_section_DP = []
for j in enumerate(sigma_T):
  # print(f"Energy: {energy_keV[i]} keV, Photoelectric cross section: {val} cm^2/g")
   xsec = j[1]*term_1[j[0]]*term_2*term_3[j[0]]*((energyH[j[0]])**2) #cross section in cm^2
   cross_section.append(xsec)
   #print(f"Axion mass: {energy_keV[i]} keV, Cross section: {cross_section} cm^2/g")
   rate1= 1.9e19*((g_aee**2)/A_C)*mass_a*(sigma_peH[j[0]]*mass_H/barn)
   rate2= 1.9e19*((g_aee**2)/A_H)*mass_a*(sigma_peC[j[0]]*mass_C/barn)
   rate3= 1.9e19*((g_aee**2)/A_F)*mass_a*(sigma_peF[j[0]]*mass_F/barn)
   
   rate = rate1 + rate2 + rate3 #absorption rate in kg^-1 day^-1
   #print("the expected rate for the axion like particle is ",rate)
   #DARK PHOTON ABSORPTION RATE CALCULATION
   xsec_DP = epsilon**2*j[1]/v[j[0]] #cross section for dark photon absorption in cm^2
   cross_section_DP.append(xsec_DP)
   rate_DP = rh_dm*1e6*(epsilon**2/mass_DP)*(j[1]*c*N_a/molar_mass) #absorption rate for dark photon in kg^-1 day^-1
   print("sigma_T :", j[1], "sigma_C:", sigma_peC[j[0]], "sigma_F:", sigma_peF[j[0]], "sigma_H:", sigma_peH[j[0]], "cross-section: ", xsec, "rate1: ", rate1, "rate2: ", rate2, "rate3: ", rate3, " xsec dp: ", xsec_DP , "energy: ", energyH[j[0]] ,"rate_DP:",rate_DP )  
  

 
#print(f"Energy: {energyH_keV} keV, rate1: {rate1} kg^-1 day^-1, rate2: {rate2} kg^-1 day^-1, rate3: {rate3} kg^-1 day^-1")  
plt.figure(figsize=(10, 10))

plt.subplot(1, 2, 1)
plt.xscale("log")
plt.yscale("log")
plt.plot(energyH, cross_section, label='Axion Absorption Cross Section', color='green')
plt.xlabel('Energy (MeV)')
plt.ylabel('Cross Section (cm²)')
plt.title('Axion Absorption Cross Section vs Energy') 

plt.subplot(1, 2, 2)
plt.xscale("log")
plt.yscale("log")
plt.plot(energyH, cross_section_DP, label='Dark Photon Absorption Cross Section', color='purple')
plt.xlabel('Energy (MeV)')
plt.ylabel('Cross Section (cm²)')
plt.title('Dark Photon Absorption Cross Section vs Energy') 
plt.show()





