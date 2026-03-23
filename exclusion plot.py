#cross section calculation for axion like particle
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd


alpha = 1/137 #fine structure constant
c=3*1e10 #speed of light in cm/s
m_e=0.511 #electron mass in MeV
v= 10-3    #velocity of dark matter in units of c
mass_H = 1.67 *1e-24 #mass of hydrogen atom in g
mass_C = 1.99 *1e-23 #mass of carbon atom in g
mass_F = 3.15 *1e-23 #mass of fluorine atom in g
A_C= 12  #NUMBER OF NUCLEONS IN CARBON
A_H= 1 #NUMBER OF NUCLEONS IN HYDROGEN
A_F= 19 #NUMBER OF NUCLEONS IN FLUORINE
barn=1e-24 #1 barn in cm^2
xsection=[]
mass=[]
#COUPLING CONSTANT
f_a=4*1e10 #axion decay constant in MeV
g_aee = 2*m_e/f_a #axion-photon coupling constant 
print(f"Axion-electron coupling constant (g_aee): {g_aee:.2e}")

sigma_H= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\hydrogenpa.csv") #read photoelectric cross section data for hydrogen from CSV file
sigma_peH= sigma_H["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section OF H in cm^2/g
energyH = sigma_H["Energy_MeV"].to_numpy() #energy in MeV


#energyH_keV = energyH * 1e3 #convert energy from MeV to keV

sigma_C= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\carbon ca.csv") #read photoelectric cross section data for carbon from CSV file
sigma_peC= sigma_C["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of C in cm^2/g
energyC = sigma_C["Energy_MeV"].to_numpy() #energy in MeV  
energyC_keV = energyC * 1e3 #convert energy from MeV to keV
#print( mass_C, mass_F, mass_H)
sigma_F= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\flourine pa.csv") #read photoelectric cross section data for fluorine from CSV file
sigma_peF= sigma_F["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of F in cm^2/g
energyF = sigma_F["Energy_MeV"].to_numpy() #energy in MeV  
energyF_keV = energyF * 1e3 #convert energy from MeV to keV
total_rate=0

sigma_T=2*sigma_peH*mass_H + 2*sigma_peC*mass_C + 4*sigma_peF*mass_F #total photoelectric cross section in cm^2 
#print(f"Total photoelectric cross section (sigma_T): {sigma_T} cm^2")

energy= 0.02 #energy of axion in MeV
term_1= 3/((16*np.pi)*v)
term_2= (g_aee**2/(alpha * m_e**2)) 
term_3= (1-(v**(2/3)/3)) 
for i in range(len(energyH)):
   cross_section = sigma_T[i]*term_1*term_2*term_3*((energyH[i])**2) #cross section in cm^2
   rate1= 1.9*1e19*((g_aee**2)/A_C)*energyH[i]*(sigma_peH[i]*mass_H/barn)
   rate2= 1.9*1e19*((g_aee**2)/A_H)*energyH[i]*(sigma_peC[i]*mass_C/barn)
   rate3= 1.9*1e19*((g_aee**2)/A_F)*energyF[i]*(sigma_peF[i]*mass_F/barn)
   rate = rate1 + rate2 + rate3 #absorption rate in kg^-1 day^-1
   
   #print(f"Energy: {energyH[i]:.4f} MeV, Cross Section: {cross_section:.2e} cm^2, Absorption Rate: {rate:.4e} kg^-1 day^-1")


for i in range(len(energyH)):
    #print(f"the energy of the axion is {energyH[i]} MeV")
    mass=energyH[i]
    #print(f"the mass of the axion like particle is {mass:.4f} MeV")
    rate=3.0 
    sigma=rate * barn * A_C*A_F*A_H/(g_aee**2 * mass *1e3*(A_F+A_C+A_H)*1.9E22) #cross section in cm^2
    #sigma=1/mass
    cross_section = sigma*term_1*term_2*term_3*((mass)**2)
    sigma_a= sigma*g_aee**2*3*mass**2/(16*np.pi*alpha*m_e**2*v) #cross section in cm^2
   
    #print(sigma , energyH[i])
    xsection.append(sigma )
    
#print(xsection)
plt.plot(energyH, xsection,  color='b')
plt.xscale("log")
# plt.yscale("log")
plt.xlabel('Mass (MeV)')
plt.ylabel('Cross Section (cm²)')
plt.title('Axion Photoelectric Cross Section')
plt.show()
