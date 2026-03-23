import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

alpha = 1/137 #fine structure constant
v_axion =1e-3 #velocity in terms of c
m_e=511 #electron mass in KeV
mass_H = 1.67 *1e-24 #mass of hydrogen atom in g
mass_C = 1.99 *1e-23 #mass of carbon atom in g
mass_F = 3.15 *1e-23 #mass of fluorine atom in g 
barn=1e-24 #1 barn in cm^2
xsecC=[]
xsecH=[]
xsecF=[]
xsecT =[]
rateH=[]
rateC=[]
rateF=[]
rateT=[] 
exclusion=[]
A_C= 12  #NUMBER OF NUCLEONS IN CARBON
A_H= 1 #NUMBER OF NUCLEONS IN HYDROGEN
A_F= 19 #NUMBER OF NUCLEONS IN FLUORINE
f_a=4e13 #axion decay constant in KeV
g_aee = 2*m_e/f_a #axion-photon coupling constant
print(f"Axion-electron coupling constant g_ae: {g_aee:.4e}")

sigma_H= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\hydrogenpa.csv") #read photoelectric cross section data for hydrogen from CSV file
sigma_peH= sigma_H["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section OF H in cm^2/g
xsectionH= sigma_peH*mass_H #photoelectric cross section of H in cm^2
energyH = sigma_H["Energy_MeV"].to_numpy() #energy in MeV
energyH_keV = energyH * 1e3 #convert energy from MeV to keV

sigma_C= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\carbon ca.csv") #read photoelectric cross section data for carbon from CSV file
sigma_peC= sigma_C["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of C in cm^2/g
xsectionC= sigma_peC*mass_C  #photoelectric cross section of C in cm^2
energyC = sigma_C["Energy_MeV"].to_numpy() #energy in MeV 
energyC_keV = energyC * 1e3 #convert energy from MeV to keV

sigma_F= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\flourine pa.csv") #read photoelectric cross section data for fluorine from CSV file
sigma_peF= sigma_F["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of F in cm^2/g
xsectionF= sigma_peF*mass_F  #photoelectric cross section of F in cm^2 
energyF = sigma_F["Energy_MeV"].to_numpy() #energy in MeV 
energyF_keV = energyF * 1e3 #convert energy from MeV to keV 

xsection_total=2*xsectionH + 2*xsectionC + 4*xsectionF
#print(xsection_total)
term_1= 3/(16*np.pi*v_axion)
term_2= (g_aee**2/(alpha * m_e**2)) 
for i in range(len(sigma_C)):
   xsecH.append(xsectionH[i]*term_1*term_2*((energyH_keV[i])**2)) 
   xsecC.append(xsectionC[i]*term_1*term_2*((energyC_keV[i])**2)) 
   xsecF.append(xsectionF[i]*term_1*term_2*((energyF_keV[i])**2)) 
   
   #print(f"the cross sections for H :{xsecH[i]}, C: {xsecC[i]}, and F : {xsecF[i]}")
   xsecT.append(2*xsecH[i]+2*xsecF[i]+4*xsecC[i])
   #print(F"the total cross section for C2H2F4:{xsecT[i]}")
   rateH.append(1.9e19*g_aee**2*xsectionH[i]*energyH_keV[i]/(A_H*barn))
   rateC.append(1.9e19*g_aee**2*xsectionC[i]*energyC_keV[i]/(A_C*barn))
   rateF.append(1.9e19*g_aee**2*xsectionF[i]*energyF_keV[i]/(A_F*barn))
   print(f"the RATE for H :{rateH[i]}, C: {rateC[i]}, and F : {rateF[i]} for energy : {energyH_keV[i]}")
   rateT.append(0.02*rateH[i]+0.235*rateC[i]+0.745*rateF[i])
   print(f'the rate is {rateT[i]}, energy is {energyH_keV[i]}')
   exclusion.append(2.3*1e-36/(10*rateT[i]))
   print(f"the exclusion {exclusion[i]} for energy {energyH_keV[i]}")
  

plt.subplot(1,3,1)
plt.loglog(energyH_keV, xsecH, color="blue", label="cross section ALP for H")
plt.xlabel('mass(keV)',fontsize=12)
plt.ylabel('cross section($cm^2$)',fontsize=12)
plt.loglog(energyH_keV, xsecC, color="GREEN", label="cross section ALP for C")
plt.loglog(energyH_keV, xsecF, color="cyan", label="cross section ALP for F")
plt.loglog(energyH_keV, xsecT, color="red", label="total cross section ALP for $C_2H_2F_4$")
plt.grid()
plt.legend()


plt.subplot(1,3,2)
plt.xlabel('mass(keV)', fontsize=12)
plt.ylabel('rate ($kg^{-1}day^{-1}$)',fontsize=12)
plt.loglog(energyH_keV, rateH, color="blue", label="rate ALP for H")
plt.loglog(energyH_keV, rateC, color="GREEN", label="rate ALP for C")
plt.loglog(energyH_keV, rateF, color="cyan", label="rate ALP for F")
plt.loglog(energyH_keV, rateT, color="red", label="rate ALP for $C_2H_2F_4$")
plt.grid()
plt.legend(loc='best')

plt.subplot(1,3,3)
plt.xlabel('mass(keV)',fontsize=12)
plt.ylabel('cross section($cm^2$)',fontsize=12)
plt.loglog(energyC_keV,exclusion , color='green')
plt.grid()
plt.subplots_adjust(wspace=0.22)
plt.show()