import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

### test git for Sadique

rho= 0.4e6 #keV/cm3
v_dp =1e-3 #velocity in terms of c
c=3e10 #velocity of light in cm/sec
mass_H = 1.67 *1e-27 #mass of hydrogen atom in kg
mass_C = 1.99 *1e-26 #mass of carbon atom in kg
mass_F = 3.15 *1e-26 #mass of fluorine atom in kg
barn=1e-24 #1 barn in cm^2
epsilon=1e-8
N_H=6.022e26
N_C=5.018e25
N_F=3.169e25
xsectdpH=[]
xsectdpF=[]
xsectdpC=[]
xsectdpT=[]

rateH=[]
rateC=[]
rateF=[]
rateT=[]
exclusion=[]
A_C= 12  #NUMBER OF NUCLEONS IN CARBON
A_H= 1 #NUMBER OF NUCLEONS IN HYDROGEN
A_F= 19 #NUMBER OF NUCLEONS IN FLUORINE


sigma_H= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\hydrogenpa.csv") #read photoelectric cross section data for hydrogen from CSV file
sigma_peH= sigma_H["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section OF H in cm^2/g
xsectionH= sigma_peH*mass_H*1e3   #photoelectric cross section of H in cm^2 (1e3 since mass in kg)
energyH = sigma_H["Energy_MeV"].to_numpy() #energy in MeV
energyH_keV = energyH * 1e3 #convert energy from MeV to keV

sigma_C= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\carbon ca.csv") #read photoelectric cross section data for carbon from CSV file
sigma_peC= sigma_C["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of C in cm^2/g
xsectionC= sigma_peC*mass_C*1e3 #photoelectric cross section of C in cm^2
energyC = sigma_C["Energy_MeV"].to_numpy() #energy in MeV 
energyC_keV = energyC * 1e3 #convert energy from MeV to keV

sigma_F= pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\flourine pa.csv") #read photoelectric cross section data for fluorine from CSV file
sigma_peF= sigma_F["PhotoelAbs_cm2_per_g"].to_numpy() #photoelectric cross section of F in cm^2/g
xsectionF= sigma_peF*mass_F*1e3  #photoelectric cross section of F in cm^2 
energyF = sigma_F["Energy_MeV"].to_numpy() #energy in MeV 
energyF_keV = energyF * 1e3 #convert energy from MeV to keV 

xsection_total=2*xsectionH + 2*xsectionC + 4*xsectionF

term=epsilon**2*rho*c*86400
for i in  range(len(energyH_keV)):
    xsectdpH.append((epsilon**2/v_dp)*xsectionH[i])
    xsectdpC.append((epsilon**2/v_dp)*xsectionC[i])
    xsectdpF.append((epsilon**2/v_dp)*xsectionF[i])
    print(f"the cross sections for H :{xsectdpH[i]}, C: {xsectdpC[i]}, and F : {xsectdpF[i]} for energy : {energyH_keV[i]}")
    xsectdpT.append((epsilon**2/v_dp)*xsection_total[i])
    print(F"the total cross section for C2H2F4:{xsectdpT[i]}")
    rateH.append(term*xsectionH[i]*N_H/energyH_keV[i])
    rateF.append(term*xsectionF[i]*N_F/energyF_keV[i])
    rateC.append(term*xsectionC[i]*N_C/energyC_keV[i])
    print(f"the RATE for H :{rateH[i]}, C: {rateC[i]}, and F : {rateF[i]} for energy : {energyH_keV[i]}")
    rateT.append(0.02*rateH[i]+0.235*rateC[i]+0.745*rateF[i]) 
    print(f'the rate is {rateT[i]}, energy is {energyH_keV[i]}')
    exclusion.append(2.3*1e-36/(10*rateT[i]))

plt.subplot(1,3,1)
plt.loglog(energyH_keV, xsectdpH, color="blue", label="cross section dp for H")
plt.xlabel('mass(keV)',fontsize=12)
plt.ylabel('cross section($cm^2$)',fontsize=12)
plt.loglog(energyH_keV, xsectdpC, color="GREEN", label="cross section dP for C")
plt.loglog(energyH_keV, xsectdpF, color="cyan", label="cross section dP for F")
plt.loglog(energyH_keV, xsectdpT, color="red", label="total cross section dP for $C_2H_2F_4$")
plt.grid()
plt.legend()

plt.subplot(1,3,2)
plt.xlabel('mass(keV)', fontsize=12)
plt.ylabel('rate ($kg^{-1}day^{-1}$)',fontsize=12)
plt.loglog(energyH_keV, rateH, color="blue", label="rate dP for H")
plt.loglog(energyH_keV, rateC, color="GREEN", label="rate dP for C")
plt.loglog(energyH_keV, rateF, color="cyan", label="rate dP for F")
plt.loglog(energyH_keV, rateT, color="red", label="rateP for $C_2H_2F_4$")
plt.grid()
plt.legend(loc='best')

plt.subplot(1,3,3)
plt.xlabel('mass(keV)',fontsize=12)
plt.ylabel('cross section($cm^2$)',fontsize=12)
plt.loglog(energyC_keV,exclusion , color='green')
plt.grid()
plt.subplots_adjust(wspace=0.22)
plt.show()