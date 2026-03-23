import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
cross = pd.read_csv("C:\\Users\\mdsad\\OneDrive\\ドキュメント\\DARK PHOTON\\DARK ABSORPTION\\rate(kg^-1 day^-1) energy(MeV) cross sec.csv")
print(cross)
cross_section=cross["cross_section(cm^2)"].to_numpy()
mass=cross["energy(MeV)"].to_numpy()

plt.plot(mass, cross_section, label='Total Cross Section')
plt.xscale("log")
plt.yscale("log")
plt.xlabel("mass (MeV)")
plt.ylabel('Total Cross Section (cm²)')
plt.title('Total  Cross Section vs Energy')
plt.show()