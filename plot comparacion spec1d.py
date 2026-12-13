import numpy as np
import matplotlib.pyplot as plt
import os

λ0 = 257e-9            # 257 nm
f0 = 299792458/λ0 


ruta_base = os.path.dirname(os.path.abspath(__file__))
files = [
    ("7_spec1d_N2_z=0.8 m.txt", "N$_2$", "blue"),
    ("14_spec1d_H2_z=1 m.txt", "H$_2$", "red"),
]

# =====================================================
# Figura
# =====================================================

plt.figure(figsize=(10,6))

for filename, label, col in files:

    filepath = os.path.join(ruta_base, filename)

    data = np.loadtxt(filepath)

    freq = data[:,0]
    sed  = data[:,1]

    plt.plot(freq, sed, lw=2, label=label, color=col )

plt.yscale("log")
plt.ylim((1e-22, 1e-15))
plt.xlim((0.7, 1.9))

plt.xlabel("Frequency (PHz)", fontsize=14)
plt.ylabel("Spectral Energy Density", fontsize=14)
plt.tick_params(labelsize=14)

plt.axvline(f0*1e-15, color="#FBFF00", linestyle="--", linewidth=1.5, label="Pump (257 nm)")
#Stokes y Anti-Stokes H2
s1_H = 1.042e15
s2_H  = 9.18e14
s3_H  = 7.93e14
as1_H  = 1.29e15
as2_H  = 1.41e15
as3_H  = 1.54e15
plt.axvline(s1_H *1e-15, color="#F88484", linestyle="--", linewidth=1.5, label="S/AS H₂")
plt.axvline(s2_H *1e-15, color="#F88484", linestyle="--", linewidth=1.5)
plt.axvline(s3_H *1e-15, color="#F88484", linestyle="--", linewidth=1.5)
plt.axvline(as1_H *1e-15, color="#F88484", linestyle="--", linewidth=1.5)
plt.axvline(as2_H *1e-15, color="#F88484", linestyle="--", linewidth=1.5)
plt.axvline(as3_H *1e-15, color="#F88484", linestyle="--", linewidth=1.5)
#Stokes y Anti-Stokes N2
s1_N = 1.097e15
s2_N = 1.027e15
s3_N = 9.577e14
as1_N = 1.23e15
as2_N = 1.3e15
as3_N = 1.37e15
#title("Espectro para P = $pres bar, energy = $(energy*1e6) µJ")
plt.axvline(s1_N*1e-15, color="#0D92FF", linestyle="--", linewidth=1.5, label="S/AS N₂")
plt.axvline(s2_N*1e-15, color="#0D92FF", linestyle="--", linewidth=1.5)
plt.axvline(s3_N*1e-15, color="#0D92FF", linestyle="--", linewidth=1.5)
plt.axvline(as1_N*1e-15, color="#0D92FF", linestyle="--", linewidth=1.5)
plt.axvline(as2_N*1e-15, color="#0D92FF", linestyle="--", linewidth=1.5)
plt.axvline(as3_N*1e-15, color="#0D92FF", linestyle="--", linewidth=1.5)
#legend(bbox_to_anchor=(1.05, 1), loc="upper left", fontsize=10)


#plt.grid(True, which="both", alpha=0.3)
plt.grid(False)

plt.legend(fontsize=14)

plt.tight_layout()

plt.show()