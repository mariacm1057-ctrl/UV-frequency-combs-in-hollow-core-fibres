using Luna
import Luna: PhysData, Modes, Tools
using PyPlot

# --- 1. Parámetros del Láser, Gas y Fibra ---
λ = 260e-9              # 260 nm (Pump UV)
ω = 2π * (PhysData.c / λ)
gas = :N2

a = 11e-6               # Radio del núcleo constante (11 µm)
wallthickness = 120e-9  # Espesor de la membrana constante (120 nm)

# --- 2. Escaneo 1D en Presión ---
pres_vec = range(0.01, 50.0, length=100) # Presión en bar
beta2_vec = zeros(length(pres_vec))

for (i, P) in enumerate(pres_vec)
    m = Antiresonant.ZeisbergerMode(a, gas, P, wallthickness=wallthickness, loss=false)
    beta2_vec[i] = Tools.getβ2(ω, m)
end

# Convertimos beta2 a fs^2 / m
beta2_fs2 = beta2_vec .* 1e30

# --- 3. Generación del Gráfico 1D ---
fig, ax = plt.subplots(figsize=(8, 5))

# Curva principal
ax.plot(pres_vec, beta2_fs2, color="#000066", linewidth=2.0, label=L"$\beta_2(P)$")

# Línea horizontal de referencia en zero dispersion (β2 = 0)
ax.axhline(0, color="black", linestyle="--", linewidth=1.2)

# 🎨 Sombreado de regiones
# Azul para Dispersión Anómala (β2 < 0 -> Solitones posibles)
# Rojo para Dispersión Normal (β2 > 0 -> Sin solitones)
ax.fill_between(pres_vec, beta2_fs2, 0, where=(beta2_fs2 .< 0), color="#03F3FF", alpha=0.25, label="Anómala (β₂ < 0)")
ax.fill_between(pres_vec, beta2_fs2, 0, where=(beta2_fs2 .> 0), color="#FF3D3D", alpha=0.25, label="Normal (β₂ > 0)")

# Formato de los ejes
a_um = Int(round(a * 1e6))
wt_nm = Int(round(wallthickness * 1e9))

ax.set_xlabel("Pressure (bar)", fontsize=13)
ax.set_ylabel(L"$\beta_2$ ($\mathrm{fs}^2/\mathrm{m}$)", fontsize=13)
ax.set_title("Dispersión vs Presión (a = $(a_um) µm, t = $(wt_nm) nm, gas=$gas)", fontsize=14, fontweight="bold")
ax.grid(true, linestyle=":", alpha=0.6)
ax.legend(fontsize=11, loc="best")
ax.tick_params(axis="both", labelsize=11)

plt.tight_layout()
savefig("beta2_vs_presion_1D_gas_$gas a=$a t=$wallthickness.png", dpi=300)
display(gcf())