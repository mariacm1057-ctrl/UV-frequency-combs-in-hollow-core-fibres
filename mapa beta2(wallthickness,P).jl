using Luna
import Luna: PhysData, Modes, Tools
using PyPlot

# --- 1. Parámetros del Láser y Gas ---
λ = 260e-9              # 260 nm (Pump UV)
ω = 2π * (PhysData.c / λ)
gas = :H2
a = 11e-6               # Radio del núcleo

# --- 2. Escaneo 2D ---
pres_vec = range(0.01, 3.0, length=200)               # Presión en bar
wallthickness_vec = range(100e-9, 600e-9, length=200) # Espesor en m

beta2_map = zeros(length(wallthickness_vec), length(pres_vec))

for (j, P) in enumerate(pres_vec)
    for (i, wt) in enumerate(wallthickness_vec)
        m = Antiresonant.ZeisbergerMode(a, gas, P, wallthickness=wt, loss=false)
        beta2_map[i, j] = Tools.getβ2(ω, m)
    end
end
# --- 3. Escalado Logarítmico Simétrico con Colormap Personalizado ---
colors = PyPlot.matplotlib.colors

# Convertimos beta2 a fs^2 / m
beta2_fs2 = beta2_map .* 1e30

##
# 🎨 DEFINICIÓN DE COLORES PERSONALIZADOS (Azul -> Blanco -> Rojo)
# Puedes cambiar los códigos HEX para ajustar la tonalidad exacta
c_anomala_oscura = "#000066"  # Azul muy oscuro (dispersión muy anómala)
c_anomala_clara  = "#03F3FF"  # Azul (dispersión anómala moderada)
c_cero           = "#FFFFFF"  # Blanco para β2 = 0
c_normal_clara   = "#FF3D3D"  # Rojo (dispersión normal moderada)
c_normal_oscura  = "#B50000"  # Rojo oscuro / Granate (dispersión muy normal)

mi_cmap = colors.LinearSegmentedColormap.from_list(
    "custom_divergent", 
    [c_anomala_oscura, c_anomala_clara, c_cero, c_normal_clara, c_normal_oscura]
)

fig, ax = plt.subplots(figsize=(9, 6.5))
wt_nm = wallthickness_vec .* 1e9

# Normalización con el cero centrado
norm_symlog = colors.SymLogNorm(linthresh=10.0, linscale=1.0, vmin=-0.5e5, vmax=0.5e5, base=10)

im = ax.pcolormesh(pres_vec, wt_nm, beta2_fs2, shading="auto", cmap=mi_cmap, norm=norm_symlog)

cb = plt.colorbar(im, ax=ax)
cb.set_label(L"$\beta_2$ ($\mathrm{fs}^2/\mathrm{m}$)", fontsize=20)
cb.ax.tick_params(labelsize=20)

# Dibujamos la línea continua exactamente en beta2 = 0
cs = ax.contour(pres_vec, wt_nm, beta2_fs2, levels=[0], colors="black", linestyles="--", linewidths=1.5)
ax.clabel(cs, inline=true, fontsize=10, fmt=Dict(0 => "β₂ = 0"))

# Líneas horizontales

ax.axhline(120, color="#FBFF00", linestyle="--", linewidth=4, label="t=120 nm")
ax.axhline(430, color="#FBFF00", linestyle="-.", linewidth=4, label="t=430 nm")
t_test = 140
#ax.axhline(t_test, color="#FBFF00", linestyle=":", linewidth=4, label="t=$t_test nm")

ax.set_xlabel("Pressure (bar)", fontsize=20)
ax.set_ylabel("Wall thickness (nm)", fontsize=20)
ax.set_title(L"Dispersion $\beta_2(P, t)$ at constant $a = %$(a*1e6)$ µm for %$gas", fontsize=16, fontweight="bold")
ax.tick_params(axis="both", labelsize=20)

ax.legend(fontsize=17, loc="upper right", framealpha=0.95)

plt.tight_layout()
savefig("mapa 2D_beta2_symlog_gas_$(gas).png", dpi=300)
display(gcf())