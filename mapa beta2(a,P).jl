using Luna
import Luna: PhysData, Modes, Tools
using PyPlot

# --- 1. Parámetros del Láser, Gas y Fibra ---
λ = 260e-9               # 260 nm (Pump UV)
ω = 2π * (PhysData.c / λ)
gas = :H2
wallthickness = 120e-9   # Grosor de la membrana constante (ej. 120 nm)

# --- 2. Escaneo 2D (Presión vs Radio del núcleo a) ---
pres_vec = range(0.01, 3.0, length=200)       # Presión en bar
a_vec = range(5e-6, 50e-6, length=200)        # Radio del núcleo de 5 a 50 µm

beta2_map = zeros(length(a_vec), length(pres_vec))

for (j, P) in enumerate(pres_vec)
    for (i, radius) in enumerate(a_vec)
        m = Antiresonant.ZeisbergerMode(radius, gas, P, wallthickness=wallthickness, loss=false)
        beta2_map[i, j] = Tools.getβ2(ω, m)
    end
end

# --- 3. Escalado Logarítmico Simétrico con Colormap Personalizado ---
colors = PyPlot.matplotlib.colors

# Convertimos beta2 a fs^2 / m
beta2_fs2 = beta2_map .* 1e30
##
# 🎨 DEFINICIÓN DE COLORES PERSONALIZADOS (Azul -> Blanco -> Rojo)
c_anomala_oscura = "#000066"  # Azul muy oscuro
c_anomala_clara  = "#03F3FF"  # Azul claro
c_cero           = "#FFFFFF"  # Blanco para β2 = 0
c_normal_clara   = "#FF3D3D"  # Rojo claro
c_normal_oscura  = "#B50000"  # Rojo oscuro

mi_cmap = colors.LinearSegmentedColormap.from_list(
    "custom_divergent", 
    [c_anomala_oscura, c_anomala_clara, c_cero, c_normal_clara, c_normal_oscura]
)

fig, ax = plt.subplots(figsize=(9, 6.5))
a_um = a_vec .* 1e6 # Convertimos a micrómetros para el eje Y

# Normalización con el cero centrado
norm_symlog = colors.SymLogNorm(linthresh=10.0, linscale=1.0, vmin=-1e4, vmax=1e4, base=10)

im = ax.pcolormesh(pres_vec, a_um, beta2_fs2, shading="auto", cmap=mi_cmap, norm=norm_symlog)

cb = plt.colorbar(im, ax=ax)
cb.set_label(L"$\beta_2$ ($\mathrm{fs}^2/\mathrm{m}$)", fontsize=20)
cb.ax.tick_params(labelsize=20)

# Dibujamos la línea continua exactamente en beta2 = 0
cs = ax.contour(pres_vec, a_um, beta2_fs2, levels=[0], colors="black", linestyles="--", linewidths=1.5)
ax.clabel(cs, inline=true, fontsize=10, fmt=Dict(0 => "β₂ = 0"))

# Líneas horizontales opcionales de referencia para el radio (ej. a = 11 µm y 30 µm)
ax.axhline(11, color="#FBFF00", linestyle="-.", linewidth=4, label="a= 11 µm")

wt_nm = Int(round(wallthickness * 1e9))
ax.set_xlabel("Pressure (bar)", fontsize=20)
ax.set_ylabel("Core radius a (µm)", fontsize=20)
ax.set_title(L"Dispersion $\beta_2(P, a)$ at constant $t = %$wt_nm$ nm for %$gas", fontsize=17, fontweight="bold")
ax.tick_params(axis="both", labelsize=20)

ax.legend(fontsize=20, loc="upper left", framealpha=0.95)

plt.tight_layout()
savefig("mapa_2D_beta2(a,P) gas_$(gas) t=$wallthickness.png", dpi=300)
display(gcf())