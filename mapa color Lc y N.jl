using Luna
import Luna: PhysData, Modes, Grid, LinearOps, Fields, Tools
using PyPlot

# Función auxiliar para potencia de pico Gaussiana
function E_to_P0_gauss(E, τfw)
    τ0 = Tools.τfw_to_τ0(τfw, :gauss)
    return E / (τ0 * sqrt(π))
end

# ------------------------------------------------------------------------------
# --- 1. Parámetros del Láser, Gas y Fibra ---
# ------------------------------------------------------------------------------
λ = 260e-9              # 260 nm (Pump UV)
f = PhysData.c / λ
ω = 2π * f
τfw = 190e-15           # Duración del pulso
energy = 0.5e-6           # Energía (2 µJ)
P0 = E_to_P0_gauss(energy, τfw)

gas = :H2
a = 11e-6               # Radio del núcleo constante

# ------------------------------------------------------------------------------
# --- 2. Vectores para el Escaneo 2D (Presión vs Wallthickness) ---
# ------------------------------------------------------------------------------
pres_vec = range(0.01, 3.0, length=400)               # Presión en bar
wallthickness_vec = range(100e-9, 600e-9, length=200) # Espesor en metros (100 - 600 nm)

# Preasignación de matrices 2D [filas: espesor, columnas: presión]
N_map = zeros(length(wallthickness_vec), length(pres_vec))
Lc_map = zeros(length(wallthickness_vec), length(pres_vec))
beta2_map = zeros(length(wallthickness_vec), length(pres_vec))

# ------------------------------------------------------------------------------
# --- 3. Bucle de Cálculo Bidimensional ---
# ------------------------------------------------------------------------------
for (j, P) in enumerate(pres_vec)
    N0, n0, n2 = Tools.getN0n0n2(ω, gas; P=P, T=PhysData.roomtemp)
    
    for (i, wt) in enumerate(wallthickness_vec)
        m = Antiresonant.ZeisbergerMode(a, gas, P, wallthickness=wt, loss=false)
        
        γ = Tools.getγ(ω, m, n2)
        β2 = Tools.getβ2(ω, m)
        beta2_map[i, j] = β2
        
        # El régimen de solitones requiere dispersión anómala (β2 < 0)
        if β2 < 0
            N_val = Tools.getN(P0, τfw, γ, β2; shape=:gauss)
            if N_val >= 1.0
                Ld = Tools.Ld(τfw, β2; shape=:gauss)
                N_map[i, j] = N_val
                Lc_map[i, j] = Ld / (sqrt(2) * N_val)
            else
                N_map[i, j] = NaN
                Lc_map[i, j] = NaN
            end
        else
            N_map[i, j] = NaN
            Lc_map[i, j] = NaN
        end
    end
end

## ------------------------------------------------------------------------------
# --- 4. Colormap Personalizado ---
# ------------------------------------------------------------------------------
colors_mod = PyPlot.matplotlib.colors

# Definición del cmap personalizado (Verde -> Amarillo -> Naranja -> Rojo)
cmap_custom = colors_mod.LinearSegmentedColormap.from_list(
    "custom_soliton", 
    ["#FF0548", "#05E6FF", "#61FF05", "#FFFFFF"]
)

# Color para los valores no definidos/anómalos (NaN / Dispersión normal)
cmap_custom.set_bad(color="white")

## ------------------------------------------------------------------------------
# --- 5. Generación del Gráfico (2 Panel: Lc y N) ---
# ------------------------------------------------------------------------------
# --- Ajuste de límites estéticos ---
# Limitamos los máximos visuales para ver la variación real en las zonas operativas
N_max_vis = 30.0      # Valores de N por encima de 50 se saturarán al color rojo
Lc_max_vis = 20      # Compression length máxima de 5 metros

# Creamos copias saturadas para la representación visual
N_map_vis = min.(N_map, N_max_vis)
Lc_map_vis = min.(Lc_map, Lc_max_vis)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

wt_nm = wallthickness_vec .* 1e9

# --- PANEL 1: Compression Length (Lc) ---
# Usamos vmin y vmax para fijar la escala de color
im1 = ax1.pcolormesh(pres_vec, wt_nm, Lc_map_vis, shading="auto", 
                     cmap=cmap_custom, vmin=0, vmax=Lc_max_vis)
cb1 = plt.colorbar(im1, ax=ax1)
cb1.set_label(L"Compression length $L_c$ (m)", fontsize=16)
cb1.ax.tick_params(labelsize=16)

# ZDW line
ax1.contour(pres_vec, wt_nm, beta2_map, levels=[0], colors="black", linestyles="--", linewidths=1.2)

# 📌 LÍNEAS HORIZONTALES (Panel 1)
ax1.axhline(120, color="#DFE314", linestyle="--", linewidth=3, label="t = 120 nm")
ax1.axhline(430, color="#DFE314", linestyle="-.", linewidth=3, label="t = 430 nm")
t_test = 140
#ax1.axhline(t_test, color="#FBFF00", linestyle="-.", linewidth=3, label="t = $t_test nm")


ax1.set_xlabel("Pressure (bar)", fontsize=16)
ax1.set_ylabel("Wall thickness (nm)", fontsize=16)
#ax1.set_title("Compression Length", fontsize=15)
ax1.tick_params(axis="both", labelsize=16)

# --- PANEL 2: Soliton Order (N) ---
im2 = ax2.pcolormesh(pres_vec, wt_nm, N_map_vis, shading="auto", 
                     cmap=cmap_custom, vmin=1, vmax=N_max_vis)
cb2 = plt.colorbar(im2, ax=ax2)
cb2.set_label(L"Soliton order $N$", fontsize=16)
cb2.ax.tick_params(labelsize=16)

# ZDW line
ax2.contour(pres_vec, wt_nm, beta2_map, levels=[0], colors="black", linestyles="--", linewidths=1.2)

# 📌 LÍNEAS HORIZONTALES (Panel 2)
ax2.axhline(120, color="#DFE314", linestyle="--", linewidth=3, label="t = 120 nm")
ax2.axhline(430, color="#DFE314", linestyle="-.", linewidth=3, label="t = 430 nm")
t_test = 140
#ax2.axhline(t_test, color="#FBFF00", linestyle="-.", linewidth=3, label="t = $t_test nm")

ax2.set_xlabel("Pressure (bar)", fontsize=16)
ax2.set_ylabel("Wall thickness (nm)", fontsize=16)
#ax2.set_title("Soliton Order", fontsize=16, fontweight="bold")
ax2.tick_params(axis="both", labelsize=16)

plt.legend(fontsize=16)
plt.suptitle(L"Compression length and soliton order at constant $a = %$(a*1e6)$ µm for %$gas", fontsize=15, fontweight="bold")
plt.tight_layout()

savefig("mapa_2D_wallthickness_vs_presion_corregido gas $gas.png", dpi=300)
display(gcf())