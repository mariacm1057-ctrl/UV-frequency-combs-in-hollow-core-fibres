using Luna
import Luna: PhysData, Modes, Grid, Nonlinear, Raman, LinearOps, Fields, Stats, Output, Plotting, Tools
using PyPlot

function E_to_P0_gauss(E, τfw)
    τ0 = Tools.τfw_to_τ0(τfw, :gauss)
    P0 = E / (τ0 * sqrt(π))
    return P0
end

# --- 1. Parámetros del Láser (Pump UV) ---
λ = 260e-9            # 257 nm
f = PhysData.c / λ
ω = 2π * f
τfw = 190e-15 

# NUEVO: Definimos un vector con las diferentes energías que quieres comparar
# Por ejemplo: 50 µJ, 100 µJ, 150 µJ y 200 µJ
#energy_vec = [1e-6, 2e-6, 3e-6, 5e-6,7e-6, 10e-6]
energy_vec = [0.25e-6, 0.5e-6, 1e-6, 2e-6, 5e-6 ]


# --- 2. Parámetros de la Fibra y Gas ---
gas = :N2
a = 11e-6              # Radio del núcleo
wallthickness = 120e-9 # Grosor de las membranas

# --- 3. Configuración del Escaneo de Presión ---
pres_vec = range(0.01, 3, length=600)
#pres_vec = range(1, 10, length=200)


# --- 4. Inicialización del Gráfico ---
figure(figsize=(8, 5)) 

# Definimos estilos y marcadores para que se distingan perfectamente en B&W
linestyles = ["-", "--", "-.", ":", "-"]
markers = ["o", "s", "^", "d", "v"]

# --- 5. Bucle Anidado (Energías y Presiones) ---
for (idx, E) in enumerate(energy_vec)
    # Calculamos la P0 para la energía de esta iteración
    P0 = E_to_P0_gauss(E, τfw) 
    
    Lc_vec = zeros(length(pres_vec))
    
    for (i, P) in enumerate(pres_vec)
        N0, n0, n2 = Tools.getN0n0n2(ω, gas; P=P, T=PhysData.roomtemp)
        m = Antiresonant.ZeisbergerMode(a, gas, P, wallthickness=wallthickness, loss=false)
        
        γ = Tools.getγ(ω, m, n2)
        β2 = Tools.getβ2(ω, m)
        
        Ld = Tools.Ld(τfw, β2; shape=:gauss)
        N = Tools.getN(P0, τfw, γ, β2; shape=:gauss)
        
        Lc_vec[i] = Ld / (sqrt(2) * N)
    end
    
    E_uj = E * 1e6
    
    # Asignamos un estilo y un marcador distinto a cada curva según su índice
    ls = linestyles[mod1(idx, length(linestyles))]
    mk = markers[mod1(idx, length(markers))]
    
    plot(pres_vec, Lc_vec, 
         linewidth=2, 
         linestyle=ls, 
         marker=mk, 
         markevery=25, # Pone un marcador cada 25 puntos para no ensuciar la línea
         label="E = $(E_uj) μJ")
end
##
# --- 6. Estética Final del Gráfico ---
title("Compression length (N₂)", fontsize=17, fontweight="bold")
xlabel("Pressure (bar)", fontsize=20)
ylabel("Compression length (m)", fontsize=20)
grid(true, linestyle="--", alpha=0.7)
#ylim(0, 10)
#xlim(0,2)
legend(loc="best", fontsize=14)
tick_params(axis="both", labelsize=20)
tight_layout()
savefig("compresion_vs_presion_multi_energia_gas=$gas t=$(round(Int, wallthickness * 1e9)) nm.png", dpi=300)
display(gcf())