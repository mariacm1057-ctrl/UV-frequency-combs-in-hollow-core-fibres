using Luna
import Luna: PhysData, Modes, Grid, Nonlinear, Raman, LinearOps, Fields, Stats, Output, Plotting, Tools
using PyPlot
using Printf # Necesario para formatear la salida en el .txt

function E_to_P0_gauss(E, τfw)
    τ0 = Tools.τfw_to_τ0(τfw, :gauss)
    P0 = E / (τ0 * sqrt(π))
    return P0
end

# --- 1. Parámetros del Láser (Pump UV) ---
λ = 260e-9            # 260 nm
f = PhysData.c / λ
ω = 2π * f
τfw = 190e-15 

energy_vec = [0.25e-6, 0.5e-6, 1e-6, 2e-6, 5e-6 ]

# --- 2. Parámetros de la Fibra y Gas ---
gas = :H2
a = 11e-6              # Radio del núcleo
wallthickness = 120e-9 # Grosor de las membranas

# --- 3. Configuración del Escaneo de Presión ---
pres_vec = range(0.01, 3, length=200)

# --- MATRIZ PARA GUARDAR LOS DATOS ---
# Columna 1: presiones | Columnas 2 a N: N_vec para cada energía
data_matrix = zeros(length(pres_vec), length(energy_vec) + 1)
data_matrix[:, 1] = pres_vec

# --- 4. Inicialización del Gráfico ---
figure(figsize=(8, 5)) 

linestyles = ["-", "--", "-.", ":", "-"]
markers = ["o", "s", "^", "d", "v"]

# --- 5. Bucle Anidado (Energías y Presiones) ---
for (idx, E) in enumerate(energy_vec)
    P0 = E_to_P0_gauss(E, τfw) 
    
    N_vec = zeros(length(pres_vec))
    
    for (i, P) in enumerate(pres_vec)
        N0, n0, n2 = Tools.getN0n0n2(ω, gas; P=P, T=PhysData.roomtemp)
        m = Antiresonant.ZeisbergerMode(a, gas, P, wallthickness=wallthickness, loss=false)
        
        γ = Tools.getγ(ω, m, n2)
        β2 = Tools.getβ2(ω, m)
        
        N_vec[i] = Tools.getN(P0, τfw, γ, β2; shape=:gauss)
    end
    
    # Guardamos los valores de N en su columna correspondiente de la matriz
    data_matrix[:, idx + 1] = N_vec
    
    E_uj = E * 1e6
    ls = linestyles[mod1(idx, length(linestyles))]
    mk = markers[mod1(idx, length(markers))]
    
    plot(pres_vec, N_vec, 
         linewidth=3, 
         linestyle=ls, 
         marker=mk, 
         markevery=20, 
         label="E = $(E_uj) μJ")
end

# --- NUEVO: GUARDAR LOS DATOS EN UN TXT ---
txt_filename = "datos_N_vs_presion_gas=$gas t=$(round(Int, wallthickness * 1e9)) nm.txt"
open(txt_filename, "w") do io
    # Creamos una cabecera limpia indicando qué es cada columna
    energies_header = join(["N_E=$(E*1e6)uJ" for E in energy_vec], "\t")
    println(io, "# Pressure(bar)\t$energies_header")
    
    # Escribimos los datos fila por fila con notación científica precisa
    for r in axes(data_matrix, 1)
        for c in axes(data_matrix, 2)
            @printf(io, "%.6E\t", data_matrix[r, c])
        end
        println(io)
    end
end
println("✔ Datos exportados correctamente a '$txt_filename'")

# --- 6. Estética Final del Gráfico ---
title("Soliton order (H₂)", fontsize=17, fontweight="bold")
xlabel("Pressure (bar)", fontsize=20)
ylabel("N", fontsize=20)

grid(true, linestyle="--", alpha=0.7)
tick_params(axis="both", labelsize=20)

legend(loc="best", fontsize=14)
tight_layout()

# Guardar y mostrar en el entorno
savefig("N_vs_presion_multi_energia_gas=$gas t=$(round(Int, wallthickness * 1e9)) nm.png", dpi=300)
display(gcf())