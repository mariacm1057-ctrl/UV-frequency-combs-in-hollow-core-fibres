using Luna
import Luna: PhysData, Modes, Grid, Nonlinear, Raman, LinearOps, Fields, Stats, Output, Plotting, Tools
using PyPlot

function E_to_P0_gauss(E, τfw)
    τ0 = Tools.τfw_to_τ0(τfw, :gauss)
    P0 = E / (τ0 * sqrt(π))
    return P0
end

# --- 1. Parámetros del Láser (Pump UV) ---
λ = 257e-9            # 257 nm
f = PhysData.c / λ
ω = 2π * f
τfw = 190e-15 
energy = 150e-6

# La potencia de pico solo depende del láser, la calculamos una sola vez fuera
P0 = E_to_P0_gauss(energy, τfw) 

# --- 2. Parámetros de la Fibra y Gas ---
gas = :H2
a = 11e-6              # Radio del núcleo
wallthickness = 120e-9 # Grosor de las membranas

# --- 3. Configuración del Escaneo de Presión ---
# Creamos un rango de presiones: de 0.1 a 5.0 bar, con 100 puntos intermedios
pres_vec = range(0.1, 5.0, length=100)

# Pre-asignamos un vector de ceros del mismo tamaño para guardar las Lc calculadas
Lc_vec = zeros(length(pres_vec))

# --- 4. Bucle de Cálculo ---
for (i, P) in enumerate(pres_vec)
    # Calculamos las variables que dependen de la presión actual 'P'
    N0, n0, n2 = Tools.getN0n0n2(ω, gas; P=P, T=PhysData.roomtemp)
    m = Antiresonant.ZeisbergerMode(a, gas, P, wallthickness=wallthickness, loss=false)
    
    γ = Tools.getγ(ω, m, n2)
    β2 = Tools.getβ2(ω, m)
    
    # Parámetros del solitón para esta presión
    Ld = Tools.Ld(τfw, β2; shape=:gauss)
    N = Tools.getN(P0, τfw, γ, β2; shape=:gauss)
    
    # Guardamos el resultado en la posición correspondiente de nuestro vector
    Lc_vec[i] = Ld / (sqrt(2) * N)
end

# --- 5. Configuración del Gráfico (Plot) ---
figure(figsize=(8, 5)) # Tamaño de la ventana del gráfico

# Graficamos multiplicando Lc_vec por 100 para que el eje Y se muestre en centímetros (cm)
# ya que en metros daría valores decimales muy pequeños.
plot(pres_vec, Lc_vec .* 100, "r-", linewidth=2, label="Lc (Gauss)")

# Estética del gráfico
title("Longitud de Compresión óptima vs Presión de H₂", fontsize=12, fontweight="bold")
xlabel("Presión (bar)", fontsize=11)
ylabel("Longitud de compresión (cm)", fontsize=11)
grid(true, linestyle="--", alpha=0.7) # Añade una cuadrícula suave
legend()

# Guardar y mostrar
savefig("compresion_vs_presion.png", dpi=300)
display(gcf()) # Le dice a Julia: "Muestra la figura actual en el entorno donde estés"