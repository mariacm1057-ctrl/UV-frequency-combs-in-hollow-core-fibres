using Luna.Capillary
using Luna.Modes
using Luna.PhysData: c, wlfreq
using Plots
using Plots.Measures # Para el manejo correcto de márgenes
using LaTeXStrings
import Luna: Antiresonant

# --- 1. Parámetros ---
a = 11e-6 
gas = :H2 
wallthickness = 120e-9
presiones = [0.05, 1, 10, 30] 
λ = range(150e-9, 800e-9, length=500)
f = c ./ λ
ω = 2π .* f

# --- 2. Configuración del Gráfico ---
p = Plots.plot(
    title = L"Dispersion vs Wavelength at $a = %$(Int(round(a*1e6)))$ µm, $t = %$(Int(round(wallthickness*1e9)))$ nm for %$gas", 
    fontsize = 16, 
    fontweight = "bold",
    titlefontsize = 16,
    xlabel = "Wavelength (nm)", 
    ylabel = L"$\beta_2$ (fs$^2$/cm)",   
    legend = :topright,
    legendfontsize = 14, 
    ylims  = (-1e2, 1e2), 
    xlims  = (150, 450),
    grid   = false, 
    size   = (800, 500),
    guidefontsize = 16,     
    tickfontsize  = 16,
    margin = 5Plots.mm
)

# Añade la línea horizontal en y=0
Plots.hline!(p, [0], color=:black, linestyle=:dash, label="", lw=1)

vline!(p, [260], 
       color=:red, 
       linestyle=:dash, 
       lw=4, 
       label="260 nm")

# Definimos estilos y marcadores para diferenciar en blanco y negro
markers = [:circle, :square, :utriangle, :diamond]
linestyles = [:solid, :dash, :dot, :dashdot]

for (i, pres) in enumerate(presiones)
    # Modelo para esta presión
    m = Antiresonant.ZeisbergerMode(a, wallthickness=wallthickness, gas, pres, loss=false)
    
    # Cálculo de beta 2
    β2 = dispersion.(m, 2, ω) # se obtiene en unidades de s^2/m_vacio.
    β2 = β2 .* 1e30 ./ 1e2    # para pasar a fs^2/cm
    
    # Seleccionamos estilo y marcador para esta curva
    mk = markers[mod1(i, length(markers))]
    ls = linestyles[mod1(i, length(linestyles))]
    
    # Graficamos con estilo, marcador y espaciado (markerevery=40)
    Plots.plot!(p, λ .* 1e9, β2, 
                label="$pres bar", 
                lw=3, 
                linestyle=ls, 
                marker=mk, 
                markerevery=40) # Dibuja un marcador cada 40 puntos
end

# --- 3. Mostrar y Guardar ---
display(p)
Plots.savefig(p, "beta2 vs lambda a=$a t=$wallthickness gas=$gas.png")