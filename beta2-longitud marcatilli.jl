using Luna
using Luna.Capillary
using Luna.Modes
using Luna.PhysData: c, wlfreq
using Plots
using LaTeXStrings

# --- 1. Parámetros ---
a = 11e-6 
gas = :H2 

#=
f = range(400e12, 1400e12, length=500)
ω = 2π .* f
λ = c ./ f
=#

λ = range(150e-9, 800e-9, length=500)
f = c ./ λ
ω = 2π .* f


# --- 2. Configuración del Bucle ---
presiones = [0, 1.0, 5.0, 8.0, 10.0] 

# Inicializamos el plot
p = plot(xlabel="Wavelength (nm)", ylabel=L"$\beta_2$ (fs$^2$/cm)",  
         legend=:topright, ylims  = (-10, 10), xlims = (150, 800),grid=false, size = (800, 500) )

# Añade la línea horizontal en y=0
hline!(p, [0], color=:black, linestyle=:dash, label="", lw=1)
     
for (i, pres) in enumerate(presiones)
    # Modelo para esta presión
    m = Capillary.MarcatiliMode(a, gas, pres, loss=false)
    
    # Cálculo de beta 2
    β2 = dispersion.(m, 2, ω) #se obtiene en unidades de s^2/m_vacio.
    β2= β2 .* 1e30 ./ 1e2 #para pasar a fs^2/cm
    
    # 1. Graficamos la línea de dispersión. 
    # Al no poner color, Julia asigna el i-ésimo color de la paleta.
    #plot!(p, β_vals/1000, f .* 1e-12, label="P = $pres bar", lw=1.5)
    plot!(p, λ .* 1e9 , β2, label="P = $pres bar", lw=1.5)

    # Obtenemos el color que se acaba de usar para que el punto coincida
    current_color = palette(:default)[i]

end

ylabel("Wavelength (nm)", fontsize=18)
xlabel("Time (fs)", fontsize=18)
tick_params(axis="both", labelsize=18)

display(p)

savefig(p, "grafico_beta2_Marcatili.png")  # Formato imagen estándar




