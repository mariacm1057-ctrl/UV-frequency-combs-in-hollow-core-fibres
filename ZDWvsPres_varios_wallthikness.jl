using Luna
using Luna.PhysData
using Plots
using Printf

# --- 1. Parámetros ---
a = 11e-6 
gas = :H2 
mode_n = 1
mode_m = 1
presiones = range(0.001, 40, length=200) # Reducido un poco para ganar velocidad

# Lista de grosores de pared que quieres comparar (en metros)
wallthicknesses = [100e-9, 110e-9, 120e-9, 130e-9]

# --- 2. Inicialización del Gráfico ---
p = plot(xlabel="Presión [bar]", 
         ylabel="ZDW [nm]", 
         title="ZDW vs Presión para distintos grosores",
         legend=:outerright,
         lw=2)

# Añadimos la línea del láser una sola vez
hline!(p, [257], color=:red, linestyle=:dash, label="Láser (257 nm)")

# --- 3. Bucle Doble: Grosores y Presiones ---
for wt in wallthicknesses
    pres_con_zdw = Float64[]
    zdw_valores = Float64[]

    for pres in presiones
        m = Antiresonant.ZeisbergerMode(a, gas, pres, n=mode_n, m=mode_m, wallthickness=wt)
        z = Modes.zdw(m, λmin=150e-9, λmax=1200e-9)
        
        if !ismissing(z)
            push!(pres_con_zdw, pres)
            push!(zdw_valores, z * 1e9)
        end
    end

    # Añadimos la curva de este grosor al gráfico
    # Usamos @sprintf para que la leyenda quede limpia (ej: 140 nm)
    label_wt = @sprintf("%.0f nm", wt * 1e9)
    plot!(p, pres_con_zdw, zdw_valores, label=label_wt, lw=2)
end

# --- 4. Visualización y Guardado ---
display(p)
savefig(p, "Comparativa_ZDW_Wallthickness.png")

