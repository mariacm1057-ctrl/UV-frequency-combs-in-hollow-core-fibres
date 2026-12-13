#=
Luna contiene una función pressureZDW para calcular la presión que necesitas para que 
el ZDW se encuentre sobre una longitud de onda dada. Sin embargo, esta función utiliza 
el modelo de Marcatilli, por lo que no sirve para una fibra como la Kagomé. 
En este código recreamos la misma función pero usando el modelo de Zeisberger
=#

using Roots # Necesaria para find_zero
using Luna.PhysData: c

function pressureZDW_Antiresonant(a, gas, λzd; Pmax=100, wallthickness=120e-9)
    ωzd = 2π * c / λzd

    try
        # Buscamos la presión P entre 0 y Pmax
        find_zero((1e-6, Pmax)) do P
            # Usamos el modelo de tu fibra Kagomé
            m = Antiresonant.ZeisbergerMode(a, gas, P; wallthickness=wallthickness)
            # Queremos que la dispersión de segundo orden sea 0
            Modes.dispersion(m, 2, ωzd)
        end
    catch
        return missing
    end
end

# Ejecución para tu caso:
λ_objetivo = 515e-9
p_ideal = pressureZDW_Antiresonant(11e-6, :H2, λ_objetivo)

println("Para tener el ZDW en $λ_objetivo nm, la presión debe ser: $p_ideal bar")