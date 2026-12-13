using Luna
using Luna.Capillary
using Luna.Modes
using Luna.PhysData: c, wlfreq
using Plots
using Luna.Tools

λ_objetivo = 257e-9 
a = 11e-6              # Radio del núcleo (13 um)
gas = :H2              
presion_optima = Tools.pressureZDW(a, gas, λ_objetivo; Pmax=35)

println("La presión necesaria para ZDW a 257nm es: ", presion_optima, " bar")