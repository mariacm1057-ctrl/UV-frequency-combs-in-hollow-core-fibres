using Luna
import Luna: PhysData, Modes, Grid, Nonlinear, Raman, LinearOps, Fields, Stats, Output, Plotting, Tools
using PyPlot

function E_to_P0_gauss(E, τfw)
    τ0 = Tools.τfw_to_τ0(τfw,:gauss)
    P0 = E / (τ0 * sqrt(π))

    P0
end

# --- Parámetros del Láser (Pump UV) ---
λ = 257e-9            # 257 nm
f = PhysData.c/λ
ω = 2π .* f
τfw = 190e-15 
energy = 5e-6

# --- Parámetros de la fibra ---
gas = :H2
pres = 1
a = 11e-6              # Radio del núcleo (13 um)
wallthickness = 120e-9 # Grosor de las membranas de la Kagomé (asumido)


N0, n0, n2 = Tools.getN0n0n2(ω, gas; P=pres, T=PhysData.roomtemp) #Get linear and nonlinear refractive index and gas number density
m = Antiresonant.ZeisbergerMode(a, gas, pres, wallthickness=wallthickness, loss=false)
γ = Tools.getγ(ω, m, n2) #Get nonlinear coefficient
β2 = Tools.getβ2(ω, m)
P0 = E_to_P0_gauss(energy, τfw) #peak power

Ld = Tools.Ld(τfw, β2; shape=:gauss) #dispersion length
Lnl = Tools.Lnl(P0, γ) #nonlinear length
N = Tools.getN(P0, τfw, γ, β2; shape=:gauss) #soliton order
Lc = Ld/(sqrt(2)*N) #compression lenght. defined in Luan thesis p.25
Fc = 4.6*N #compresion ratio. . defined in Luan thesis p.25
Qc = 3.7/N #quality factor. defined in Luan thesis p.25


#print(n2," ", γ, " ", β2, " ", Ld)
#print("P0 = ", P0)
print("Soliton order N= ",N, " Non-linear lenght Lnl= ", Lnl, " Dispersion lenght Ld= ", Ld, " Compression lenght Lc= ", Lc )

