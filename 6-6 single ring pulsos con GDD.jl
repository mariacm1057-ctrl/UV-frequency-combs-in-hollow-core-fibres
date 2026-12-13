using Luna
import Luna: PhysData, Modes, Grid, Nonlinear, Raman, LinearOps, Fields, Stats, Output, Plotting, Processing
using PyPlot
using DelimitedFiles

# --- 1. Parámetros de la Fibra y el Gas ---
a = 11e-6              # Radio del núcleo 
flength = 0.6     # Longitud de la fibra 
wallthickness = 430e-9 # Grosor de las membranas 

# --- 2. Parámetros del Láser (Pump UV) ---
λ0 = 257e-9            # 257 nm
f0 = PhysData.c/λ0
τfwhm = 190e-15        

#variables
gas = :H2              # Hidrógeno
pres = 1              # Presión en bares 
energy = 70e-6          # 2 uJ
GDD = -300000* 1e-30




# --- 3. Configuración del Grid Espectral ---
#grid = Grid.RealGrid(flength, λ0, (130e-9, 700e-9), 20e-12)
grid = Grid.RealGrid(flength, λ0, (150e-9, 600e-9), 12e-12) 


# --- 4. Definición del Modo de la Fibra (Kagomé/Antirresonante) ---
#=para apagar las PÉRDIDAS: `loss` (optional, defaults to `true`) can be either a `Bool` (to switch on/off loss
completely) or a `Real` (to up/down-scale the loss given by the model). =#
m = Antiresonant.ZeisbergerMode(a, gas, pres, wallthickness=wallthickness, loss=false)

# El área efectiva debe ser una función de z
aeff = z -> Modes.Aeff(m, z=z)

# Función de densidad del gas (constante en toda la fibra)
densityfun = z -> PhysData.density(gas, pres)

# --- 5. Respuestas No Lineales (Kerr + Raman) ---
responses = (
    Nonlinear.Kerr_field(PhysData.γ3_gas(gas)),
    Nonlinear.RamanPolarField(grid.to, Raman.raman_response(grid.to, gas))
)


# --- 6. Operador Lineal y Campos de Entrada ---
linop, βfun!, frame_vel, αfun = LinearOps.make_const_linop(grid, m, λ0)



inputs = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=energy, ϕ=[0.0, 0.0, GDD])

# --- 7. Setup y Ejecución ---
Eω, transform, FT = Luna.setup(grid, densityfun, responses, inputs, βfun!, aeff)
#espectrograma del pulso inicial
Plotting.spectrogram(grid, Eω, :f; 
    trange=(-30e-12, 30e-12), 
    fw=5e-12,                  
    N=400,                        
    λrange=(250e-9, 270e-9),  
    log=true)                                     
PyPlot.savefig("spectrogram_inputd_P=$(pres)_E=$(energy*1e6)_dispersion=$(round(GDD * 1e30, digits=0)).png")

# Añadimos ventanas en las estadísticas para monitorear el UV
statsfun = Stats.default(grid, Eω, m, linop, transform; gas=gas, windows=((200e-9, 800e-9),))
output = Output.MemoryOutput(0, grid.zmax, 101, statsfun)

Luna.run(Eω, grid, linop, transform, FT, output)

# --- 8. Visualización ---
Plotting.pygui(true) # Ponlo en false para que no se abran mil ventanas
Plotting.stats(output)
PyPlot.savefig("stats_P=$(pres)_E=$(energy*1e6)_dispersion=$(round(GDD * 1e30, digits=0)).png") 
PyPlot.clf() # Limpia la figura para el siguiente plot

##
# --- Plot 2D Propagación ---
Plotting.prop_2D(output, λrange=(150e-9, 600e-9), trange=(-10e-12, 10e-12))
title("P = $pres bar, energy = $(energy*1e6) µJ")
PyPlot.savefig("prop2d.png") 
PyPlot.clf() # Limpia la figura para el siguiente plot

#=
# --- Plot 1D Tiempo ---
#Plotting.time_1D(output, range(0.75,0.8,length=3), trange=(-5000e-15, 5000e-15))
Plotting.time_1D(output, [0.85,0], trange=(2000e-15, 2050e-15))
#Plotting.time_1D(output, [0.85], trange=(-1000e-15, 1e-15))
PyPlot.xticks(2005:8:2050)
#PyPlot.xticks(4:8:100)
title("P = $pres bar, energy = $(energy*1e6) µJ")
PyPlot.tight_layout()
PyPlot.savefig("time1d.svg")
PyPlot.savefig("time1d.png")
PyPlot.clf()
=#

#=
bp=(252e-9, 262e-9)
Plotting.energy(output; bandpass=bp)
title("Evolución de la energía del Pump. P = $pres bar, energy = $(energy*1e6) µJ")
PyPlot.savefig("evolucion_pump.png")
PyPlot.clf()

bp_as1= (227.2e-9, 237.2e-9)
Plotting.energy(output; bandpass=bp_as1)
title("Evolución de la energía del primer antistokes. P = $pres bar, energy = $(energy*1e6) µJ_dispersion=$(round(GDD * 1e30, digits=0)) ")
PyPlot.savefig("evolucion_primer_antistokes.png")
PyPlot.clf()

bp_s1= (282.7e-9, 292.7e-9)
Plotting.energy(output; bandpass=bp_s1)
title("Evolución de la energía del primer Stokes. P = $pres bar, energy = $(energy*1e6) µJ_dispersion=$(round(GDD * 1e30, digits=0)) ")
PyPlot.savefig("evolucion_primer_stokes.png")
PyPlot.clf()
=#

#=txt de evolución de energía para las bandas (anti-)Stokes
bp_s2 = (321.7e-9, 331.7e-9)
bp_s3 = (373e-9, 383e-9)
bp_s4 = (443.4e-9, 453.4e-9)
bp_s5 = (546e-9, 556e-9)
bp_as2 = (206.8e-9, 216.8e-9)
bp_as3 = (189.7e-9, 199.7e-9)
bp_as4 = (175e-9, 185e-9)
bp_as5 = (162.6e-9, 172.6e-9)
bp_as6 = (151.7e-9, 161.7e-9)

e_pump = Processing.energy(output; bandpass=bp)
e_1Stokes = Processing.energy(output; bandpass=bp_s1)
e_2Stokes = Processing.energy(output; bandpass=bp_s2)
e_3Stokes = Processing.energy(output; bandpass=bp_s3)
e_4Stokes = Processing.energy(output; bandpass=bp_s4)
e_5Stokes = Processing.energy(output; bandpass=bp_s5)
e_1antiStokes = Processing.energy(output; bandpass=bp_as1)
e_2antiStokes = Processing.energy(output; bandpass=bp_as2)
e_3antiStokes = Processing.energy(output; bandpass=bp_as3)
e_4antiStokes = Processing.energy(output; bandpass=bp_as4)
e_5antiStokes = Processing.energy(output; bandpass=bp_as5)
e_6antiStokes = Processing.energy(output; bandpass=bp_as6)
z = output["z"]

energia_pump = hcat(z, e_pump)
energia_1Stokes = hcat(z, e_1Stokes)
energia_2Stokes = hcat(z, e_2Stokes)
energia_3Stokes = hcat(z, e_3Stokes)
energia_4Stokes = hcat(z, e_4Stokes)
energia_5Stokes = hcat(z, e_5Stokes)
energia_1antiStokes = hcat(z, e_1antiStokes)
energia_2antiStokes = hcat(z, e_2antiStokes)
energia_3antiStokes = hcat(z, e_3antiStokes)
energia_4antiStokes = hcat(z, e_4antiStokes)
energia_5antiStokes = hcat(z, e_5antiStokes)
energia_6antiStokes = hcat(z, e_6antiStokes)

writedlm("energia_pump.txt", energia_pump, '\t')
writedlm("energia_1Stokes.txt", energia_1Stokes, '\t')
writedlm("energia_2Stokes.txt", energia_2Stokes, '\t')
writedlm("energia_3Stokes.txt", energia_3Stokes, '\t')
writedlm("energia_4Stokes.txt", energia_4Stokes, '\t')
writedlm("energia_5Stokes.txt", energia_5Stokes, '\t')
writedlm("energia_1antiStokes.txt", energia_1antiStokes, '\t')
writedlm("energia_2antiStokes.txt", energia_2antiStokes, '\t')
writedlm("energia_3antiStokes.txt", energia_3antiStokes, '\t')
writedlm("energia_4antiStokes.txt", energia_4antiStokes, '\t')
writedlm("energia_5antiStokes.txt", energia_5antiStokes, '\t')
writedlm("energia_6antiStokes.txt", energia_6antiStokes, '\t')
=#


#=
# --- Plot 1D Espectro ---
s1 = 1.042e15
s2 = 9.18e14
s3 = 7.93e14
as1 = 1.29e15
as2 = 1.41e15
as3 = 1.54e15
#Plotting.spec_1D(output, range(0, flength, length=8), :f; λrange=(150e-9, 600e-9))
PyPlot.rc("font", size=14) 
#Plotting.spec_1D(output, flength, :f; λrange=(150e-9, 600e-9))
Plotting.spec_1D(output, [1,0.9,0.85,0.75], :f; λrange=(150e-9, 600e-9))
axvline(f0*1e-15, color="red", linestyle="--", linewidth=0.75, label="Pump (257 nm)")
axvline(s1*1e-15, color="blue", linestyle="--", linewidth=0.75, label="S1 (287 nm)")
axvline(s2*1e-15, color="purple", linestyle="--", linewidth=0.75, label="S2 (326 nm)")
axvline(s3*1e-15, color="purple", linestyle="--", linewidth=0.75, label="S3 (378 nm)")
axvline(as1*1e-15, color="yellow", linestyle="--", linewidth=0.75, label="AS1 (232 nm)")
axvline(as2*1e-15, color="orange", linestyle="--", linewidth=0.75, label="AS2 (211 nm)")
axvline(as3*1e-15, color="pink", linestyle="--", linewidth=0.75, label="AS3 (194 nm)")
#title("Espectro para P = $pres bar, energy = $(energy*1e6) µJ")
#legend(bbox_to_anchor=(1.05, 1), loc="upper left", fontsize=10)
legend(loc="upper right", fontsize=10)
PyPlot.tight_layout()
PyPlot.savefig("spec1d.png")
PyPlot.clf()
=#



#=
#txt del espectro a una z determinada
function guardar_espectro_txt(filename, output, zslice; specaxis=:λ, λrange=(150e-9, 1200e-9), resolution=nothing)
    if specaxis == :λ
        specx, Iω, zactual = Processing.getIω(output, specaxis, zslice, specrange=λrange, resolution=resolution)
    else
        specx, Iω, zactual = Processing.getIω(output, specaxis, zslice, resolution=resolution)
    end
    # 2. Aplicamos el factor de escala que usa Luna para las unidades del eje X (por ejemplo, pasa de metros a nanómetros si specaxis es :λ)
    _, _, specxfac = Plotting.getspeclims(λrange, specaxis)
    specx_scaled = specx .* specxfac
    
    # 3. Si la simulación es multimodo y devuelve varias columnas, sumamos los modos 
    # para obtener la energía espectral total (igual que hace el plot por defecto)
    if ndims(Iω) > 1 && size(Iω, 2) > 1
        Iω_data = dropdims(sum(Iω, dims=2), dims=2)
    else
        Iω_data = Iω
    end
    
    # 4. Aseguramos que Iω_data sea un vector unidimensional para el hcat
    # (getIω a veces devuelve una matriz columna si zslice tiene un único elemento)
    Iω_vector = vec(Iω_data)
    
    # 5. Concatenamos el eje X (longitud de onda o frecuencia) con el eje Y (densidad de energía)
    datos_espectro = hcat(specx_scaled, Iω_vector)
    
    # 6. Guardamos en el archivo .txt separado por tabuladores
    writedlm(filename, datos_espectro, '\t')
    
end

z=1
guardar_espectro_txt("espectro_frecuencias_z=1 m_H2.txt", output, z; specaxis=:f)
=#


#=
#Espectrograma
Plotting.spectrogram(grid, Eω, :f; 
    trange=(-3e-12, 3e-12), 
    fw=5e-12,                  
    N=400,                        
    λrange=(250e-9, 270e-9),  
    log=true)    
PyPlot.savefig("spectrogram_output.png")
PyPlot.clf() # Limpia la figura final
=#
