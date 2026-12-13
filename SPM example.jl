using Luna
import Luna: PhysData, Modes, Grid, Nonlinear, Raman, LinearOps, Fields, Stats, Output, Plotting
using PyPlot

# --- 1. Parámetros de la Fibra y el Gas ---
a = 11e-6              # Radio del núcleo 
flength = 0.05      # Longitud de la fibra 
wallthickness = 430e-9 # Grosor de las membranas 

# --- 2. Parámetros del Láser (Pump UV) ---
λ0 = 257e-9            # 257 nm
f0 = PhysData.c/λ0 
τfwhm = 190e-15        

#variables
gas = :H2              # Hidrógeno
pres = 10              # Presión en bares 
energy = 10e-6          # 2 uJ



# --- 3. Configuración del Grid Espectral ---
#grid = Grid.RealGrid(flength, λ0, (130e-9, 700e-9), 20e-12)
grid = Grid.RealGrid(flength, λ0, (240e-9, 280e-9), 20e-13) 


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



inputs = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=energy)

# --- 7. Setup y Ejecución ---
Eω, transform, FT = Luna.setup(grid, densityfun, responses, inputs, βfun!, aeff)
#espectrograma del pulso inicial
Plotting.spectrogram(grid, Eω, :f; 
    trange=(-30e-12, 30e-12), 
    fw=5e-12,                  
    N=400,                        
    λrange=(250e-9, 270e-9),  
    log=true)       
tight_layout()                              
PyPlot.savefig("spectrogram_inputd_P=$(pres)_E=$(energy*1e6).png")

# Añadimos ventanas en las estadísticas para monitorear el UV
statsfun = Stats.default(grid, Eω, m, linop, transform; gas=gas, windows=((200e-9, 800e-9),))
output = Output.MemoryOutput(0, grid.zmax, 101, statsfun)

Luna.run(Eω, grid, linop, transform, FT, output)

# --- 8. Visualización ---
Plotting.pygui(true) # Ponlo en false para que no se abran mil ventanas
Plotting.stats(output)
tight_layout()
PyPlot.savefig("stats_P=$(pres)_E=$(energy*1e6).png") 
PyPlot.clf() # Limpia la figura para el siguiente plot

##
# --- Plot 2D Propagación ---
PyPlot.rc("font", size=14)          # Tamaño general (leyendas, etc.)
Plotting.prop_2D(output, λrange=(240e-9, 280e-9), trange=(-10e-13, 10e-13))
#title("P = $pres bar, energy = $(energy*1e6) µJ")
PyPlot.savefig("prop2d.png") 
tight_layout()
PyPlot.clf() # Limpia la figura para el siguiente plot

##
# --- Plot 1D Tiempo ---
Plotting.time_1D(output, range(0,flength,length=4), trange=(-10e-13, 10e-13))
title("P = $pres bar, energy = $(energy*1e6) µJ")
PyPlot.savefig("time1d.png")
PyPlot.clf()

##
bp=(255e-9, 259e-9)
Plotting.energy(output; bandpass=bp)
title("Evolución de la energía del Pump. P = $pres bar, energy = $(energy*1e6) µJ")
tight_layout()
PyPlot.savefig("evolucion_pump.png")
#=
bp_as1= (230e-9, 234e-9)
Plotting.energy(output; bandpass=bp_as1)
title("Evolución de la energía del primer antistokes. P = $pres bar, energy = $(energy*1e6) µJ ")
PyPlot.savefig("evolucion_primer_antistokes.png")

bp_s1= (285e-9, 289e-9)
Plotting.energy(output; bandpass=bp_s1)
title("Evolución de la energía del primer Stokes. P = $pres bar, energy = $(energy*1e6) µJ")
PyPlot.savefig("evolucion_primer_stokes.png")
=#
##
# --- Plot 1D Espectro ---
#Plotting.spec_1D(output, range(0, flength, length=8), :f; λrange=(150e-9, 600e-9))
Plotting.spec_1D(output, 0.7, :f; λrange=(240e-9, 280e-9))
title("Espectro para P = $pres bar, energy = $(energy*1e6) µJ")
legend()
tight_layout()
PyPlot.savefig("spec1d.png")
PyPlot.clf()

##

#Espectrograma
Plotting.spectrogram(grid, Eω, :f; 
    trange=(-3e-12, 3e-12), 
    fw=5e-12,                  
    N=400,                        
    λrange=(240e-9, 280e-9),  
    log=true)
tight_layout()    
PyPlot.savefig("spectrogram_output.png")
PyPlot.clf() # Limpia la figura final
