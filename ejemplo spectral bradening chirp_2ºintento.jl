using Luna
import Luna: Grid, Maths, Fields, PhysData, Luna
using FFTW                     # <--- Necesario para replicar el plan_rfft de setup
using PyPlot

#Pulse parameters
λ0 = 257e-9            # 257 nm
τfwhm = 190e-15        
energy = 1e-6          
flength = 0.1
GDD = 20000 * 1e-30    # 50,000 fs²

#Grid
grid = Grid.RealGrid(flength, λ0, (150e-9, 1000e-9), 2e-12)
t = grid.t

#Pulses field
no_chirp = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=energy) #pulso sin chirp
positive_chirp = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=energy, ϕ=[0.0, 0.0, GDD]) #pulso con chirp
negative_chirp = Fields.GaussField(λ0=λ0, τfwhm=τfwhm, energy=energy, ϕ=[0.0, 0.0, -GDD]) #pulso con chirp

#Pulse electric field in frequency domain 
x = Array{Float64}(undef, length(grid.t))
FT = FFTW.plan_rfft(x, 1) # Luna usa flags internos, pero por defecto funciona perfecto
Eω_no_chirp = Luna.doinput_sm(grid, no_chirp, FT)
Eω_positive_chirp = Luna.doinput_sm(grid, positive_chirp, FT)
Eω_negative_chirp = Luna.doinput_sm(grid, negative_chirp, FT)
#Pulse electric field in time domain
Et_no_chirp = FT \ Eω_no_chirp
Et_positive_chirp = FT \ Eω_positive_chirp
Et_negative_chirp = FT \ Eω_negative_chirp

##
#spectrogram plotting
Luna.Plotting.spectrogram(t, Et_no_chirp, :λ; 
    trange=(-1200e-15, 1200e-15),  
    N=300,                       
    fw=90e-15,                   
    log=true,
    dBmin=-30,
    λrange=(254e-9, 260e-9)
)
PyPlot.savefig("spectrogram_no_chirp.png")
ylabel("Wavelength (nm)", fontsize=18)
xlabel("Time (fs)", fontsize=18)
tick_params(axis="both", labelsize=18)
PyPlot.tight_layout()
PyPlot.savefig("spectrogram_no_chirp.png")
##
Luna.Plotting.spectrogram(t, Et_positive_chirp, :λ; 
    trange=(-1200e-15, 1200e-15),  
    N=300,                       
    fw=90e-15,                   
    log=true,
    dBmin=-30,
    λrange=(254e-9, 260e-9)
)
ylabel("Wavelength (nm)", fontsize=18)
xlabel("Time (fs)", fontsize=18)
tick_params(axis="both", labelsize=18)
PyPlot.tight_layout()
PyPlot.savefig("spectrogram_positive_chirp_GDD=$GDD.png")

Luna.Plotting.spectrogram(t, Et_negative_chirp, :λ; 
    trange=(-1200e-15, 1200e-15),  
    N=300,                       
    fw=90e-15,                   
    log=true,
    dBmin=-30,
    λrange=(254e-9, 260e-9)
)
ylabel("Wavelength (nm)", fontsize=18)
xlabel("Time (fs)", fontsize=18)
tick_params(axis="both", labelsize=18)
PyPlot.tight_layout()
PyPlot.savefig("spectrogram_negative_chirp__GDD=-$GDD.png")




println("¡Campos calculados emulando 'setup'. Espectrograma guardado!")