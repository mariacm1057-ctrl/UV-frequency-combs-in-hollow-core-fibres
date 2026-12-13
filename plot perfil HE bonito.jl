using Luna
import Luna: Capillary
using PyPlot # <-- Esto ya carga Matplotlib de Python automáticamente usando sintaxis de Julia

# 1. Configuración del modo
a = 11e-6              
gas = :H2              
pres = 0.001             

n_mode = 0
m_mode = 1

m = Capillary.MarcatiliMode(a, gas, pres, kind=:TM, m=m_mode, n=n_mode)

# 2. Crear una rejilla 2D (x, y)
puntos = 200
x = range(-1.2a, 1.2a, length=puntos)
y = range(-1.2a, 1.2a, length=puntos)

# Creamos matrices para cada componente y para la intensidad total
Ex = zeros(length(x), length(y))
Ey = zeros(length(x), length(y))
E_intensity = zeros(length(x), length(y))

for i in eachindex(x)
    for j in eachindex(y)
        r_polar = sqrt(x[i]^2 + y[j]^2)
        θ_polar = atan(y[j], x[i])
        
        # Evaluamos el campo usando el formato vector [r, θ] que pide Luna
        E = Capillary.field(m, [r_polar, θ_polar])
        
        Ex[i, j] = E[1]
        Ey[i, j] = E[2]
        
        E_intensity[i, j] = abs2(E[1]) + abs2(E[2]) 
    end
end

# Normalizamos la intensidad
E_intensity ./= maximum(E_intensity)

# === 3. PLOTEO CON GEOMETRÍA DE LA FIBRA (CLADDING Y CORE) ===

clf() # Limpiamos el lienzo de ejecuciones anteriores

ax = gca() # Obtenemos el eje actual para poder añadir las figuras geométricas

# Convertimos los radios a micrómetros (µm) para que coincidan con la escala de los ejes
r_core = a * 1e6
r_cladding_ext = 1.2 * a * 1e6  # Radio exterior arbitrario (un 20% más grande que el core)

# 1. CAPA INFERIOR: El revestimiento (Cladding) externo
# Usamos facecolor con tu código Hexadecimal #FFFF9D
cladding_patch = PyPlot.matplotlib.patches.Circle((0, 0), r_cladding_ext, facecolor="#FFFF9D", zorder=0)

# 2. CAPA INTERMEDIA: El núcleo (Core) con fondo #99D3BD
# Al ponerse encima, el cladding parece un círculo hueco (un anillo)
core_patch = PyPlot.matplotlib.patches.Circle((0, 0), r_core, facecolor="#99D3BD", zorder=1)

# Añadimos los parches al gráfico
ax.add_patch(cladding_patch)
ax.add_patch(core_patch)


# 3. PROCESAMIENTO DE VECTORES (Igual que antes)
max_vector = max(maximum(abs.(Ex)), maximum(abs.(Ey)))
Ex_norm = Ex ./ max_vector
Ey_norm = Ey ./ max_vector

step = 15  
x_sub = x[1:step:end] .* 1e6
y_sub = y[1:step:end] .* 1e6
Ex_sub = Ex_norm[1:step:end, 1:step:end]'
Ey_sub = Ey_norm[1:step:end, 1:step:end]'


# 4. CAPA SUPERIOR: Flechas del campo eléctrico
# Forzamos zorder=2 para asegurarnos de que se pinten por encima de los fondos de color
quiver(x_sub, y_sub, Ex_sub, Ey_sub, 
       color="blue",      
       scale=15,           
       pivot="middle",
       zorder=2)     

# Configuraciones estéticas de la ventana
title("Estructura de la Fibra y Perfil Vectorial del Modo HE ($(n_mode),$(m_mode))")
xlabel("Posición X (µm)")
ylabel("Posición Y (µm)")
axis("equal")

# Ajustamos los límites de la gráfica para que encuadren perfectamente el cladding exterior
xlim(-1.2*r_cladding_ext, 1.2*r_cladding_ext)
ylim(-1.2*r_cladding_ext, 1.2*r_cladding_ext)

# Una rejilla sutil semi-transparente de fondo
grid(false) 

tight_layout()
PyPlot.savefig("perfil_TM_n=$(n_mode)_m=$(m_mode).png")
PyPlot.show()