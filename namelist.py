from math import pi
import numpy as np

def my_filter_random_select(particles) :
    ntot = particles.id.size              # total number of particles
    prob = 0.001                          # 0.1% probability for chosen particles

    mask1 = (particles.id==0)
    mask2 = mask1*(np.random.rand(ntot)<prob)
    particles.id += (72057594037927936*mask1).astype('uint64')

    return (mask2)+(particles.id>72057594037927936)

### Choice 1: Physical Inputs in normalized units ########################

# laser wavelength and period
#l0           = 2*pi    # laser wavelength in normalized units
#t0           = 2*pi    # optical cycle duration in normalized units
# Grid size and total simulated time
#Lx           = 6.*l0
#Ly           = 10.*l0
#Tsim         = 10.*t0  # duration of the simulation

# ### Choice 2: Physical Inputs in normalized units, converted from SI units #######

from scipy.constants import c, epsilon_0, e, m_e # constants in SI units
w_r = 1.770349e+15
# # Normalization quantities
L_r          = 2*pi*c/w_r     # reference length is the wavelength
T_r          = L_r / c             # reference time
omega_r      = w_r         # reference angular frequency
# # Laser wavelength and period in normalized units
l0           = 1
t0           = 1

#vti = 1.027274e+06/c
vte = 3.248526e+07/c

####################  Simulated domain and time interval #######################
# Spatial and temporal resolution
# resx         = 100.                     # nb of cells in one laser wavelength
# rest         = 150.                     # nb of timesteps in one optical cycle 
# Mesh and integration timestep
dx           = l0/4 
dy           = l0/4
dt           =  1/(np.sqrt(1/(dx**2)+1/(dy**2))) * 0.45

Nx = 256
Ny = 256
Nt = 20000

# # Grid size and total simulated time in normalized units
Lx           = Nx * dx
Ly           = Ny * dy
Tsim         = Nt * dt   # duration of the simulation

Main(
    geometry = "2Dcartesian",
    
    interpolation_order = 2 ,
    
    cell_length = [dx,dy],  # normalized units
    grid_length  = [Lx,Ly], # normalized units
    
    number_of_patches = [ 32, 32 ],
    
    timestep = dt,          # normalized units
    simulation_time = Tsim, # normalized units
     
    EM_boundary_conditions = [
        ['silver-muller'],
        ['silver-muller'],
    ],
)


# laser parameters 
laser_a0    =  2.130052e-1    # normalized laser peak field
laser_waist = 7.23     # laser waist
# eps0        = scipy.constants.epsilon_0 # Vacuum permittivity, F/m
# e           = scipy.constants.e         # Elementary charge, C
# me          = scipy.constants.m_e       # Electron mass, kg
# E_r         = me*omega_r*c/e            # Reference electric field, V/m

LaserGaussian2D(
   box_side        = "xmin",
   omega           = 1.,              # normalized units
   a0              = laser_a0,        # normalized units
   focus           = [Lx/2, Ly/2.], # normalized units
   waist           = laser_waist,     # normalized units
   ellipticity     = 0.,              # circular polarization
   time_envelope   = tgaussian(fwhm=21244190.820, center=0.5*Tsim) #fwhm paper 21244190.820
   #time_envelope   = ttrapezoidal(slope1=t0),
)



# plasma parameters
# N_r          = eps0*omega0**2*me/e**2 # Reference density, m-3
n0             = 4.06e-8        # initial plasma density, normalized units
vacuum_length  = l0          # distance between Xmin and the plasma, normalized units
plateau_length = 0.44*l0     # length of plateau of plasma density profile, normalized units

Species(
    name = 'ion',
    position_initialization = 'regular',
    momentum_initialization = 'cold',
    particles_per_cell = int(14**2),
    mass = 1836., # normalized units
    charge = 1.,  # normalized units
    number_density = 4.06e-9,
    mean_velocity = [0.0, 0.0, 0.0],
    #number_density = trapezoidal(n0,xvacuum=vacuum_length,xplateau=plateau_length),
    boundary_conditions = [
        ["reflective", "reflective"],
        ["reflective", "reflective"],
    ],
)
Species(
    name = 'eon',
    position_initialization = 'regular',
    momentum_initialization = 'mj', #puede ser que falle
    particles_per_cell = int(14**2),
    mass = 1.,    # normalized units
    charge = -1., # normalized units
    number_density = 4.06e-9,
    mean_velocity = [0.0, 0.0, 0.0],
    #number_density = trapezoidal(n0,xvacuum=vacuum_length,xplateau=plateau_length),
    temperature = [0.005870853542730017], # normalized units de 1KeV
    boundary_conditions = [
        ["reflective", "reflective"],
        ["reflective", "reflective"],
    ], 
)

globalEvery = 75


DiagScalar(every=1)

"""""
DiagProbe(
    every = globalEvery,
    origin = [0., Main.grid_length[1]/2.],
    corners = [
        [Main.grid_length[0], Main.grid_length[1]/2.],
    ],
    number = [int(Lx/dx)],
    fields = ['Ex','Ey','Ez','Bx','By','Bz','Rho_ion','Rho_eon']
)
"""

DiagFields(
    every = 10,
    fields = ['Ex','Ey','Ez','Bx','By','Bz',"Jx", "Jy", "Jz"] #acá saqué cosas porque solo quería para el laser
) 


#diagnostico velocidades

DiagParticleBinning(
    deposited_quantity = "weight",
    every = 5,
    time_average = 1,
    species = ['eon'],
    axes = [ ["vx",   -8*vte,    8*vte,    1000] ] # velocidades térmicas
)



DiagParticleBinning(
    deposited_quantity = "weight",
    every = 5,
    time_average = 1,
    species = ['eon'],
    axes = [ ["vy",   -8*vte,    8*vte,    1000] ] # velocidades térmicas
)

DiagTrackParticles(
    species = "eon",
    every = 10,
    flush_every = 100,
    filter = my_filter_random_select,
    attributes = ["x", "y", "z", "px", "py", "pz", "Ex", "Ey", "Ez", "Bx", "By", "Bz"]
)

DiagParticleBinning(
    deposited_quantity = "weight",
    every = 5,
    time_average = 1,
    species = ['eon'],
    axes = [ ["x",   0,    Lx,    Nx], ["y",   0,    Ly,    Ny]]) # velocidades térmicas