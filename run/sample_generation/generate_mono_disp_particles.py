import numpy as np


Nx = 8
Ny = 8
Nz = 16
r = 0.036e-2

data = []

for k in range(Nz):
    for j in range(Ny):
        for i in range(Nx):
            #offset = k%2
            data.append([2*i+1, 2*j+1, 2*k+1, 1]) ## rectangular arrangement
            #data.append([np.sqrt(3)*i+1+(k%2)/np.sqrt(3), 2*j+1+i%2+(k%2), 2*k*np.sqrt(2/3)+1, 1]) ## hexagonal arrangement

np.savetxt('data/mono_dispersed/mono_dispersed_particles_rect.txt', np.array(data)*r, header='#\n#\n# x y z r')