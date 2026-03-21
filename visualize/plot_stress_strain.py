import numpy as np
import matplotlib.pyplot as plt

#data = np.loadtxt('stress_strain_data.txt')
filename = 'data/mono_dispersed/rect_Y72e6_T72e6_v0_t100_tr10_stress_strain.txt'
data = np.loadtxt(filename)

strain = data[:,1]
stress = data[:,2]
#stress2 = data2[:,2]
cracks1 = data[:,3]
cracks2 = data[:,4]

xlabel = 'strain'
if np.all(strain == 0): 
    strain = np.arange(len(strain))
    xlabel = 'time steps'
#plt.plot(np.arange(len(strain)), strain)
#plt.show()

fig, ax = plt.subplots(1,1)
ax2 = ax.twinx()
'''
ax.plot(np.arange(len(strain)), stress, color='r', zorder=10)
ax2.bar(np.arange(len(strain)), cracks1+cracks2, color='k', zorder=11)
#'''
ax.plot(strain, stress, color='r', zorder=10)
ax2.bar(strain, cracks1+cracks2, color='k')#, width=0.0001)
#'''
ax.set_xlabel(xlabel)
ax.set_ylabel('stress')
ax2.set_ylabel('cracks')
plt.savefig(filename[:-3]+'png', dpi=300, bbox_inches='tight')
plt.show()
