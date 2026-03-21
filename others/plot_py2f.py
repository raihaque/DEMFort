import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def linear(x,m,c):
    return np.asarray(x)*m + c

def get_gk_t(cracks_t):
    N = len(cracks_t)
    gi_t = []
    k_t = []
    t = []
    for i in range(10,N):
        cracks_n = cracks_t[:i]
        if cracks_n.sum() == 0: continue
        gi, k = get_gk(cracks_n)
        gi_t.append(gi)
        k_t.append(k)
        t.append(i)
    return (t, gi_t, k_t)

def get_gk(cracks_n):
    cracks_n = list(cracks_n)
    if (0 not in cracks_n): cracks_n = [0] + cracks_n
    cracks_n.sort()
    cracks_n = np.array(cracks_n)
    crack_cumsum = cracks_n.cumsum()
    L = crack_cumsum/crack_cumsum[-1]
    N = len(L)
    gi = 1 - (L[0] + L[-1] + 2*L[1:-1].sum())/(N-1)
    k = get_k(L)
    return gi, k

def get_k(L):
    t = np.linspace(0,1,len(L))
    diff = 1 - t - L
    diff[1:-1] = diff[1:-1]*diff[2:]
    diff[-1] = diff[-1]*diff[-1]
    ii = np.where(diff<0)
    try:
        i = ii[0][0]
        k = (t[i] + t[i+1])/2
    except:
        i = np.where(diff == 0)[0][1]
        k = t[i]
    return k
 

#filename = 'data/mono_dispersed/hex_Y72e6_T72e5_v1_t12000_tr1_stress_strain.txt'
filename = input()
data = np.loadtxt(filename)

strain = data[:,0]
stress = data[:,1]/1e6
cracks = data[:,2]

xlabel = 'strain'
if np.all(strain == 0): 
    strain = np.arange(len(strain))
    xlabel = 'time steps'
#plt.plot(np.arange(len(strain)), strain)
#plt.show()

fig, ax = plt.subplots(1,1)
ax2 = ax.twinx()

ax.plot(strain, stress, color='k')
ax2.plot(strain, cracks, color='brown')

ax.set_xlabel(xlabel)
ax.set_ylabel('stress (MPa)')
y2_max = max(cracks)
print('max crack:', y2_max)
ax2.set_ylim([0, y2_max*2])
ax2.tick_params(right=False,
                labelright=False)
#ax2.set_ylabel('cracks')
ax.set_zorder(ax2.get_zorder()+1)
ax.set_frame_on(False)

plt.savefig(filename[:-3]+'png', dpi=300, bbox_inches='tight')
#plt.show()
plt.close()

# gini and kolkata
t2, gi_t, k_t = get_gk_t(cracks) 
t3 = np.arange(len(cracks)) 

fig, ax = plt.subplots()
axin = ax.twinx()
axin.plot(t2,gi_t, 'k', label='gini index')
axin.plot(t2,k_t, 'r', label='kolkata index')
axin.set_ylabel('gi')
ax.plot(t3, cracks) #
ax.set_ylabel('cracks')
ax.set_xlabel('t')
plt.legend()
plt.savefig(filename[:-17]+'_gini_kolkata.png', dpi=300, bbox_inches='tight')
#plt.show()
plt.close()

# gini vs k: linear fit 
popt, cov = curve_fit(linear, gi_t, k_t)
m = popt[0]
x = np.linspace(min(gi_t), max(gi_t), 100)
fig, ax = plt.subplots()
ax.plot(gi_t, k_t, 'ko', ms=3)
ax.plot(x,linear(x,*popt),'r--', label='fit:: slope=%2.3f' %m)
ax.set_ylabel('Kolkata index')
ax.set_xlabel('Gini index')
plt.legend()
plt.savefig(filename[:-17]+'_g_vs_k.png', dpi=300, bbox_inches='tight')
#plt.show()
plt.close()