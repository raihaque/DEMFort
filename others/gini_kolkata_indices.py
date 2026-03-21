import numpy as np
import matplotlib.pyplot as plt
import sys
from scipy.optimize import curve_fit

#filename = 'data/mono_dispersed/hex_Y72e6_T72e5_v1_t12000_tr1_stress_strain.txt'
filename = 'hex_Y72e7_T72e5_v0_01_t100000_tr1_stress_strain.txt'

data = np.loadtxt(filename)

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
   
intv = 1
#if len(data)>100000: intv = 5

cracks1 = data[::intv,3]
cracks2 = data[::intv,4]

cracks3 = cracks1 + cracks2
cracks = cracks3[np.nonzero(cracks3)]
t = np.arange(len(cracks))

#plt.bar(t, cracks, color='k')
#plt.show()

t2, gi_t, k_t = get_gk_t(cracks) #cracksnz
t3 = np.arange(len(cracks)) #

fig, ax = plt.subplots()
axin = ax.twinx()
axin.plot(t2,gi_t, 'k', label='gini index')
axin.plot(t2,k_t, 'r', label='kolkata index')
axin.set_ylabel('gi')
ax.bar(t3, cracks) #
ax.set_ylabel('cracks')
ax.set_xlabel('t')
#ax.set_ylim([0,cracks.max()])
plt.legend()
plt.savefig(filename[:-17]+'gini_kolkata.png', dpi=300, bbox_inches='tight')
plt.show()


popt, cov = curve_fit(linear, gi_t, k_t)
m = popt[0]
x = np.linspace(min(gi_t), max(gi_t), 100)
fig, ax = plt.subplots()
ax.plot(gi_t, k_t, 'ko', ms=3)
ax.plot(x,linear(x,*popt),'r--', label='fit:: slope=%2.3f' %m)
ax.set_ylabel('Kolkata index')
ax.set_xlabel('Gini index')
plt.legend()
plt.savefig('gini_vs_kolkata.png', dpi=300, bbox_inches='tight')
plt.show()