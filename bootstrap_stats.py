
"""
Analysis of the relative alignment between
the endoplasmic reticulum (ER), cell and centrosomal
complex (CC) axes during the 2-cell stage of ascidian embryos.

Input: tab-separated text files containing 3D orientation vectors:
    ER.txt: ER principal axis vectors
    Mb.txt: cell principal axis vectors
    Spindle.txt: CC or mitotic spindle orientation vectors

Orientation vectors are interpolated to 100 time points.
The angles between pairs of axes are calculated by
repeated random sampling of orientation vectors.

Output: plots of the mean and standard deviation of
the angles between:
    ER and cell axes
    ER and CC axes
    Cell and CC axes

Angles are expressed in degrees.


"""

import numpy as np
from scipy.interpolate import interp1d
import matplotlib.pyplot as plt
import scipy.stats as stat
###############################################################################################
def read_csv(file,corr = False):# Read a csv file and convert it into a list of 3D positions
    liste = []
    sublist = []
    with open(file,"r") as f:
        for line in f:
            n = line.rstrip().split("\t")
            if len(n)==4:
                if corr: _,y,x,z = n
                else:_,x,y,z = n
                sublist.append(np.array([x,y,z]))
            else:
                liste.append(sublist.copy())
                sublist = []
    liste.append(sublist.copy())
    return liste

def interp(data,l = 100):# linear interpolation
    newdata = []
    for d in data:
        length = len(d)
        new = interp1d(np.linspace(0,1,length),np.array(d).T)(np.linspace(0,1,l))
        newdata.append(new)
    return np.array(newdata)

normit = lambda vec: vec/np.linalg.norm(vec) #Normalize vectors

def stats(sample):# compute the mean and the standard deviation
    m,s,n = np.mean(sample),np.std(sample),len(sample)
    e = s/np.sqrt(n)
    return [m,m-s,m+s]

def bootstrap(er,mb,spin,iter = 5000):
    final_em,final_es,final_ms = [],[],[]
    for e,m,s in zip(er,mb,spin):
        sample_em,sample_es,sample_ms = [],[],[]
        for _ in range(iter):
            ve,vm,vs = e[:,np.random.randint(len(e[0]))],m[:,np.random.randint(len(m[0]))],s[:,np.random.randint(len(s[0]))]
            em,es,ms = np.arccos(np.abs(np.dot(normit(ve),normit(vm)))),np.arccos(np.abs(np.dot(normit(ve),normit(vs)))),np.arccos(np.abs(np.dot(normit(vm),normit(vs))))
            sample_em.append(em*180/np.pi)
            sample_es.append(es*180/np.pi)
            sample_ms.append(ms*180/np.pi)
        final_em.append(stats(sample_em))
        final_es.append(stats(sample_es))
        final_ms.append(stats(sample_ms))
    return np.array(final_em),np.array(final_es),np.array(final_ms)
#################################################################################
Er,Mb,Spin = interp(read_csv("ER.txt",True)).T,interp(read_csv("Mb.txt",True)).T,interp(read_csv("Spindle.txt")).T #ER, Membrane and Spindle

EM_bs,ES_bs,MS_bs = bootstrap(Er,Mb,Spin)# statistics on ER, Membrane and Spindle

#plotting
plt.plot(EM_bs[:,0],color = "r")
plt.plot(ES_bs[:,0],color = "g")
plt.plot(MS_bs[:,0],color = "b")

plt.fill_between(np.linspace(0,99,len(EM_bs)),EM_bs[:,1],EM_bs[:,2],color = "r", alpha = 0.3)
plt.fill_between(np.linspace(0,99,len(ES_bs)),ES_bs[:,1],ES_bs[:,2],color = "g", alpha = 0.3)
plt.fill_between(np.linspace(0,99,len(MS_bs)),MS_bs[:,1],MS_bs[:,2],color = "b", alpha = 0.3)
plt.show()


