"""
Conversion of Cartesian coordinates into polar coordinates
to quantify centrosome rotation and tilt during the
2-cell stage of ascidian embryos.

Input: CSV files containing centrosome coordinates:
    Time: time point
    X, Y, Z: centrosome coordinates in um

Coordinates are organized into six blocks:
    1. Left pole of the 1-cell stage spindle
    2. Right pole of the 1-cell stage spindle
    3. Anterior centrosome of the left blastomere
    4. Posterior centrosome of the left blastomere
    5. Anterior centrosome of the right blastomere
    6. Posterior centrosome of the right blastomere

Output:
    *_firstDiv.csv: polar coordinates relative to
    the 1-cell stage spindle.

    *_LeftRight.csv: relative orientation between
    the left and right centrosomal complexes.

Angles are in radians.

Usage:
    python Polar_coordinates.py folder_name

"""

import numpy as np
import sys
import os
# parameter
file = sys.argv[1]

def read_data(file): # collect the cartesian coordinates stored in the file define in parameter
    matrix = np.zeros((6,76,3))
    blast = 0
    with open(file,"r") as f:
        for line in f:
            if ",,," not in line:
                line = line.rstrip().split(",")
                if len(line)>1:
                    t = int(line[0])
                    matrix[blast,t-1,:] = np.array([float(line[1]),float(line[2]),float(line[3])])
            else: blast +=1
    return matrix

proj = lambda pos,axe: pos - np.dot(pos,axe)*axe# project a point onto a defined axis

def polarize(pos,ref = np.array([1,0,0])):# convert cartesian coordinates into polar coordinates
    r = np.linalg.norm(pos)
    z = np.cross(ref,np.array([0,1,0]))
    vec = proj(pos,z)
    npos = pos/r
    nvec = vec/np.linalg.norm(vec)
    theta = np.arcsin(np.linalg.norm(np.cross(nvec,ref)))
    phi = np.arcsin(np.linalg.norm(np.cross(npos,nvec)))
    #theta = np.arccos(np.dot(nvec,np.array([1,0,0])))
    #phi = np.arccos(np.dot(npos,nvec))
    return np.array([r,theta,phi])

def data_list(name):# check and find the file define in parameter. if the parameter is "all": take every CSV files
    if name == "all":
        truelist = []
        list_data = os.listdir()
        truelist_a = [d for d in list_data if os.path.isdir(d)]
        for f in truelist_a:
            list_data_b = os.listdir(f"./{f}")
            trans_data = [f"./{f}/{d}" for d in list_data_b if ".csv" in d]
            for t in trans_data:truelist.append(t)
    else:
        list_data = os.listdir(f"{name}")
        truelist = [f"./{name}/{d}" for d in list_data if ".csv" in d]
    return truelist

def write_mat(name,res,res_rel): #write the conversion in polar coordinates in a csv file
    csvdata = [["Left","Right","Left","Left","Right","Right"],["First","First","Anterior","Posterior","Anterior","Posterior"]]
    for m,l in enumerate(res):
        with open(name[m][:-4]+"_firstDiv.csv","w") as f:
            f.write("Time;Size;Rotation;Tilt\n")
            for x,p in enumerate(l):
                f.write(csvdata[1][x]+" "+csvdata[0][x]+"\n")
                if x<2:f.write(str(1)+";"+str(p[0][0])+";"+str(p[0][1])+";"+str(p[0][2])+"\n")
                else:
                    for y,t in enumerate(p):
                        if y>0:f.write(str(y+1)+";"+str(t[0])+";"+str(t[1])+";"+str(t[2])+"\n")
                f.write("\n")
        with open(name[m][:-4]+"_LeftRight.csv","w") as g:
            g.write("Time;Size;Rotation;Tilt\n")
            for y,t in enumerate(res_rel[m]):
                        if y>0:g.write(str(y+1)+";"+str(t[0])+";"+str(t[1])+";"+str(t[2])+"\n")

def all_data(name):# apply the previous functions and write the results in a csv file
    data = data_list(name)
    print(f"#####{data}")
    num = len(data)

    mat = np.zeros((num,6,76,3))
    res = mat*0
    absol = mat*0 
    corr = mat*0
    res_rel = np.zeros([num,76,3])
    for ind, nam in enumerate(data):
        mat[ind] = read_data(nam)
    
        for i in range(3):
            corr[ind,2*i] = (mat[ind,2*i]+mat[ind,2*i+1])/2
            corr[ind,2*i+1] = (mat[ind,2*i]+mat[ind,2*i+1])/2
        matcor = mat-corr
        matcor2 = mat

        matcor2[ind,2] = matcor2[ind,2] - matcor2[ind,0,0]
        matcor2[ind,3] = matcor2[ind,3] - matcor2[ind,0,0]
        matcor2[ind,4] = matcor2[ind,4] - matcor2[ind,1,0]
        matcor2[ind,5] = matcor2[ind,5] - matcor2[ind,1,0]

        ref_left = mat[ind,3,:]-mat[ind,2,:]
        tar_right = mat[ind,5,:]-mat[ind,4,:]
        for n in range(len(ref_left)):
            tar = tar_right[n]/np.linalg.norm(tar_right[n])
            reff = ref_left[n]/np.linalg.norm(ref_left[n])
            pol = polarize(tar,reff)
            res_rel[ind,n] = pol
        ref = mat[ind,1,0]-mat[ind,0,0]
        ref = ref/np.linalg.norm(ref,axis=0)

        for n,p in enumerate(matcor[ind]):
            for m,t in enumerate(p):
                if t[0]!=0 or t[1]!=0 or t[2]!=0 :
                    res[ind,n,m,:] = polarize(t,ref = ref)
                    absol[ind,n,m,:]= polarize(matcor2[ind,n,m,:])
    write_mat(data,res,res_rel)
    return mat,res,absol,res_rel

all_data(file)
