"""
3D principal component analysis (PCA) of segmented
endoplasmic reticulum (ER) and blastomeres during the
2-cell stage of ascidian embryos.

Input: segmented 4D TIFF image with dimensions (T, Z, Y, X).

For each segmented 3D object, PCA is performed to
determine the orientation of its three principal axes.
The length of each principal axis is calculated by
projecting the voxel coordinates onto that axis.

Output: tab-separated text file containing:
    Time point
    Object ID
    Centroid coordinates (X, Y, Z)
    Principal axis vectors (X, Y, Z)
    Length of each principal axis

Usage:
    python longaxis_code_PCA3D.py input.tif output.txt all Z:Y:X
"""

import tifffile as tf
import numpy as np
from skimage.measure import label,regionprops
from sklearn.decomposition import PCA
import sys
##parameters
name = sys.argv[1]
outname = sys.argv[2]

def proj_size(obj):# project every coordinates of a 3D object onto its 3 main axes and conserve the sizes
    v1,v2,v3 = PCA(3).fit(obj).components_
    s1,s2,s3 = np.max([np.dot(p,v1) for p in obj])-np.min([np.dot(p,v1) for p in obj]),np.max([np.dot(p,v2) for p in obj])-np.min([np.dot(p,v2) for p in obj]),np.max([np.dot(p,v3) for p in obj])-np.min([np.dot(p,v3) for p in obj])
    return [v1[0],v1[1],v1[2],s1],[v2[0],v2[1],v2[2],s2],[v3[0],v3[1],v3[2],s3]
### optional parameters
print("Starting...")
seg = tf.imread(name)
print("shape is :",seg.shape)
# select the time point range
if len(sys.argv)>=4:
    if sys.argv[3]=="all":a,b = 0,len(seg)
    else: a,b = sys.argv[3].rstrip().split(":") 
else:a,b = 0,len(seg)
seg = seg[int(a):int(b)]
# define voxel dimensions in Z, Y, X. If not, dx, dy and dz are considered the same
if len(sys.argv)>=5:v1,v2,v3 = sys.argv[4].rstrip().split(":") 
else:v1,v2,v3 = 1,1,1
scale = np.array([float(v1),float(v2),float(v3)])

#Calculate principal axes and their lengths
data = [[[np.array(v)*scale for v in l.coords] for l in regionprops(label(f)) if l.area>5000] for f in seg]
print(f"shapes extracted")
longaxis = [[[np.mean(np.array(o),axis = 0),proj_size(np.array(o))]for o in d]for d in data]
print(f"parameters extracted")
# write the data in a CSV file
with open(outname,"w") as file:
    file.write("time\tobj_id\tcenx\tceny\tcenz\tvec1x\tvec1y\tvec1z\tvec1size\tvec2x\tvec2y\tvec2z\tvec2size\tvec3x\tvec3y\tvec3z\tvec3size\n")
    for t,time in enumerate(longaxis):
        print(f"doing time {t+a}")
        for n,obj in enumerate(time):
            cen,vec = obj
            v1,v2,v3 = vec
            v1z,v1y,v1x,v1s = v1
            v2z,v2y,v2x,v2s = v2
            v3z,v3y,v3x,v3s = v3
            cz,cy,cx = cen
            file.write(f"{t+a}\t{n}\t{cx}\t{cy}\t{cz}\t{v1x}\t{v1y}\t{v1z}\t{v1s}\t{v2x}\t{v2y}\t{v2z}\t{v2s}\t{v3x}\t{v3y}\t{v3z}\t{v3s}\n")
