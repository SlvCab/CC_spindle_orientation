"""
3D visualization of centrosome trajectories during
the 2-cell stage of ascidian embryos.

Input: CSV file containing the following columns:
    Time (min): time in minutes
    A1X, A1Y, A1Z: anterior centrosome coordinates in um
    A2X, A2Y, A2Z: posterior centrosome coordinates in um
    AX, AY, AZ: first division spindle pole coordinates in um

Output: 3D plot of centrosome trajectories.
"""


import pandas as pd
import matplotlib.pyplot as plt

position = pd.read_csv('filename.csv') ## replace with the file name
position = position.sort_values("Time (min)")
fig = plt.figure(figsize=(20,20))
ax = fig.add_subplot(projection='3d')

x1 = position['A1X']
y1 = position['A1Y']
z1 = position['A1Z']
x2 = position['A2X']
y2 = position['A2Y']
z2 = position['A2Z']
x3 = position['AX']
y3 = position['AY']
z3 = position['AZ']
c = position['Time (min)']

img1 = ax.scatter(x1, y1, z1, c=c, cmap="plasma", s = 150, alpha = 1)
img2 = ax.scatter(x2, y2, z2, c=c, cmap="summer", s = 150, alpha = 1)
img3 = ax.scatter(x3, y3, z3, s = 600, marker = "*", color='black', alpha = 1)
line1 = ax.plot(x1, y1, z1, color="purple", alpha= 0.3)
line2 = ax.plot(x2, y2, z2, color="green", alpha= 0.3)
ax.set_xlabel('Left-Right axis', fontsize=20, labelpad = 25)
ax.set_ylabel('Anterior-Posterior axis', fontsize=20, labelpad = 25)
ax.set_zlabel('Animal-Vegetal axis', fontsize=20, labelpad = 25)
ax.xaxis.set_pane_color((1.0, 1.0, 1.0, 0.0))
ax.yaxis.set_pane_color((1.0, 1.0, 1.0, 0.0))
ax.zaxis.set_pane_color((1.0, 1.0, 1.0, 0.0))
xlabels = ['','Left', '','','','Right']
ax.set_xticklabels(xlabels)
ylabels = ['','Anterior', '','','','','Posterior']
ax.set_yticklabels(ylabels)
zlabels = ['','Vegetal', '','','','','','','','Animal']
ax.set_zticklabels(zlabels)
ax.tick_params(labelsize=15, pad = 20,)
ax.plot([x1.iloc[-1], x2.iloc[-1]],[y1.iloc[-1], y2.iloc[-1]],[z1.iloc[-1], z2.iloc[-1]],color="gray",linewidth=3)
plt.savefig('filename.pdf', bbox_inches="tight") #specify file name
plt.show() 
