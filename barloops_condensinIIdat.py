import matplotlib
import matplotlib.pyplot as plt
import pickle
from matplotlib.patches import  Rectangle, Arc
from matplotlib.collections import PatchCollection

fig, ax = plt.subplots()

folder = "./"
filename = folder + "/centromeres.dat"
with open(filename, 'rb') as f: cent = pickle.load(f)
filename = folder + "/condensinII.dat"
with open(filename, 'rb') as f: cond = pickle.load(f)

chrom = Rectangle((0,0),100000,10,color="lightgrey",alpha=0.5)
ax.add_patch(chrom)
patches = []
colors = []
for i in range(len(cond[:,0])):
    patches.append(Rectangle((cond[i,0],0),15,10))
    colors.append("gold")
    patches.append(Rectangle((cond[i,1],0),15,10))
    colors.append("gold")
for i in cent:
    cen = Rectangle((i,0),0.01,10, color="red")
    ax.add_patch(cen)

for i in range(len(cond[:,0])):
    bound = Arc([(cond[i,0]+cond[i,1])/2.+0.5,10],(cond[i,1]-cond[i,0]),(cond[i,1]-cond[i,0])/10., angle=0., theta1=0., theta2=180., color="gold",lw=3.)
    ax.add_patch(bound)


p = PatchCollection(patches, alpha=1, cmap = matplotlib.colors.LinearSegmentedColormap.from_list("", ["blue","red"]))
p.set_facecolor(colors)
ax.add_collection(p)

plt.ylim([0,150])
plt.xlim([0,75000])
outfile = folder + "/barloops_all_cen.png"
#plt.savefig(outfile, dpi=300)
plt.show()
