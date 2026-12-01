# (c) 2018 IPK. All Rights Reserved
# Code written by: Amanda Souza Camara (camara@ipk-gatersleben.de)
# Based on Maksim Imakaev's scripts (from mirny lab)
from __future__ import print_function
from __future__ import division
import sys
import numpy as np 
from openmmlib_1 import Simulation
import polymerutils
import os
import simtk.unit as units
import random
import bondsPredictor11
import bondsPredictor11_block
import pickle
import joblib

nm = units.meter * 1e-9
fs = units.second * 1e-15
ps = units.second * 1e-12

N = int(sys.argv[1])   # number of monomers
nLEFI = int(sys.argv[3]) # this is related to separation of condensins I
nLEFII = int(sys.argv[4])
nLEFs = nLEFI + nLEFII
# bond dictionaries parameters
extrusionSteps = 50000
consideredSteps = 50000

anchoring=False
blocking=False
extcond = str(sys.argv[9])
if extcond=="anchor":
 anchoring=True
elif extcond=="block":
 blocking=True
else:
 print("Please give an extrusion condition for centromeres - block or anchor")
 exit()

folder = str(sys.argv[7])
if not os.path.exists(folder):
 os.mkdir(folder)
 print("Directory", folder, " created.")
else:
 print("Directory ", folder, "already exists")
run = str(sys.argv[8])

infolder = sys.argv[2]
centromeres = joblib.load(infolder+'centromeres.dat')
anchors = joblib.load(infolder+'anchors.dat')
cengroups = joblib.load(infolder+'cengroups.dat')
print (len(centromeres))
ncentromeres = len(centromeres)
nanchors = len(anchors)
ncengroups = len(cengroups)

print("this simulation accounts for %d nucleosomes, being %d centromeric, %d anchor nucleosomes and %d condensins I and %d condensis II." % (N,ncentromeres,nanchors,nLEFI,nLEFII))


# list of lifetimes
lifetime = []
for i in range(nLEFI): lifetime.append(int(sys.argv[5]))
for i in range(nLEFII): lifetime.append(int(sys.argv[6]))

#list of first binding time
birth = []
for i in range(nLEFII): birth.append(1)
for i in range(nLEFI): birth.append(100000000)


# list of LEFs being anchored by centromeres
centromereAnchor=[]
for i in range(nLEFII): centromereAnchor.append(1)
for i in range(nLEFI): centromereAnchor.append(0)
   
passElements = consideredSteps*nLEFs*2
centromeres = np.array(centromeres)+1
anchors = np.array(anchors)+1
if (anchoring): bondDict = bondsPredictor11.extruder(N,passElements,extrusionSteps,lifetime,birth,centromereAnchor,anchors,nLEFs,nanchors)
if (blocking): bondDict = bondsPredictor11_block.extruder(N,passElements,extrusionSteps,lifetime,birth,centromereAnchor,anchors,nLEFs,nanchors)
centromeres = centromeres - 1
anchors = anchors - 1
extrusionSteps = consideredSteps
print(bondDict, bondDict.shape)
loopBondDict = np.zeros((extrusionSteps,nLEFs,5))
loopBondDict[:,:,0:2] = bondDict.reshape(extrusionSteps,nLEFs,2) - 1
loopBondDict = loopBondDict.astype(int)
print(loopBondDict.shape)
print("average loop size is %d." % np.average([loopBondDict[extrusionSteps-1,:,1]-loopBondDict[extrusionSteps-1,:,0]]))
outfile = open("%s/loopsize.dat" % folder, 'w')
for i in range(extrusionSteps):
 outfile.write("%5.2f\n" % np.average(loopBondDict[i,:nLEFII,1]-loopBondDict[i,:nLEFII,0]))
outfile.close()

# saving special monomers final indexes to file
centromeres = np.array(centromeres)
pickle.dump(centromeres, open(os.path.join(folder, "centromeres.dat"),'wb'),protocol=2)
anchors = np.array(anchors)
pickle.dump(anchors,open(os.path.join(folder,"anchors.dat"),'wb'),protocol=2)
condensinI = loopBondDict[extrusionSteps-1,nLEFII:,0:2]
pickle.dump(condensinI, open(os.path.join(folder, "condensinI.dat"),'wb'),protocol=2)
condensinII = loopBondDict[extrusionSteps-1,:nLEFII,0:2]
pickle.dump(condensinII, open(os.path.join(folder, "condensinII.dat"),'wb'),protocol=2)
pickle.dump(loopBondDict,open(os.path.join(folder, "loopBondDict.dat"),'wb'),protocol=2)

loopsize=[]
filename = "100000loopsize_" + str(run) + ".dat"
print(os.path.join(folder,filename))
#print(loopBondDict[0,:,0:2])
for i in range(extrusionSteps):
 #print(i, "loopsize step",loopBondDict[i,:,0])
 if loopBondDict[i,0,0]!=-1:
  #print(i,"entered if",loopBondDict[i,:,0]!=-1)
  firstpos = loopBondDict[i,:,0][loopBondDict[i,:,0]!=-1]
  lastpos = loopBondDict[i,:,1][loopBondDict[i,:,0]!=-1]
  #print(i,np.average(lastpos-firstpos),firstpos.size,firstpos[0],lastpos[0])
  if firstpos.size>0:loopsize.append(np.average(lastpos-firstpos))
  if firstpos.size==0:loopsize.append(0)
  #print(i,loopsize[i])
 else:
  loopsize.append(0)
 print(i,loopsize[i])
pickle.dump(loopsize, open(os.path.join(folder,filename),'wb'),protocol=2)


# calculating shortest path, or chromosome length
spfilename = "100000lastshortestpath_" + str(run) + ".dat"
filename = "100000shortestdistance_" + str(run) + ".dat"
lesfilename = "100000nles_" + str(run) + ".dat"
print(spfilename,filename)
sdlist=[]
nlesList=[]
for i in range (extrusionSteps):
 path=loopBondDict[i,:,:2][loopBondDict[i,:,0].argsort()]
 #print(path)
 #fakenest=path[:,1]-path[:,0]<10*np.array(lifetime)
 #path=path[fakenest]
 nest=path[1:,0]>path[:-1,1]
 print(path)
 print(nest)
 while not nest.all():
  path=np.concatenate((np.array([path[0,:]]),path[1:,:][nest]),axis=0)
  nest=path[1:,0]>path[:-1,1]
 path[:,1]=path[:,1]-1
 distance=N-np.sum(np.diff(path,axis=1))
 print(i,distance,len(path[:,0]))
 sdlist.append(distance)
 nlesList.append(len(path[:,0]))
print(path)
pickle.dump(sdlist, open(os.path.join(folder, filename), 'wb'), protocol=2)
pickle.dump(path, open(os.path.join(folder, spfilename), 'wb'), protocol=2)
pickle.dump(nlesList, open(os.path.join(folder, lesfilename), 'wb'), protocol=2)

