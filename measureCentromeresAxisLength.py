from __future__ import print_function
import numpy as np
import sys
import joblib
import pickle


filename = str(sys.argv[1]) #centromeres.dat from simulation
with open(filename, 'rb') as f: centromeres = pickle.load(f)
#print([c for c in centromeres])

regionsfile = str(sys.argv[2])  #regions.txt file
file = open(regionsfile)
lines = file.readlines()
first = []
last = []
amount = []
for l in lines:
    first.append(int(l.split(' ')[0]))
    last.append(int(l.split(' ')[1]))
    amount.append(int(l.split(' ')[2]))
file.close()

datafile = str(sys.argv[3])
block=joblib.load(datafile)
data = np.array(block['data'])

ccenters=[]
for i in range(len(first)):
    if amount[i]>0:
        #print('centromere',i,[data[j,:] for j in centromeres if j>=first[i] and j<=last[i]])
        #print('ncetromeres',i,first[i],last[i],((last[i]-first[i])*amount[i]/100))
        #print(first[i],last[i])
        #print([j for j in centromeres if j>=first[i] and j<=last[i]])
        ccenters.append(np.sum([data[j,:] for j in centromeres if j>=(first[i]-1) and j<=(last[i]+1)],axis=0)/((last[i]-first[i])*amount[i]/100))
#print(ccenters,len(ccenters))
#for i in range(1,len(ccenters)):
    #print(np.sqrt(np.sum(ccenters[1]-ccenters[i-1])**2))
CentromeresAxisLength=np.sum(np.sqrt(np.sum(np.diff(np.array(ccenters),axis=0)**2,axis=1)))
CentromeresAxisLength=CentromeresAxisLength+CentromeresAxisLength/(sum([i==60 for i in amount])-1)
print(CentromeresAxisLength)