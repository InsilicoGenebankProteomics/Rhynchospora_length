import numpy as np
import matplotlib.pyplot as plt
import sys
import os
import pickle
import pandas as pd
from scipy.stats import pearsonr

folder = str(sys.argv[1])
parameter = str(sys.argv[2]) # output from prophet simulation

steps = 100
firstmodel = 1
lastmodel = 1
models=["Rbreviuscula.hap1.chr_regions_rep1_censel19",
        "Rcephalotes.hap2.chr_regions_rep1_censel19",
        "Rcolorata.hap1.chr_regions_rep1_censel19",
        "Rhync_ciliata_6041A.hic.hap1.out_JBAT.FINAL.chr_regions_rep1_censel19",
        "Rhync_corymbosa_6179D.asm.hic.FINAL.hap1.chr_regions_rep1_censel19",
        "Rhync_nervosa_6321B.asm.hic.hap1.p_ctg.FINAL.chr_regions_rep1_censel19",
        "Rbreviuscula.hap1.chr_regions_rep2_censel19",
        "Rcephalotes.hap2.chr_regions_rep2_censel19",
        "Rcolorata.hap1.chr_regions_rep2_censel19",
        "Rhync_ciliata_6041A.hic.hap1.out_JBAT.FINAL.chr_regions_rep2_censel19",
        "Rhync_corymbosa_6179D.asm.hic.FINAL.hap1.chr_regions_rep2_censel19",
        "Rhync_nervosa_6321B.asm.hic.hap1.p_ctg.FINAL.chr_regions_rep2_censel19",
        "Rbreviuscula.hap1.chr_regions_rep3_censel19",
        "Rcephalotes.hap2.chr_regions_rep3_censel19",
        "Rcolorata.hap1.chr_regions_rep3_censel19",
        "Rhync_ciliata_6041A.hic.hap1.out_JBAT.FINAL.chr_regions_rep3_censel19",
        "Rhync_corymbosa_6179D.asm.hic.FINAL.hap1.chr_regions_rep3_censel19",
        "Rhync_nervosa_6321B.asm.hic.hap1.p_ctg.FINAL.chr_regions_rep3_censel19"]

regionsfiles=["regions_files/Rbreviuscula.hap1.chr_regions1.txt",
              "regions_files/Rcephalotes.hap2.chr_regions1.txt",
              "regions_files/Rcolorata.hap1.chr_regions1.txt",
              "regions_files/Rhync_ciliata_6041A.hic.hap1.out_JBAT.FINAL.chr_regions1.txt",
              "regions_files/Rhync_corymbosa_6179D.asm.hic.FINAL.hap1.chr_regions1.txt",
              "regions_files/Rhync_nervosa_6321B.asm.hic.hap1.p_ctg.FINAL.chr_regions1.txt",
              "regions_files/Rbreviuscula.hap1.chr_regions2.txt",
              "regions_files/Rcephalotes.hap2.chr_regions2.txt",
              "regions_files/Rcolorata.hap1.chr_regions2.txt",
              "regions_files/Rhync_ciliata_6041A.hic.hap1.out_JBAT.FINAL.chr_regions2.txt",
              "regions_files/Rhync_corymbosa_6179D.asm.hic.FINAL.hap1.chr_regions2.txt",
              "regions_files/Rhync_nervosa_6321B.asm.hic.hap1.p_ctg.FINAL.chr_regions2.txt",
              "regions_files/Rbreviuscula.hap1.chr_regions3.txt",
              "regions_files/Rcephalotes.hap2.chr_regions3.txt",
              "regions_files/Rcolorata.hap1.chr_regions3.txt",
              "regions_files/Rhync_ciliata_6041A.hic.hap1.out_JBAT.FINAL.chr_regions3.txt",
              "regions_files/Rhync_corymbosa_6179D.asm.hic.FINAL.hap1.chr_regions3.txt",
              "regions_files/Rhync_nervosa_6321B.asm.hic.hap1.p_ctg.FINAL.chr_regions3.txt"]

shortnames=["Rhynchospora_breviuscula",
        "Rhynchospora_cephalotes",
        "Rhynchospora_colorata",
        "Rhynchospora_ciliata",
        "Rhynchospora_corymbosa",
        "Rhynchospora_nervosa",
        "Rhynchospora_breviuscula",
        "Rhynchospora_cephalotes",
        "Rhynchospora_colorata",
        "Rhynchospora_ciliata",
        "Rhynchospora_corymbosa",
        "Rhynchospora_nervosa",
        "Rhynchospora_breviuscula",
        "Rhynchospora_cephalotes",
        "Rhynchospora_colorata",
        "Rhynchospora_ciliata",
        "Rhynchospora_corymbosa",
        "Rhynchospora_nervosa"]
nmodels=len(models)
species_colors={'Rhynchospora_colorata':'#75A43A','Rhynchospora_cephalotes':'#CA6627','Rhynchospora_ciliata':'#DDAD3B','Rhynchospora_corymbosa':'#7470AE','Rhynchospora_nervosa':'#5297F7','Rhynchospora_breviuscula':'#4B9C79'}

species_reps = {}
species_id = {}
allarrayslength={}
unique_species=sorted(set(shortnames))
param = np.zeros((len(unique_species),1))
for i,s in enumerate(unique_species):
    species_reps[s]=[]
    species_id[s]=i
for i,m in enumerate(models):
    newfolder = folder + "/" + m
    for j in range(1):
        filename = newfolder + "/" + parameter + "_" + str(j+1) + ".dat"
        print(filename)
        if os.path.isfile(filename):
            print('found file')
            with open(filename, 'rb') as f: onerun_param = pickle.load(f)
            #print(onerun_param)
            print(np.shape(onerun_param))
            species_reps[shortnames[i]].append(list(onerun_param))
            
            print(len(species_reps[shortnames[i]]))
            #plt.plot(onerun_param,label=shortnames[i])
            #plt.show()
            #param[species_id[shortnames[i]],j] = np.average(onerun_param[-steps:-1])
    
    file = open(regionsfiles[i])
    lines=file.readlines()
    file.close()
    sumarrays=0
    for l in lines[1:]:
        lsplit=l.strip('\n').split()
        if int(lsplit[2])==60: sumarrays=sumarrays+int(lsplit[1])-int(lsplit[0])
    allarrayslength[shortnames[i]+regionsfiles[i][-5:-4]]=sumarrays

print(allarrayslength.keys())

#print(param)
#plt.legend()
#plt.show()

print("Reading experimental results.")
file = open('samples_spacings_mean_std.txt')
lines=file.readlines()
file.close()
mean_spacing={}
std_spacing={}
for l in lines:
    a=l.strip('\n').split()
    mean_spacing[a[0]]=float(a[1])
    std_spacing[a[0]]=float(a[2])
#print(mean_spacing.keys())

print("Reading experimental results.")
expdf = pd.read_excel('Rhynchospora_meiotic_axis_length.xlsx')
#print(expdf.to_string()) 
exp_species=expdf['species'].unique().tolist()
expn=len(expdf)
#print(exp_species,expn)

file = open('Rhynchospora_genome_sizes.txt')
lines=file.readlines()
file.close()
genome_size={}
for l in lines:
    genome_size[l.split()[0]]=(float(l.split()[1])+float(l.split()[2]))/(2*1000000)
print(genome_size)
#genome_size=[470,347,509,424,491,393] # in Mb.

#print("Plotting distribution of experimental lengths.")
mean_explength={}
std_explength={}
for j,s in enumerate(exp_species):
    print(s)
    l=[]
    for i in range(expn):
        if expdf['species'][i]==s: l.append(expdf['total axis length'][i]/genome_size[s])
    print(l)
    mean_explength[s]=np.average(l)
    std_explength[s]=np.std(l)

spacing_m=[]
spacing_std=[]
param_m=[]
param_std=[]
for i,s in enumerate(unique_species):
    print(s)
    for r in range(3):
        for k in mean_spacing.keys():
            if s[13:] in k and  int(k[-1])==r+1:
                sample=k
                break
        basis=1
        if parameter=='100000loopsize': basis=0.2
        disconsider=0
        if parameter=='100000shortestdistance': disconsider=allarrayslength[s+str(r+1)]
        print('disconsider',disconsider)
        perrep_av=np.average(np.array(species_reps[s][r])*basis-disconsider,axis=0)
        perrep_std=np.std(np.array(species_reps[s][r])*basis-disconsider,axis=0)
        print("per rep ",r+1,s,perrep_av,perrep_std)
        spacing_m.append(mean_spacing[sample])
        spacing_std.append(std_spacing[sample])
        param_m.append(perrep_av)
        param_std.append(perrep_std)
        if r==0:
            plt.errorbar(perrep_av,mean_spacing[sample],xerr=perrep_std,yerr=std_spacing[sample], fmt='o', color=species_colors[s],label=s)
        else:
            plt.errorbar(perrep_av,mean_spacing[sample],xerr=perrep_std,yerr=std_spacing[sample], fmt='o', color=species_colors[s])
    species_av=np.average(np.array(species_reps[s]),axis=0)
    species_std=np.std(np.array(species_reps[s]),axis=0)
    print(species_av)
    print(np.average(species_av[:1000]),np.average(species_av[:1000])*200/1000)
    #plt.plot(species_av,label=s)
corr, _ = pearsonr(spacing_m,param_m)
print('Pearsons correlation: %.3f' % corr)
    

#plt.errorbar(sim_mean[i], exp_mean[i], xerr=[[sim_mean[i]-sim_min[i]],[sim_max[i]-sim_mean[i]]], yerr=[[exp_mean[i]-exp_min[i]],[exp_max[i]-exp_mean[i]]], fmt='o', color=species_colors[exp_species[i]],label=exp_species[i])
plt.xlabel('Simulated loop length (kb)')
plt.ylabel('Simulated spacing (kb)')
plt.legend()
plt.show()

    
spacing_m=[]
spacing_std=[]
param_m=[]
param_std=[]
for i,s in enumerate(unique_species):
    #print(s)
    for r in range(3):
        for k in mean_explength.keys():
            if s[13:] in k :
                sample=k
                break
        basis=1
        if parameter=='100000loopsize': basis=0.2
        disconsider=0
        if parameter=='100000shortestdistance': disconsider=allarrayslength[s+str(r+1)]
        #print('disconsider',disconsider)
        perrep_av=np.average(np.array(species_reps[s][r])*basis-disconsider,axis=0)
        perrep_std=np.std(np.array(species_reps[s][r])*basis-disconsider,axis=0)
        #print("per rep ",r+1,s,perrep_av,perrep_std)
        spacing_m.append(mean_explength[sample])
        spacing_std.append(std_explength[sample])
        param_m.append(perrep_av)
        param_std.append(perrep_std)
        print(sample,r,perrep_av,perrep_std,mean_explength[sample],std_explength[sample])
        if r==0:
            plt.errorbar(perrep_av,mean_explength[sample],xerr=perrep_std,yerr=std_explength[sample], fmt='o', color=species_colors[s],label=s)
        else:
            plt.errorbar(perrep_av,mean_explength[sample],xerr=perrep_std,yerr=std_explength[sample], fmt='o', color=species_colors[s])
    species_av=np.average(np.array(species_reps[s]),axis=0)
    species_std=np.std(np.array(species_reps[s]),axis=0)
    #print(species_av)
    #print(np.average(species_av[:1000]),np.average(species_av[:1000])*200/1000)
    #plt.plot(species_av,label=s)
corr, _ = pearsonr(spacing_m,param_m)
print('Pearsons correlation: %.3f' % corr)
    

#plt.errorbar(sim_mean[i], exp_mean[i], xerr=[[sim_mean[i]-sim_min[i]],[sim_max[i]-sim_mean[i]]], yerr=[[exp_mean[i]-exp_min[i]],[exp_max[i]-exp_mean[i]]], fmt='o', color=species_colors[exp_species[i]],label=exp_species[i])
plt.xlabel('Simulated loop length (kb)')
plt.ylabel('Length of measured chromosomes (\u03bcm/Mb)')
plt.legend()
plt.show()





### color codes
# "YlGn" for yellow-green
# "GnBu" for green to blue
# "OrRd" for orange to red
