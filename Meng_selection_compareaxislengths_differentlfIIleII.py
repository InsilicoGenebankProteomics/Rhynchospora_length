import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr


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
exp_mean=[]
exp_max=[]
exp_min=[]
for j,s in enumerate(exp_species):
    print(s)
    l=[]
    for i in range(expn):
        if expdf['species'][i]==s: l.append(expdf['total axis length'][i]/genome_size[s])
    print(l)
    exp_mean.append(sum(l)/len(l))
    exp_max.append(max(l))
    exp_min.append(min(l))
    #plt.hist(l,alpha=0.5,label=s)
#plt.legend()
#plt.show()

colors=['#ef476f','#f78c6b','#ffd166','#06d6a0','#118ab2','green','red']
print("Readin simulation results.")
file = open('varyingleIIlfII_axislength.txt')
lines=file.readlines()
file.close()
labels={'leII1000_lfII500_axislengthc.txt':'1000 loop extruders & 50,000 steps lifetime',
        'leII750_lfII500_axislengthc.txt':'750 loop extruders & 50,000 steps lifetime',
        'leII500_lfII250_axislengthc.txt':'500 loop extruders & 25,000 steps lifetime',
        'leII500_lfII375_axislengthc.txt':'500 loop extruders & 37,500 steps lifetime',
        'allsims_lengthw2.txt':'500 loop extruders & 50,000 steps lifetime',
        'allsims_centromerelength.txt':'Piotr experimental:simulated',
        'leII2500_lfII100_axislength.txt':'2500 loop extruders & 10,000 steps lifetime',
        '2500le_100lf_block_centromereaxislength.txt': 'block - 2500 loop extruders & 10,000 steps lifetime',
        '500le_500lf_block_centromereaxislength.txt': 'experimental:simulated'}
species_colors={'Rhynchospora_colorata':'#75A43A','Rhynchospora_cephalotes':'#CA6627','Rhynchospora_ciliata':'#DDAD3B','Rhynchospora_corymbosa':'#7470AE','Rhynchospora_nervosa':'#5297F7','Rhynchospora_breviuscula':'#4B9C79'}
for t,f in enumerate(lines):
    f=f.rstrip('\n')
    file = open(f)
    lines=file.readlines()
    file.close()
    sim = []
    simaxislength = []
    for l in lines:
        print(l)
        sim.append(l.split()[0])
        simaxislength.append(float(l.split()[1]))
    nsim=len(sim)
    print(f)

    print("Searching match of experimented and simulated species.")
    sim_mean=[]
    sim_max=[]
    sim_min=[]
    found_sim=[False]*len(exp_species)
    for j,s in enumerate(exp_species):
        print(s)
        sshort=s.split('_')[1]
        l=[]
        for i in range(nsim):
            #print(simdf['sample'][i])
            if sshort in sim[i]:
                found_sim[j]=True
                l.append(simaxislength[i]/(15*1000))
        print(found_sim[j])
        if found_sim[j]:
            sim_mean.append(sum(l)/len(l))
            sim_max.append(max(l))
            sim_min.append(min(l))

    exp_mean = [s for j,s in enumerate(exp_mean) if found_sim[j]]
    exp_species = [s for j,s in enumerate(exp_species) if found_sim[j]]
    exp_min = [s for j,s in enumerate(exp_min) if found_sim[j]]
    exp_max = [s for j,s in enumerate(exp_max) if found_sim[j]]
    # Compute slope (B1) and intercept (B0)
    x=sim_mean
    x_mean=np.mean(x)
    y=exp_mean
    y_mean=np.mean(y)
    B1 = np.sum((x - x_mean) * (y - y_mean)) / np.sum((x - x_mean) ** 2)
    B0 = y_mean - B1 * x_mean
    print('Slope',B1)
    print('Intercept',B0)


    print("Plot exp length against sim length.")
    corr, _ = pearsonr(sim_mean,exp_mean)
    print('Pearsons correlation: %.3f' % corr)
    fig, ax = plt.subplots()
    for i in range(len(exp_species)):
        print(exp_species[i],exp_mean[i],exp_min[i],exp_max[i],sim_mean[i],sim_min[i],sim_max[i])
        plt.errorbar(sim_mean[i], exp_mean[i], xerr=[[sim_mean[i]-sim_min[i]],[sim_max[i]-sim_mean[i]]], yerr=[[exp_mean[i]-exp_min[i]],[exp_max[i]-exp_mean[i]]], fmt='o', color=species_colors[exp_species[i]],label=exp_species[i])
    ax.axline((0, B0), slope=B1, color='black', label=labels[f])

    ax.axline((0, 0), slope=1., linestyle='--', color='black', label='1:1 line')

    plt.xlim(0.08,0.41)
    plt.ylim(0.08,0.41)
    plt.legend(loc='lower right')
    plt.xlabel('Length of simulated chromosomes (\u03bcm/Mb)')
    plt.ylabel('Length of measured chromosomes (\u03bcm/Mb)')
    plt.show()

    with open('simulation_results.csv') as file:
        sim_results = pd.read_csv(file)

    print(sim_results['loop_length'])
    print("Searching match of experimented and simulated species.")
    ll_mean=[]
    ll_max=[]
    ll_min=[]
    found_sim=[False]*len(exp_species)
    for j,s in enumerate(exp_species):
        print(s)
        sshort=s.split('_')[1]
        ll=[]
        for i in range(len(sim_results)):
            #print(simdf['sample'][i])
            if sshort in sim_results['sample'][i]:
                found_sim[j]=True
                ll.append(sim_results['loop_length'][i])
        print(found_sim[j])
        if found_sim[j]:
            ll_mean.append(sum(ll)/len(ll))
            ll_max.append(max(ll))
            ll_min.append(min(ll))

    print("Plot exp length against simulated loop length.")
    corr, _ = pearsonr(ll_mean,exp_mean)
    print('Pearsons correlation: %.3f' % corr)
    fig, ax = plt.subplots()
    for i in range(len(exp_species)):
        #print(exp_species[i],exp_mean[i],exp_min[i],exp_max[i],sim_mean[i],sim_min[i],sim_max[i])
        plt.errorbar(ll_mean[i], exp_mean[i], xerr=[[ll_mean[i]-ll_min[i]],[ll_max[i]-ll_mean[i]]], yerr=[[exp_mean[i]-exp_min[i]],[exp_max[i]-exp_mean[i]]], fmt='o', color=species_colors[exp_species[i]],label=exp_species[i])

    #plt.legend(loc='lower left')
    plt.xlabel('Loop length of simulated chromosomes (kbp)')
    plt.ylabel('Axis length of measured chromosomes (\u03bcm/Mb)')
    plt.show()

    print("Plot sim length against simulated loop length.")
    corr, _ = pearsonr(ll_mean,sim_mean)
    print('Pearsons correlation: %.3f' % corr)
    fig, ax = plt.subplots()
    for i in range(len(exp_species)):
        #print(exp_species[i],exp_mean[i],exp_min[i],exp_max[i],sim_mean[i],sim_min[i],sim_max[i])
        plt.errorbar(ll_mean[i], sim_mean[i], xerr=[[ll_mean[i]-ll_min[i]],[ll_max[i]-ll_mean[i]]], yerr=[[sim_mean[i]-sim_min[i]],[sim_max[i]-sim_mean[i]]], fmt='o', color=species_colors[exp_species[i]],label=exp_species[i])

    #plt.legend(loc='lower left')
    plt.xlabel('Loop length of simulated chromosomes (kbp)')
    plt.ylabel('Axis length of simulated chromosomes (\u03bcm/Mb)')
    plt.show()

