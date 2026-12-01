# to run a polymer simulation
python holo_regions6_loops3.py Nbeads(75000) inputfolder_equilibrationwithoutloops_Rbreviuscula.hap1.chr_regions_rep1_censel19/block100000.dat leI(0) leII(500) lfI(0) lfII(300) outputfolder_Rbreviuscula.hap1.chr_rep1_censel19_loops_leII500_lfII300/ > output.log &

# to run just the 1D loop extrusion simulation (prophet)
python prophet_holo_regions6_loops2_short.py Nbeads(75000) sampleinputfolder_withcentromeresandregionsfiles leI(0) leII(500) lfI(0) lfII(500) outputfolder_sample_loops_prophet_500le_500lf_block_rep3_1/ run(1) keyword(block/anchor) > output.log &
