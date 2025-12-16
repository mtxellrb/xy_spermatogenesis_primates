#!/bin/bash

#################################
# Get fastq files
#################################

declare -A get_samples=( ["human"]="SN142 SN111 SN052 SN011 SN007" ["chimpanzee"]="Carl SN074 SN112 SN193" ["bonobo"]="SN219 SN224" ["macaque"]="SN116 SN143" )

for sp in human chimpanzee bonobo macaque
do
        for sample in ${get_samples[${sp}]}
        do
		
		mkdir -p ~/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/mapping_orth_chimp_bon_mac_lncrna/${sp}/${sample}
		find /home/mtxellrb/testis_singlecell/backup/PrimaryData/${sp}/${sample}/* -name "*fastq.gz"|grep "R1"|grep -v "/cell/"|sort > ~/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/mapping_orth_chimp_bon_mac_lncrna/${sp}/${sample}/path_to_fastq_R1.tsv
		find /home/mtxellrb/testis_singlecell/backup/PrimaryData/${sp}/${sample}/* -name "*fastq.gz"|grep "R2"|grep -v "/cell/"|sort > ~/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/mapping_orth_chimp_bon_mac_lncrna/${sp}/${sample}/path_to_fastq_R2.tsv
        done
done
