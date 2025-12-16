#!/bin/bash

###############################
## MAPPING TO STARSOLO
###############################

path="/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/mapping_orth_chimp_bon_mac_lncrna/"

declare -A get_samples=( ["human"]="SN142 SN111 SN052 SN011 SN007" ["chimpanzee"]="Carl SN074 SN112 SN193" ["bonobo"]="SN219 SN224" ["gibbonlar"]="SN181 SN194 G2H_n_B3" ["macaque"]="SN116 SN143" ["human_cell"]="fastq_14515X1 fastq_14606X1 fastq_14737X1 fastq_14737X2 fastq_14737X3 fastq_14737X4 fastq_15187X1 fastq_15187X2 fastq_15221X1 fastq_15221X2" )

for sp in human human_cell chimpanzee bonobo macaque 
do

        for sample in ${get_samples[${sp}]}
        do
                # compress files
                gzip ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/filtered/matrix.mtx
                gzip ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/filtered/features.tsv
                gzip ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/filtered/barcodes.tsv
                # make unspliced folder
                mkdir -p ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/unspliced/
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/unspliced.mtx ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/unspliced/matrix.mtx
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/features.tsv ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/unspliced/
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/barcodes.tsv ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/unspliced/
                # make spliced folder
                mkdir -p ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/spliced/
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/spliced.mtx ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/spliced/matrix.mtx
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/features.tsv ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/spliced/
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/barcodes.tsv ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/spliced/
                # make ambiguous folder
                mkdir -p ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/ambiguous/
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/ambiguous.mtx ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/ambiguous/matrix.mtx
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/features.tsv ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/ambiguous/
                cp ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/barcodes.tsv ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/ambiguous/
                # compress all files in the new folders
                gzip ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/unspliced/*
                gzip ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/spliced/*
                gzip ${path}${sp}/human_ref/${sample}/Solo.out/Velocyto/raw/ambiguous/*
                # make folder for files to scanpy
                mkdir -p ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/raw/to_scanpy/
                cp ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/raw/UniqueAndMult-EM.mtx ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/raw/to_scanpy/matrix.mtx
                cp ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/raw/features.tsv ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/raw/to_scanpy/
                cp ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/raw/barcodes.tsv ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/raw/to_scanpy/
                gzip ${path}${sp}/human_ref/${sample}/Solo.out/GeneFull/raw/to_scanpy/*

        done
done
