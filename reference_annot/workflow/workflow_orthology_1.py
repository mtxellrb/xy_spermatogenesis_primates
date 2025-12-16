######################################################################################
#A.SET ENVIRONMENT AND IMPORT SYS,OS
###################################################################################### 
from gwf import Workflow
import sys, os, re
import gzip
import pandas as pd
import numpy as np
gwf = Workflow()

######################################################################################
#B.FUNCTIONS AND TEMPLATES
######################################################################################

def concat_files(alignment_files_list,alignment_files,alignment_file_concat): 
        inputs = alignment_files_list 
        outputs = [alignment_file_concat]
        options = {"account":"primatescrna","memory": "1g","walltime":"00:30:00"}
        spec='''

		cat {} > {}

        '''.format(alignment_files,alignment_file_concat)

        return inputs,outputs,options,spec


def make_blast_db(gene_fasta, out_file):
        inputs = [gene_fasta]
        outputs = [out_file+".ndb"]
        options = {"account":"primatescrna","memory": "1g","walltime":"00:30:00"}
        spec='''

        makeblastdb -in {} -dbtype nucl -out {}

        '''.format(gene_fasta, out_file)

        return inputs,outputs,options,spec

def get_genes_fasta(genes_bed,genome_fasta,genes_fasta):
        inputs = [genes_bed,genome_fasta]
        outputs = [genes_fasta]
        options = {"account":"primatescrna","memory": "1g","walltime":"00:30:00"}
        spec='''

        bedtools getfasta -name -fi {} -bed {} > {}

        '''.format(genome_fasta,genes_bed,genes_fasta)

        return inputs,outputs,options,spec

def get_exons_bed(gene_annot, genes_exp, sps_ref, exons_bed):
        inputs = [gene_annot,genes_exp]
        outputs = [exons_bed]
        options = {"account":"primatescrna","memory": "10g","walltime":"00:30:00"}
        spec='''

		python ../scripts/get_exons_genes.py {} {} {} {}

        '''.format(gene_annot, genes_exp, sps_ref, exons_bed)

        return inputs,outputs,options,spec

def get_cds_from_exons(exons_fasta, cds_fasta):
        inputs = [exons_fasta]
        outputs = [cds_fasta]
        options = {"account":"primatescrna","memory": "10g","walltime":"00:30:00"}
        spec='''

		python ../scripts/add_exons_fasta.py {} {}

        '''.format(exons_fasta, cds_fasta)

        return inputs,outputs,options,spec

def get_cds_from_exons_chroms(exons_fasta, out_path, chroms_file):
        inputs = [exons_fasta]
        outputs = [chroms_file]
        options = {"account":"primatescrna","memory": "10g","walltime":"00:30:00"}
        spec='''

		python ../scripts/add_exons_fasta_chrom_split.py {} {} {}

        '''.format(exons_fasta, out_path, chroms_file)

        return inputs,outputs,options,spec


######################################################################################
#D.CODE
###################################################################################### 

sps_ref_dict = {
	"human":"HomSap",
	"bonobo":"PanPan",
	"chimpanzee":"PanTro",
	"macaque":"Mmul_10"
}


sps = ["human","chimpanzee","bonobo","macaque"]

genes_multicopy_amplicon = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/t2t_apes/multicopy_genes.tsv' 


for sp in sps:

	out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp}/BLAST/database/' 
	sps_ref = sps_ref_dict[sp]

	if not os.path.exists(out_path):
		os.makedirs(out_path)

	gene_annot_original = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/{sps_ref}/genomic.gtf'
	genome_fasta = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/{sps_ref}/genome.fa'
	out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp}/ref_data/' 

	if not os.path.exists(out_path):
		os.makedirs(out_path)

	# Get bed SPT expressed genes. Use exons -> CDS.

	exons_bed = f'{out_path}sequence_exons.bed'
	
	gwf.target_from_template(f'get_exons_bed_{sp}',
		get_exons_bed(gene_annot_original,genes_multicopy_amplicon,sps_ref,exons_bed))

	exons_fasta = f'{out_path}sequence_exons.fasta' 
	
	gwf.target_from_template(f'get_fasta_seq_exons_{sp}',
		get_genes_fasta(exons_bed,genome_fasta,exons_fasta))

	cds_fasta = f'{out_path}sequence_cds.fasta'
	
	gwf.target_from_template(f'get_cds_from_exons_{sp}',
		get_cds_from_exons(exons_fasta, cds_fasta))

	cds_out_path = f'{out_path}chroms/'
	if not os.path.exists(cds_out_path):
		os.makedirs(cds_out_path)

	chroms_file = f'{out_path}chrom_names.tsv'

	gwf.target_from_template(f'get_cds_from_exons_{sp}_chroms',
		get_cds_from_exons_chroms(exons_fasta, cds_out_path, chroms_file))

	# Create database 

	db_file = f'{out_path}genes_subset_cds.db'
	
	gwf.target_from_template(f'get_db_{sp}_cds',
		make_blast_db(cds_fasta, db_file))

