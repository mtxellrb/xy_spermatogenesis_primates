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

def get_fasta_hit(out_file_blast_parsed,cds_subset,cand_orth,fasta_hit,cand_excl):
	inputs = [out_file_blast_parsed,cds_subset]
	outputs = [fasta_hit,cand_orth]
	options = {"account":"primatescrna","memory": "1g","walltime":"00:30:00"}
	spec='''

	python ../scripts/get_cds_blast_hit_genes_orth.py {} {} {} {} {}
	touch {}

    '''.format(out_file_blast_parsed,cds_subset,fasta_hit,cand_orth,cand_excl,cand_excl)

	return inputs,outputs,options,spec

def get_fasta_reciprocal_hit(out_file_blast_parsed,cds_subset,cand_orth,fasta_hit,cand_excl,gene_annot_target,gene_annot_query):
        inputs = [out_file_blast_parsed,cds_subset,gene_annot_target,gene_annot_query]
        outputs = [fasta_hit,cand_orth]
        options = {"account":"primatescrna","memory": "50g","walltime":"07:00:00"}
        spec='''

		python ../scripts/get_cds_recipr_blast_hit_genes_orth_chroms_v2.py {} {} {} {} {} {} {}

        '''.format(out_file_blast_parsed,cds_subset,fasta_hit,cand_orth,cand_excl,gene_annot_target,gene_annot_query)

        return inputs,outputs,options,spec

def run_blast(db_file, query_file, out_file):
        inputs = [query_file,db_file+".ndb"]
        outputs = [out_file]
        options = {"account":"primatescrna","memory": "50g","walltime":"48:00:00"}
        spec='''

        blastn -db {} -query {} -out {}
	
        '''.format(db_file, query_file, out_file)

        return inputs,outputs,options,spec

def parse_blast(in_file,out_file): 
        inputs = [in_file]
        outputs = [out_file]
        options = {"account":"primatescrna","memory": "100g","walltime":"00:30:00"}
        spec='''

		python ../scripts/parse_blast_out_orth.py {} {}	

        '''.format(in_file,out_file)

        return inputs,outputs,options,spec

def parse_sec_blast(in_file,out_file): 
        inputs = [in_file]
        outputs = [out_file]
        options = {"account":"primatescrna","memory": "250g","walltime":"01:00:00"}
        spec='''

		python ../scripts/parse_secondary_blast_out_orth.py {} {}	

        '''.format(in_file,out_file)

        return inputs,outputs,options,spec

def parse_best_recipr_hit(in_file,out_file): 
	inputs = [in_file]
	outputs = [out_file]
	options = {"account":"primatescrna","memory": "10g","walltime":"00:30:00"}
	spec='''

	python ../scripts/parse_best_hit.py {} {}	

	'''.format(in_file,out_file)

	return inputs,outputs,options,spec

def filter_orth(in_file,out_file):
	inputs = [in_file]
	outputs = [out_file]
	options = {"account":"primatescrna","memory": "10g","walltime":"05:00:00"}
	spec='''

	python ../scripts/filter_orth.py {} {}

	'''.format(in_file,out_file)

	return inputs,outputs,options,spec

def merge_orth_sps(sps_out_files_list,sps_out_files,species_concat,sp_ref,file_ampl_mc_x,file_ampl_mc_y,gene_file_sps):
	inputs = sps_out_files_list + [file_ampl_mc_x,file_ampl_mc_y]
	outputs = [gene_file_sps]
	options = {"account":"primatescrna","walltime":"00:30:00"}
	spec='''

	python ../scripts/aggregate_orth_ampl_species.py {} {} {} {} {} {}

	'''.format(sps_out_files,species_concat,sp_ref,file_ampl_mc_x,file_ampl_mc_y,gene_file_sps)

	return inputs,outputs,options,spec

def get_missing_hits(cand_orth_parsed,primary_blast_parsed,cand_orth_missing):
	inputs = [cand_orth_parsed,primary_blast_parsed]
	outputs = [cand_orth_missing]
	options = {"account":"primatescrna","walltime":"00:30:00"}
	spec='''

	python ../scripts/add_genes_missing.py {} {} {}

	'''.format(cand_orth_parsed,primary_blast_parsed,cand_orth_missing)

	return inputs,outputs,options,spec

def  get_gene_annot(gene_annot_original,gene_file_orth,sp,gene_annot_orth):
	inputs = [gene_annot_original,gene_file_orth]
	outputs = [gene_annot_orth]
	options = {"account":"primatescrna","walltime":"02:00:00","memory": "10g"}
	spec='''

	python ../scripts/make_annotations.py {} {} {} {}

	'''.format(gene_annot_original,gene_file_orth,sp,gene_annot_orth)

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

sps = ["macaque","chimpanzee","bonobo"]

genes_multicopy_amplicon = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/t2t_apes/multicopy_x_genes.tsv' 

sps_out_dict = {}
sps_out_missing_dict = {}

for sp in ["human"]:

    position_files_dict = {}

    gene_annot_original = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/t2t/genomic.gtf'
    in_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp}/ref_data/'

    chroms_file = f'{in_path}chrom_names.tsv'
    df_chroms = pd.read_csv(chroms_file,sep="\t",names=["chrom_name"])

    for chrom in df_chroms["chrom_name"]:

        for sp_comp in sps:
            
            sps_ref = sps_ref_dict[sp_comp]
            out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp}/BLAST/out/'

            if sp == sp_comp:
                continue
				
            # primary blast
            out_path = f'{out_path}ref_data/' 
            out_path_blast = f'{out_path}{sp_comp}/{chrom}/'
            if not os.path.exists(out_path_blast):
                os.makedirs(out_path_blast)
				
            db_file = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp_comp}/ref_data/genes_subset_cds.db' 
            out_file_blast = f'{out_path_blast}primary_blast_{sp_comp}_cds.txt'
            cds_genes_fasta = f'{in_path}chroms/{chrom}_sequence_cds.fasta'

            gwf.target_from_template(f'primary_blast_{sp}_{sp_comp}_cds_{chrom}',
                run_blast(db_file, cds_genes_fasta, out_file_blast))

            # parse output blast
            out_file_blast = f'{out_path_blast}primary_blast_{sp_comp}_cds.txt'
            out_file_blast_parsed = f'{out_path_blast}primary_blast_{sp_comp}_parsed_cds.txt'
					
            gwf.target_from_template(f'parse_primary_blast_{sp}_{sp_comp}_cds_{chrom}',
                parse_blast(out_file_blast,out_file_blast_parsed))
					
            # get best hit
            cand_orth = f'{out_path_blast}best_hit_{sp_comp}_cds.tsv'
            cand_orth_excl = f'{out_path_blast}best_hit_{sp_comp}_cds_excl.tsv'
            fasta_hit = f'{out_path_blast}best_hit_{sp_comp}_cds.fasta'
            cds_genes_fasta = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp_comp}/ref_data/sequence_cds.fasta'
			
            gwf.target_from_template(f'get_fasta_hit_{sp}_{sp_comp}_cds_{chrom}',
                get_fasta_hit(out_file_blast_parsed,cds_genes_fasta,cand_orth,fasta_hit,cand_orth_excl))

            # secondary blast
            db_file = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp}/ref_data/genes_subset_cds.db'
            out_file_blast = f'{out_path_blast}secondary_blast_{sp_comp}_cds.txt'
				
            gwf.target_from_template(f'secondary_blast_{sp}_{sp_comp}_cds_{chrom}',
                run_blast(db_file, fasta_hit, out_file_blast))

            # parse secondary blast
            out_file_blast_parsed = f'{out_path_blast}secondary_blast_{sp_comp}_parsed_cds.txt'
				
            gwf.target_from_template(f'parse_secondary_blast_{sp}_{sp_comp}_cds_{chrom}',
                parse_sec_blast(out_file_blast,out_file_blast_parsed))
					
			# check secondary blast. Get reciprocal best hit
            out_file_blast_parsed = f'{out_path_blast}secondary_blast_{sp_comp}_parsed_cds.txt'
            cand_orth = f'{out_path_blast}reciprocal_best_hit_{sp_comp}_cds.tsv'
            cand_orth_excl = f'{out_path_blast}reciprocal_best_hit_{sp_comp}_cds_excl.tsv'
            fasta_hit = f'{out_path_blast}reciprocal_best_hit_{sp_comp}_cds.fasta'
            cds_genes_fasta = f'{in_path}chroms/{chrom}_sequence_cds.fasta'
				
            gene_annot_target = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/t2t/genes_chroms.tsv'
            if sp_comp == "macaque":
                gene_annot_query = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp_comp}/ref/{sps_ref}/genes_chroms.tsv'
            else:
                gene_annot_query = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp_comp}/ref/t2t/genes_chroms.tsv'

            gwf.target_from_template(f'get_fasta_reciprocal_hit_{sp}_{sp_comp}_cds_{chrom}',
                get_fasta_reciprocal_hit(out_file_blast_parsed,cds_genes_fasta,cand_orth,fasta_hit,cand_orth_excl,gene_annot_target,gene_annot_query))

			# Parse best hit to deal with multiple hits
            cand_orth_parsed = f'{out_path_blast}reciprocal_best_hit_{sp_comp}_cds_parsed.tsv'

            gwf.target_from_template(f'parse_best_hit_{sp}_{sp_comp}_{chrom}',
                parse_best_recipr_hit(cand_orth,cand_orth_parsed))

            if not sp_comp in list(sps_out_dict.keys()):
                sps_out_dict[sp_comp] = []
            sps_out_dict[sp_comp].append(cand_orth_parsed)

			# Get genes with the same name that have been lost in the secondary blast
            cand_orth_missing = f'{out_path_blast}reciprocal_best_hit_{sp_comp}_missing.tsv'
            primary_blast_parsed = f'{out_path_blast}best_hit_{sp_comp}_cds.tsv'

            if not sp_comp in list(sps_out_missing_dict.keys()):
                sps_out_missing_dict[sp_comp] = []
            sps_out_missing_dict[sp_comp].append(cand_orth_missing)

            gwf.target_from_template(f'get_missing_genes_{sp}_{sp_comp}_{chrom}',
                get_missing_hits(cand_orth_parsed,primary_blast_parsed,cand_orth_missing))


for sp_ref in ["human"]:

	sps_out_files = []
	species_concat = []

	for sps,genes in sps_out_dict.items():

		results_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp}/orth_genes/'

		if not os.path.exists(results_path):
			os.makedirs(results_path)

		# Concat best reciprocal genes and missing genes

		genes_missing = sps_out_missing_dict[sps]
		genes_to_concat = genes + genes_missing

		concat_results_file = f'{results_path}{sps}_{sp_ref}.tsv'

		gwf.target_from_template(f'concat_results_{sps}_{sp_ref}',
			concat_files(genes_to_concat, " ".join(genes_to_concat), concat_results_file))

		# Filter best reciprocal hits 

		concat_results_file_flt = f'{results_path}{sps}_{sp_ref}_flt.tsv'
		sps_out_files.append(concat_results_file_flt)
		species_concat.append(sps)

		gwf.target_from_template(f'filter_best_hit_{sps}_{sp_ref}',
				filter_orth(concat_results_file,concat_results_file_flt))

	file_ampl_mc_x = '/home/mtxellrb/testis_singlecell/backup/PrimaryData/t2t_apes/multicopy_x_genes.tsv'
	file_ampl_mc_y = '/home/mtxellrb/testis_singlecell/backup/PrimaryData/t2t_apes/multicopy_y_genes.tsv'

	gene_file_sps = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp}/orth_genes/species_merged_chimp_bon_mac.tsv'

	gwf.target_from_template(f'get_orth_genes_merged',
		merge_orth_sps(sps_out_files,",".join(sps_out_files),",".join(species_concat),sp_ref,file_ampl_mc_x,file_ampl_mc_y,gene_file_sps))


sps = ["macaque","chimpanzee","bonobo","human"]

for sp in sps:

    for sp_ref in ["human"]:
	
        gene_annot_original = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/t2t/genomic.gtf'
        if sp == "macaque":
            gene_annot_original = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/Mmul_10/genomic.gtf'
        gene_file_orth = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/{sp_ref}/orth_genes/species_merged_chimp_bon_mac.tsv'
		
        gene_annot_orth = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/t2t/gene_annot_orth_{sp_ref}_mc_ampl_orth_chimp_bon_mac.gtf'
        if sp == "macaque":
            gene_annot_orth = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/Mmul_10/gene_annot_orth_{sp_ref}_mc_ampl_orth_chimp_bon_mac.gtf'

        gwf.target_from_template(f'get_gene_annot_orth_mc_ampl_{sp}_{sp_ref}',
            get_gene_annot(gene_annot_original,gene_file_orth,sp,gene_annot_orth))

