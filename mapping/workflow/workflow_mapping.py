######################################################################################
#A.SET ENVIRONMENT AND IMPORT SYS,OS
###################################################################################### 
from gwf import Workflow
import sys, os, re
import gzip
gwf = Workflow()

######################################################################################
#B.FUNCTIONS AND TEMPLATES
######################################################################################

def reference_starsolo(path_to_ref,genome_fa,gene_annotation):
	inputs = []
	outputs = [f'{path_to_ref}Log.out']
	options = {"memory": "50g","account":"primatescrna","walltime":"05:00:00"}
	spec='''

	cd {} 
	STAR  --runMode genomeGenerate --runThreadN 4 --genomeSAsparseD 3 --genomeDir {} --genomeFastaFiles {}  --sjdbGTFfile {} --genomeSAindexNbases 10	

	'''.format(path_to_ref,path_to_ref,genome_fa,gene_annotation)

	return inputs,outputs,options,spec

def mapping_starsolo_velocity(pat_to_ref, read_2, read_1, CB_whitelist, out_prefix):
	inputs = [path_to_ref+'Log.out']
	outputs = [f'{out_prefix}Log.final.out']
	options = {"memory": "70g","walltime":"72:00:00", "account":"primatescrna"}
	spec='''

		cd {} 
		STAR --genomeDir {} \
		--readFilesIn <(zcat {}) <(zcat {}) \
		--clipAdapterType CellRanger4 \
		--soloCellFilter EmptyDrops_CR \
		--soloFeatures Gene GeneFull Velocyto \
		--soloMultiMappers EM \
		--outFilterScoreMin 30 \
		--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
		--soloUMIfiltering MultiGeneUMI_CR \
		--soloUMIdedup 1MM_CR \
		--soloType CB_UMI_Simple \
		--soloCBwhitelist {} \
		--soloBarcodeReadLength 0 \ 
		--outSAMtype BAM Unsorted \
		--outSAMattributes NH HI nM AS CR UR GX GN sS sQ sM 
			
	'''.format(out_prefix, pat_to_ref, read_2, read_1, CB_whitelist)

	return inputs,outputs,options,spec

######################################################################################
#D.CODE
###################################################################################### 

path_to_barcodes_v2 = "/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/10X_barcodes/737K-august-2016.txt"
path_to_barcodes_v3 = "/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/10X_barcodes/3M-february-2018.txt"

sp_sample_dict = {
	"human":["SN111","SN052","SN011","SN007","SN142"],
	"human_cell":["fastq_14515X1","fastq_14606X1","fastq_14737X1","fastq_14737X3","fastq_14737X4","fastq_15187X1","fastq_15187X2","fastq_15221X1","fastq_15221X2","fastq_14737X2","AdultHuman_17_3","AdultHuman_17_4","AdultHuman_17_5","AdultHuman_Spermatids","AdultHuman_Spermatocytes"],
	"chimpanzee":["SN193","SN112","SN074","Carl","Carl_cell"],
	"bonobo":["SN224","SN219"],
	"macaque":["SN116","SN143"]
}
	
for sp,sample_list in sp_sample_dict.items():
	
	matrix_counts = []
	velocyto_path = []
	samples = []

	in_path = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/t2t/'
	if sp == "macaque":
		in_path = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/{sp}/ref/Mmul_10/'
	out_path = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/mapping_orth_chimp_bon_mac_lncrna/{sp}/'

	if sp == "human_cell":
		in_path = f'/home/mtxellrb/testis_singlecell/backup/PrimaryData/human/ref/t2t/'

	# input files
	genome_file = f'{in_path}genome.fa'
	gene_annotation_file = f'{in_path}gene_annot_orth_human_mc_ampl_orth_chimp_bon_mac.gtf'
	
	##########################################
	## STARsolo genome ref
	##########################################
		
	path_to_ref = f'{out_path}annotation_starsolo/'

	if not os.path.exists(path_to_ref):
		os.makedirs(path_to_ref) 

	gwf.target_from_template(f'starsolo_ref_annotation_{sp}_lncrna',
		reference_starsolo(path_to_ref,genome_file,gene_annotation_file))

	##########################################
	## STARsolo mapping
	##########################################
		
	for sample in sample_list:

		barcode_file = path_to_barcodes_v2
		if sample == "Carl" or sample == "Carl_cell": 
			barcode_file = path_to_barcodes_v3
	
		out_path_sample = f'{out_path}/{sample}/'
		path_to_ref = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/mapping_orth_chimp_bon_mac_lncrna/{sp}/annotation_starsolo/'
		
		fastq_files_R1 = open(f'{out_path_sample}path_to_fastq_R1.tsv').read().rstrip("\n").split("\n")
		fastq_files_R2 = open(f'{out_path_sample}path_to_fastq_R2.tsv').read().rstrip("\n").split("\n")
		
		sample_name = sample.split("/")[-1]

		gwf.target_from_template(f'run_starsolo_{sp}_{sample_name}_lncrna',
			mapping_starsolo_velocity(path_to_ref, " ".join(fastq_files_R2), " ".join(fastq_files_R1), barcode_file, out_path_sample))	

		if sp == "human" or sp == "human_cell":
			continue

		out_path_sample = f'{out_path}/human_ref/{sample}/'
		path_to_ref = f'/home/mtxellrb/testis_singlecell/Workspaces/mtxellrb/t2t_assemblies/mapping_orth_chimp_bon_mac_lncrna/human/annotation_starsolo/'

		if not os.path.exists(out_path_sample):
			os.makedirs(out_path_sample) 

		gwf.target_from_template(f'run_starsolo_{sp}_{sample_name}_human_ref_lncrna',
			mapping_starsolo_velocity(path_to_ref, " ".join(fastq_files_R2), " ".join(fastq_files_R1), barcode_file, out_path_sample))		

