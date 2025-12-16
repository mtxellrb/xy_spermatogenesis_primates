import sys
from Bio import SeqIO
import re
import numpy as np
import pandas as pd

in_file_1 = sys.argv[1] # blast hit
in_file_2 = sys.argv[2] # cds
out_file_1 = sys.argv[3] # fasta out
out_file_2 = sys.argv[4] # candidate orthologous genes 
out_file_3 = sys.argv[5] # excl candidate orthologous genes 

gene_annot_target = sys.argv[6]
gene_annot_query = sys.argv[7]

gene_to_chrom_target_dict = {}
gene_to_chrom_query_dict = {}

df_gene_chrom_target = pd.read_csv(gene_annot_target,sep="\t")
for idx,gene_id in enumerate(df_gene_chrom_target["gene_id"]):
	chrom = df_gene_chrom_target["chrom_name"][idx]
	gene_to_chrom_target_dict[gene_id] = chrom

df_gene_chrom_target = pd.read_csv(gene_annot_query,sep="\t")
for idx,gene_id in enumerate(df_gene_chrom_target["gene_id"]):
	chrom = df_gene_chrom_target["chrom_name"][idx]
	gene_to_chrom_query_dict[gene_id] = chrom

genes_blast_dict = {}
genes_blast_len_dict = {}
expected_target_dict = {}

with open(in_file_1, "r") as f:
	lines = f.read().rstrip("\n").split("\n")
	if len(lines) >= 1:
		for idx,line in enumerate(lines):
			elems = line.split("\t")
			query_gene = elems[0]
			if re.search("amplicon",query_gene):
				query_gene = query_gene.split("_")[0]
			target_gene = elems[1]
			if re.search("amplicon",target_gene):
				target_gene = target_gene.split("_")[0]
			expected_target = elems[2]
			if not query_gene in list(expected_target_dict.keys()):
				expected_target_dict[query_gene] = []
			expected_target_dict[query_gene].append(expected_target)	
			# get porportion of query seq that hits. Keep only hits > 0.5.
			prop_length_hit = float(elems[-2])/float(elems[3])
			if target_gene != query_gene and prop_length_hit <= 0.2:
				continue
			if query_gene == "Null" or query_gene == "None":
				continue
			target_gene_name = "-".join(target_gene.split("_"))
			query_gene_name = "-".join(query_gene.split("_"))
			try:
				chrom_target = gene_to_chrom_target_dict[target_gene_name] 
				chrom_query = gene_to_chrom_query_dict[query_gene_name]
			except:
				continue
			if (chrom_target == "X" and chrom_query != "X") or (chrom_target == "Y" and chrom_query != "Y"):
				continue
			ident = float(elems[-1])
			if not query_gene in list(genes_blast_dict.keys()):
				genes_blast_dict[query_gene] = {}
				genes_blast_len_dict[query_gene] = {}
			genes_blast_dict[query_gene][target_gene] = ident
			genes_blast_len_dict[query_gene][target_gene] = prop_length_hit 
	f.close()

genes_to_keep = {}

with open(out_file_2,"w") as o:
	with open(out_file_3, "w") as o2:
		for query_gene in list(genes_blast_dict.keys()):
			gene_dict = genes_blast_dict[query_gene]	
			gene_len_dict = genes_blast_len_dict[query_gene]	
			max_ident = np.max(list(gene_dict.values()))
			max_len = np.max(list(gene_len_dict.values()))
			best_hit_found = False
			for gene,ident in gene_dict.items():
				if gene == query_gene:
					genes_to_keep[query_gene] = []
					length = gene_len_dict[gene]
					o.write(query_gene + "\t" + gene + "\t" + str(ident) + "\t" + str(length) + "\n")
					best_hit_found = True
					genes_to_keep[query_gene].append(gene)
			if best_hit_found:
				continue
			for gene,ident in gene_dict.items():
				gene = gene.split("_")[0]
				if ident == max_ident:
					if not query_gene in list(genes_to_keep.keys()):
						genes_to_keep[query_gene] = []
					genes_to_keep[query_gene].append(gene)
			if len(np.unique(genes_to_keep[query_gene])) > 1:
				cand_genes = np.unique(genes_to_keep[query_gene])
				genes_to_keep[query_gene] = []
				for gene in cand_genes: 
					length = gene_len_dict[gene]
					if gene == query_gene:
						o.write(query_gene + "\t" + gene + "\t" + str(max_ident) + "\t" + str(length) + "\n")
						genes_to_keep[query_gene].append(gene)
					elif gene_len_dict[gene] == max_len:
						o.write(query_gene + "\t" + gene + "\t" + str(max_ident) + "\t" + str(length) + "\n")
						genes_to_keep[query_gene].append(gene)
					else:
						o2.write(query_gene + "\t" + gene + "\t" + str(max_ident) + "\t" + str(length) + "\n")
			elif len(np.unique(genes_to_keep[query_gene])) == 1:
				for gene in np.unique(genes_to_keep[query_gene]):
					length = gene_len_dict[gene]
					o.write(query_gene + "\t" + gene + "\t" + str(max_ident) + "\t" + str(length) + "\n")

with open(out_file_1, "w") as o:
	with open(in_file_2, "r") as f:
		for record in SeqIO.parse(f, "fasta"):
			for query_gene,genes in genes_to_keep.items():
				if record.id.split("__")[0] in genes:
					o.write(f'>{record.id}_{gene}\n{record.seq}\n')
	f.close()
o.close()
