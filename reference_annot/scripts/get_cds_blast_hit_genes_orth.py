import sys
from Bio import SeqIO
import re
import numpy as np

in_file_1 = sys.argv[1] # blast hit
in_file_2 = sys.argv[2] # cds
out_file_1 = sys.argv[3] # fasta out
out_file_2 = sys.argv[4] # candidate orthologous genes 
out_file_3 = sys.argv[5] # candidate orthologous genes excluded

genes_blast_dict = {}
genes_blast_len_dict = {}

with open(in_file_1, "r") as f:
	lines = f.read().rstrip("\n").split("\n")
	if len(lines) > 1:
		for idx,line in enumerate(lines):
			elems = line.split("\t")
			query_gene = elems[0]
			if re.search("amplicon",query_gene):
				query_gene = query_gene.split("_")[0]
			target_gene = elems[1]
			if re.search("amplicon",target_gene):
				target_gene = target_gene.split("_")[0]
			# get porportion of query seq that hits. Keep only hits > 0.5.
			prop_length_hit = float(elems[-2])/float(elems[3])
			if target_gene != query_gene and prop_length_hit <= 0.25:
				continue
			if target_gene == "None" or target_gene == "Null":
				continue
			ident = float(elems[-1])
			if not query_gene in list(genes_blast_dict.keys()):
				genes_blast_dict[query_gene] = {}
				genes_blast_len_dict[query_gene] = {}
			if target_gene in list(genes_blast_dict[query_gene].keys()):
				prev_ident = genes_blast_dict[query_gene][target_gene]
				prev_len = genes_blast_len_dict[query_gene][target_gene]
			else:
				prev_ident = 0
				prev_len = 0
			if ident > prev_ident:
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
					o.write(query_gene + "\t" + gene + "\t" + str(ident) + "\n")
					genes_to_keep[query_gene].append(gene)
					best_hit_found = True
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
					try:
						prop_len = gene_len_dict[gene]
					except:
						continue
					if gene == query_gene:
						o.write(query_gene + "\t" + gene + "\t" + str(ident) + "\n")
						genes_to_keep[query_gene].append(gene)
					elif prop_len == max_len:
						o.write(query_gene + "\t" + gene + "\t" + str(ident) + "\n")
						genes_to_keep[query_gene].append(gene)
					else:
						o2.write(query_gene + "\t" + gene + "\t" + str(ident) + "\n")
			elif len(np.unique(genes_to_keep[query_gene])) == 1:
				for gene in np.unique(genes_to_keep[query_gene]):
					o.write(query_gene + "\t" + gene + "\t" + str(ident) + "\n")


with open(out_file_1, "w") as o:
	with open(in_file_2, "r") as f:
		for record in SeqIO.parse(f, "fasta"):
			for query_gene,genes in genes_to_keep.items():
				if record.id.split("__")[0] in genes or record.id.split("_")[0] in genes:
					o.write(f'>{record.id}\n{record.seq}\n')
	f.close()
o.close()
