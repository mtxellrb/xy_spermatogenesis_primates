import sys
import numpy as np

in_file = sys.argv[1]
out_file = sys.argv[2]

ident_target_dict = {}
len_target_dict = {}
query_target_dict = {}

with open(in_file, "r") as f:
	lines = f.read().rstrip("\n").split("\n")
	for line in lines:
		elems = line.split("\t")
		gene_species = "-".join(elems[0].split("_"))
		gene_human = elems[1]
		ident = elems[2]
		prop_len = elems[3]
		if not gene_human in list(query_target_dict.keys()):
			query_target_dict[gene_human] = []
		query_target_dict[gene_human].append(gene_species)
		ident_target_dict[gene_species] = float(ident)
		len_target_dict[gene_species] = float(prop_len)
f.close()

with open(out_file, "w") as o:
	for gene_human,orth_candidates in query_target_dict.items():
		ident_list = []
		len_list = []
		top_gene_list = []
		for gene in orth_candidates:
			ident_list.append(ident_target_dict[gene])
			len_list.append(len_target_dict[gene])
		max_ident = [max(ident_list)-1,max(ident_list),max(ident_list)+1]
		max_len = max(len_list)
		top_elems = 0
		for idx,gene in enumerate(orth_candidates):
			if ident_list[idx] in max_ident: 
				top_gene_list.append(str(gene))
				top_gene = gene
				top_elems += 1
		if top_elems > 1:
			print(top_gene_list)
			seen = False
			while not seen:
				for gene in top_gene_list:
					if len_target_dict[gene] == max_len:
						ident = round(ident_target_dict[gene],2)
						prop_len = round(len_target_dict[gene],2)
						o.write(f'{gene}\t{gene_human}\t{ident}\t{prop_len}\n')
						seen = True
				if not seen:
					print("Max ident, no max len :",max_len,len_target_dict[gene],top_gene_list,gene,max_ident)
				seen = True
		else:
			ident = round(ident_target_dict[gene],2)
			prop_len = round(len_target_dict[gene],2)
			o.write(f'{gene}\t{gene_human}\t{ident}\t{prop_len}\n')
o.close()
