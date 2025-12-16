import sys
import pandas as pd

annot_file = sys.argv[1]
genes_file = sys.argv[2]
species = sys.argv[3]
out_file = sys.argv[4]

exon_coord_dict_start = {}
exon_coord_dict_end = {}

genes_mc_ampl = pd.read_csv(genes_file,sep="\t")
genes_mc_ampl = genes_mc_ampl[genes_mc_ampl["species"]==species].copy()
genes_to_exclude = genes_mc_ampl["gene_name"].tolist()

with open(out_file, "w") as o:
	with open(annot_file, "r") as f:
		lines = f.read().rstrip("\n").split("\n")
		for line in lines:
			if line.startswith("#"):
				continue
			elems = line.split("\t")
			chrom = elems[0]
			start = str(int(elems[3])-1)
			end = elems[4]
			feat = elems[2]
			if feat != "exon":
				continue
			info = elems[-1]
			gene_id = ""
			exon_num = ""
			transcript_id = ""
			for field in info.split("; "):
				if field.startswith("gene_id"):
					gene_id = field.split('"')[1]
				elif field.startswith("transcript_id"):
					transcript_id = field.split('"')[1]
				elif field.startswith("exon_number"):
					exon_num = field.split('"')[1]
			if not gene_id in genes_to_exclude:
				o.write(chrom + "\t" + start + "\t" + end + "\t" + gene_id + "&" + transcript_id + "&" + exon_num + "\n")
	f.close()
o.close()


			
			
