import sys

positions_file = sys.argv[1]
recipr_hits_file = sys.argv[2]
out_file = sys.argv[3]

positions_dict = {}

with open(positions_file, "r") as f:
	lines = f.read().rstrip("\n").split("\n")
	for line in lines:
		elems = line.split("\t")
		gene_name = elems[-1]
		if not gene_name in list(positions_dict.keys()):
			positions_dict[gene_name] = []
		positions_dict[gene_name].append(elems[:-1])
f.close()

with open(out_file, "w") as o:
	with open(recipr_hits_file,"r") as f:
		lines = f.read().rstrip("\n").split("\n")
		for line in lines:
			elems = line.split("\t")
			gene_human = elems[1]
			gene_sps = elems[0].split("_")[0]
			ident = elems[2]
			for positions in positions_dict[gene_sps]:
				chrom = positions[0]
				start = positions[1]
				end = positions[2]
				o.write(chrom + "\t" + start + "\t" + end + "\t" + gene_human + "\t" + gene_sps + "\n")
	f.close()
o.close()
