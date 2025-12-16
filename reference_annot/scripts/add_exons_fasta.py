import sys

in_file = sys.argv[1]
out_file = sys.argv[2]

prev_gene_name = False
prev_exon_number = False

with open(out_file, "w") as o:
	with open(in_file, "r") as f:
		lines = f.read().rstrip("\n").split("\n")
		for idx,line in enumerate(lines):
			if line.startswith(">"):
				gene = line.split(">")[1].split("::")[0]
				gene_name = gene.split("&")[0]
				transcript_id = gene.split("&")[1]
				exon_number = int(gene.split("&")[2])
				if prev_gene_name:
					if gene_name == prev_gene_name and transcript_id == prev_transcript:
						if exon_number > prev_exon_number:
							sequence += lines[idx+1]
						else:
							print("Error wrong order: ",gene_name,transcript_id)
							break
					else:
						o.write(f'>{prev_gene_name}__{prev_transcript}\n{sequence}\n')
						sequence = lines[idx+1]
						prev_gene_name = gene_name
						prev_exon_number = exon_number
						prev_transcript = transcript_id
				else:
					sequence = lines[idx+1]
				prev_gene_name = gene_name
				prev_exon_number = exon_number
				prev_transcript = transcript_id

	f.close()
o.close()
