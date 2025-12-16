import sys

in_file = sys.argv[1]
out_path = sys.argv[2]
chroms_file = sys.argv[3]

prev_gene_name = False
prev_exon_number = False

seen_chroms = []

with open(in_file, "r") as f:
    lines = f.read().rstrip("\n").split("\n")
    for idx,line in enumerate(lines):
        if line.startswith(">"):
            gene = line.split(">")[1].split("::")[0]
            gene_name = gene.split("&")[0]
            transcript_id = gene.split("&")[1]
            exon_number = int(gene.split("&")[2])
            chrom = line.split(">")[1].split("::")[1].split(":")[0]
            if prev_gene_name:
                if gene_name == prev_gene_name and transcript_id == prev_transcript:
                    if exon_number > prev_exon_number:
                        sequence += lines[idx+1]
                    else:
                            print("Error wrong order: ",gene_name,transcript_id)
                            break
                else:
                    if chrom in seen_chroms:
                        with open(f'{out_path}{chrom}_sequence_cds.fasta',"a+") as o:
                            o.write(f'>{prev_gene_name}__{prev_transcript}\n{sequence}\n')
                        o.close()
                    else:
                        with open(f'{out_path}{chrom}_sequence_cds.fasta',"w") as o:
                            o.write(f'>{prev_gene_name}__{prev_transcript}\n{sequence}\n')
                        o.close()
                        seen_chroms.append(chrom)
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

with open(chroms_file,"w") as o:
    o.write("\n".join(seen_chroms))
o.close()