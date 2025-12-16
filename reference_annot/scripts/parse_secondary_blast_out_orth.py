import sys
import numpy as np
import re

in_file = sys.argv[1]
out_file = sys.argv[2]

dict_query = {}

with open(out_file, "w") as o:
	with open(in_file, "r") as f:
		lines = f.read().rstrip("\n").split("\n")
		for idx,line in enumerate(lines):
			if line.startswith("Query= "):
				for query_id,targets in dict_query.items():
					query = query_id.split("::")[0].split("__")[0]
					target_exp = query_id.split("::")[0].split("_")[-1]
					for target,values in targets.items():
						length_target = []
						ident = []
						length_hit = []
						for elems in values:
							length_target.append(elems[0])
							ident.append(elems[1])
							length_hit.append(elems[2])
						total_length_target = np.sum(length_target)
						mean_length_hit = np.mean(length_hit)
						mean_ident = np.mean(ident)
						o.write(query + "\t" + target + "\t" + target_exp + "\t" + str(length_query) + "\t" + str(total_length_target) + "\t" + str(mean_length_hit) + "\t" + str(mean_ident) + "\n")
						dict_query = {}
				query_id = line.split("Query= ")[1]
				if lines[idx+1].startswith("Length"):
					length_query = int(lines[idx+1].split("=")[1])
				elif lines[idx+2].startswith("Length"):
					length_query = int(lines[idx+2].split("=")[1])
					for extra_line in lines[idx+1:idx+2]:
						if len(extra_line) > 1:
							query_id = query_id+extra_line
				elif lines[idx+3].startswith("Length"):
					length_query = int(lines[idx+3].split("=")[1])
					for extra_line in lines[idx+1:idx+3]:
						if len(extra_line) > 1:
							query_id = query_id+extra_line
				elif lines[idx+4].startswith("Length"):
					length_query = int(lines[idx+4].split("=")[1])
					for extra_line in lines[idx+1:idx+4]:
						if len(extra_line) > 1:
							query_id = query_id+extra_line
				elif lines[idx+5].startswith("Length"):
					length_query = int(lines[idx+5].split("=")[1])
					for extra_line in lines[idx+1:idx+5]:
						if len(extra_line) > 1:
							query_id = query_id+extra_line
				else:
					print(lines[idx-1:idx+6])
				if not query_id in list(dict_query.keys()):
					dict_query[query_id] = {}
			elif line.startswith(">"):
				target_id = line.split(">")[1].split(" ::")[0].split("__")[0]
				if not target_id in list(dict_query[query_id].keys()):
					dict_query[query_id][target_id] = []
				length_target = int(lines[idx+1].split("=")[1])
				ident_perc = int(lines[idx+4].split("Identities = ")[1].split("(")[1].split("%")[0])
				length_hit = int(lines[idx+4].split("Identities = ")[1].split("/")[1].split(" ")[0])
				dict_query[query_id][target_id].append((length_target,ident_perc,length_hit))
		for query_id,targets in dict_query.items():		
			query = query_id.split("::")[0].split("__")[0]
			target_exp = query_id.split("::")[0].split("_")[-1]
			for target,values in targets.items():
				length_target = []
				ident = []
				length_hit = []
				for elems in values:
					length_target.append(elems[0])
					ident.append(elems[1])
				length_hit.append(elems[2])
				total_length_target = np.sum(length_target)
				mean_length_hit = np.mean(length_hit)
				mean_ident = np.mean(ident)
				o.write(query + "\t" + target + "\t" + target_exp + "\t" + str(length_query) + "\t" + str(total_length_target) + "\t" + str(mean_length_hit) + "\t" + str(mean_ident) + "\n")
	f.close()
o.close()
