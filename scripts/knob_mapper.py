#!/usr/bin/python3

"""
Script to figure out knob in each knob socket
Import `newann` file.
"""

import json
import math
import sys

from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1 as three_to_one
import numpy as np	

def ks_definer_via_geom(clique_info, pdb):
	
	angles = []
	for i, ri in enumerate(clique_info):
		angles.append([])
		for j, rj in enumerate(clique_info):
			if i == j: continue
			rj = clique_info[j]
			
			dot = np.dot(np.array(ri["dir"]), np.array(rj["dir"]))
			angle = math.degrees(math.acos(dot))
			angles[i].append(angle)
	
	angles = np.array(angles)
	summ = np.sum(angles, axis=1)
	knob_index = clique_info[np.argmax(summ)]["index"]
	
	new_clique = {
		"socket": [r for r in clique_info if r["index"] != knob_index],
		"knob":   clique_info[np.argmax(summ)],
	}
	
	return new_clique	
	


def ks_definer_via_ssindex(clique_info):
	ssids = dict()
	for res in clique_info:
		if res["ss"] not in ssids:
			ssids[res["ss"]] = 1
		else:
			ssids[res["ss"]] += 1
	
	if len(ssids) != 2: return clique_info
	
	ssids = {k:v for k,v in sorted(ssids.items(), key=lambda item: item[1], reverse=True)}
	
	socket = list(ssids.keys())[0]
	knob   = list(ssids.keys())[1]
	
	new_clique = {
		"socket": [],
		"knob":   {},
	}
	for res in clique_info:
		if res["ss"] == socket:
			new_clique["socket"].append(res)
		else:
			new_clique["knob"] = res
	
	return new_clique


parser = PDBParser(PERMISSIVE=1)
structure = parser.get_structure("test", sys.argv[2])

with open(sys.argv[1], 'r') as fp:
	
	knobsockets = []
	knobsocket = dict()
	knobsocket = {
		"size": None,
		"ssinfo": None,
		"clique_type": None,
		"clique": []
	}
	for line in fp.readlines():
		line = line.rstrip()
		
		if " 2:1+1 " not in line: continue
		ks = knobsocket.copy()
		
		info = line.split()
		ks["size"] = int(info[0])
		ks["ssinfo"] = info[1]
		ks["clique_type"] = info[3]
		coords = []
		masses = []
				
		content = []
		size = int(info[0])
		for i in range(0,size):
			res_info = dict()
			res_info["aa"] = info[5+i]
			res_info["ss"] = info[5+i+2*size]
			res_info["chain"] = info[5+i+3*size]
			res_info["index"] = int(info[5+i+4*size])
			
			assert(res_info["aa"] == three_to_one[structure[0]["A"][res_info["index"]].get_resname()])
			
			for atom in structure[0]["A"][res_info["index"]].get_atoms():
				if atom.get_name() in ["N", "CA", "C", "O"]: continue
				
				coords.append(atom.get_coord())
				masses.append(atom.mass)
			
			content.append(res_info)
		
		coords = np.array(coords)
		masses = np.array(masses)
		
		ks["com"] = np.average(coords, axis=0, weights=masses)
		
		for i,c in enumerate(content):
			ca = structure[0]["A"][c["index"]]["CA"].get_coord()
			direction = ks["com"] - ca
			direction = np.array(direction)
			direction = direction / np.linalg.norm(direction)
			content[i]["dir"] = list(np.array(direction))
		
		ks["clique"] = content
		ks["com"] = list(ks["com"])
		knobsockets.append(ks)

organized_cliques = []
unorganized_cliques = []
for ks in knobsockets:
	if ks["clique_type"] == "2:1+1":
		new_ks = ks_definer_via_geom(ks["clique"], structure)
		if "knob" in new_ks:
			ks["clique"] = new_ks
			organized_cliques.append(ks)
		else:
			unorganized_cliques.append(ks)

with open("ks_canonical.json", "w") as fp:
	json.dump(organized_cliques, fp, indent=2)

print(json.dumps(organized_cliques,indent=2))

print(f"cliques with ks ordering: {len(organized_cliques)}")
print(f"cliques without ks ordering: {len(unorganized_cliques)}")











































