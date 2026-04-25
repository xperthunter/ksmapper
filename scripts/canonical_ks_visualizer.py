#!/usr/bin/python3

"""
Script to visualize a helix lattice with knobs 
Only considering 2:1+1
"""

import json
import sys

from helix_lattice2 import draw_helix_lattice_matplotlib

with open(sys.argv[1], 'r') as fp:
	canonical_ks = json.load(fp)

with open(sys.argv[2], 'r') as fp:
	ssindex = json.load(fp)

helix = sys.argv[3]

filtered_ks = []
for ks in canonical_ks:
	if ks["clique"]["socket"][0]["ss"] == helix:
		new = {
			"socket": [],
			"knob": int(ks["clique"]["knob"]["index"]),
			"knob_aa": ks["clique"]["knob"]["aa"],
			"color": "#9467bd",
			"draw_triangle": False,
			"draw_connector": False
		}
		sock = [
			int(ks["clique"]["socket"][0]["index"]),
			int(ks["clique"]["socket"][1]["index"]),
			int(ks["clique"]["socket"][2]["index"]),
		]
		
		sock = sorted(sock)
		new["socket"] = sock
		
		filtered_ks.append(new)

print(json.dumps(filtered_ks,indent=2))
print(len(filtered_ks))

seq = ssindex[helix][1]

print(seq)
print(ssindex[helix][0], ssindex[helix][0]+len(seq))

resids_list = list(range(int(ssindex[helix][0]), int(ssindex[helix][0])+len(seq)+1))
aa_map = {int(rid): aa for rid, aa in zip(resids_list, seq)}

for ks in filtered_ks:
	if ks["knob_aa"] not in aa_map:
		aa_map[ks["knob"]] = ks["knob_aa"]

print(json.dumps(resids_list,indent=2))
print(json.dumps(aa_map,indent=2))

draw_helix_lattice_matplotlib(
	resids_list,
	aa_map=aa_map,
	sockets=filtered_ks,
	out_path="helix_id_lattice2.png"
)
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	
	