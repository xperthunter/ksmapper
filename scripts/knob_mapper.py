#!/usr/bin/python3
"""
Script to figure out knob in each knob socket
Import `newann` file.
"""
import json
import sys

def ks_definer(clique_info):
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
		
		content = []
		size = int(info[0])
		for i in range(0,size):
			res_info = dict()
			res_info["aa"] = info[5+i]
			res_info["ss"] = info[5+i+2*size]
			res_info["chain"] = info[5+i+3*size]
			res_info["index"] = info[5+i+4*size]
			
			content.append(res_info)
		
		ks["clique"] = content
		
		knobsockets.append(ks)


print(len(knobsockets))
organized_cliques = []
unorganized_cliques = []
for ks in knobsockets:
	if ks["clique_type"] == "2:1+1":
		new_ks = ks_definer(ks["clique"])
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











































