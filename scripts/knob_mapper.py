#!/usr/bin/python3
"""
Script to figure out knob in each knob socket
Import `newann` file.
"""
import json
import sys

with open(sys.argv[1], 'r') as fp:
	
	for line in fp.readlines():
		line = line.rstrip()
		
		if "2:1+1" not in line: continue
		
		info = line.split()
		
		size = int(info[0])
		ssinfo = info[1]
		clique_type = info[3]
		
		content = dict()
		for i in range(0,size):
			content[i] = dict()
			content[i]["aa"] = info[5+i]
			content[i]["ss"] = info[5+i+2*size]
			content[i]["chain"] = info[5+i+3*size]
			content[i]["index"] = info[5+i+4*size]
			
			print(json.dumps(content,indent=2))
			
			sys.exit()