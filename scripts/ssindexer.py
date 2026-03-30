#!/usr/bin/python3

"""
Create a ssindex file
"""

import json
import sys

with open(sys.argv[1], 'r') as fp:
	
	ssindex = {}
	for i, line in enumerate(fp.readlines()):
		line = line.rstrip()
		
		info = line.split()
		
		aa = info[3]
		ss = info[4]
		ssid = ss+info[5]
		
		if ssid not in ssindex:
			ssindex[ssid] = [i,aa]
			continue
		else:
			ssindex[ssid][1]+= aa
		

print(json.dumps(ssindex,indent=2))