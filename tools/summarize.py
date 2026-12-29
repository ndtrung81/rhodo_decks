#!/usr/bin/env python3
"""Mean ns/day of every repeated (final) timing. Usage: summarize.py runs/bench/out.*/summary.txt"""
import re, sys
from collections import defaultdict
runs = defaultdict(list)
for f in sys.argv[1:]:
    for l in open(f):
        m = re.match(r'(\w+)_r\d+ ', l)
        v = re.search(r'= ([\d.]+) ns/day|averaging ([\d.]+) ns/day|Performance:\s+([\d.]+)|^\w+_r\d+ ([\d.]+)(?: T=|$)', l)
        if m and v: runs[m[1]].append(float(next(x for x in v.groups() if x)))
print('| Run | ns/day | Each run |\n|---|---:|---|')
for k, v in sorted(runs.items(), key=lambda t: -sum(t[1])/len(t[1])): print(f'| `{k}` | {sum(v)/len(v):.1f} | {" / ".join(f"{x:.1f}" for x in v)} |')
