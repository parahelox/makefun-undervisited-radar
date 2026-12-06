from json import*
import math
import os
rows = []
s=1
for line in load(open('/input/'+os.listdir('/input/')[0]))['games']:
    line,*a,g,p,w,i,a=line.values()
    if (n:=len(items:=[math.log2(value/2500) for value in a if value]))*all(items[start-1]+2>items[start] for start in range(n)):
        total = sum((start-(n - 1)/2)*items[start] for start in range(n))
        if i>55:s+=total+5
        if n*25000/14>g<p*w*3:rows.append((total*250/-(n*n+35)-sum(items),line))
dump([value for key, value in sorted(rows)][:2*(s>0)+4*(s>500)+4*(s>1200)],open('/output/'+os.listdir('/input/')[0][:-2]+'out','w'))