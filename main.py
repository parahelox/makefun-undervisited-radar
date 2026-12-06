import math
import os
from json import*
rows = []
s = [0]
for line in load(open('/input/'+os.listdir('/input/')[0]))['games']:
    line,*c,d,p,w,o,a=line.values()
    if (n:=len(items:=[math.log(value/2500) for value in a if value])) and all(items[start-1] + 1.4>items[start] for start in range(n)):
        total = sum((start-(n - 1)/2)*items[start] for start in range(n)) + n*n*n/1200+3
        if a[0]:s.append(total)
        if d < 25000 and items[0] < -.6:rows.append(((sum(items) + n*(p*w*36/(d+p*w*2)+(n - 1)/2)*total/max(5*n*n*n/12+210-50*total,n*n*n/12+20))/-(n+20),line))
a = sum(s)/len(s)
dump([value for key, value in sorted(rows)[:2*(a>1.5)+4*(a>5.5)+4*(a>10)]],open('/output/'+os.listdir('/input/')[0][:-2]+'out','w'))