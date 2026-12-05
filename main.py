import math
import os
from json import*
rows=[]
s=[0]
for row in load(open('/input/'+os.listdir('/input/')[0]))['games']:
 row,*c,d,p,w,o,a=row.values()
 items=[math.log(value/2500) for value in a if value]
 n=len(items)
 if n and all(items[start-1] + 1.4>items[start] for start in range(n)):
  total = sum((start-(n-1)/2)*items[start] for start in range(n))
  i=n*(n*n-1)/12
  if a[0]:s.append(total/i)
  if d < 25000 and items[0]<-.6:rows.append((row,total,i,n*((n-1)/2+36*p*w/(d+2*p*w))/(n+12),sum(items)/(n+12)))
s.sort()
a=s[len(s)//2]
c=105*a+15*s[-len(s)//30]
dump([value for key, value in sorted((-o-h*(total-i*a+3)/max(i+20,5*(i+12-10*(total-i*a))),row) for row,total,i,h,o in rows)[:2*(c>-1)+3*(c>1)+5*(c>4)]],open('/output/'+os.listdir('/input/')[0][:-2]+'out','w'))