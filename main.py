import math
import os
import json
rows=[]
s=[0]
b=os.listdir('/input')[0]
for line in json.load(open('/input/'+b))['games']:
 row,*c,d,p,w,o,a=line.values()
 items=[math.log(value/2500) for value in a if value]
 n=len(items)
 if n and all(items[start-1] + 1.4 > items[start] for start in range(n)):
  i=n*(n*n-1)/12
  total = sum((start-(n-1)/2)*items[start] for start in range(n))
  if a[0]:s.append(total/i)
  if d < 25000 and items[0] < -.55:rows.append((total,i,n*((n-1)/2+36*p*w/(d+2*p*w))/(n+12),sum(items)/(n+12),row))
s.sort()
a=s[len(s)//2]
c=210*a+30*s[-len(s)//30]
json.dump([value for key, value in sorted((-o-h*(total-i*a+3)/max(i+20,5*(i+12-10*(total-i*a))),row) for total,i,h,o,row in rows)[:2*(c>-2)+3*(c>3)+5*(c>8)]],open('/output/'+b[:-2]+'out','w'))