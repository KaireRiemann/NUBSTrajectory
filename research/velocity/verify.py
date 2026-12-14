import csv
from pathlib import Path
from math import isfinite
def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))
a=read('results/accuracy.csv')
b=read('build/ref150.csv')
assert len(a)==len(b)==10440
errors={k:0. for k in list(a[0])[6:]}
for x,y in zip(a,b):
    assert list(x.values())[:6]==list(y.values())[:6]
    for k in errors:
        assert isfinite(float(x[k])) and isfinite(float(y[k]))
        errors[k]=max(errors[k],abs(float(x[k])-float(y[k])))
assert max(errors.values()) < 1e-25
with open('results/precision.csv','w') as f:
    f.write('field,max_absolute_change_of_reported_error_100_vs_150_digits\n')
    for k,v in errors.items():f.write(f'{k},{v}\n')
for s in '234':
    selected=[r for r in a if r['s']==s and r['method']=='derivative' and int(r['case'])>=2]
    assert max(float(r['derivative_velocity']) for r in selected)<1e-6
    assert max(float(r['t']) for r in selected if int(r['ratio'])<=10)<1e-7
    print('s',s,'D maximum',max(float(r['t']) for r in selected))
print('100 and 150 decimal digit error columns agree')
