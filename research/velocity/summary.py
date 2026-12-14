import csv
from statistics import median
def rows(path):
    with open('results/'+path+'.csv') as f:return list(csv.DictReader(f))
accuracy=rows('accuracy')
focus=rows('focus')
timing=rows('timing')
assert len(focus)==405 and len(timing)==738
with open('results/summary.csv','w') as f:
    f.write('s,ratio,objective,method,cases,cost_max,q_max,t_median,t_max,t_over_1e-6,t_relative_inf_max,coeff_max\n')
    for s in '234':
        for ratio in ['1','3','10','100','1000']:
            for mode in ['linear','full']:
                for method in ['nubs','power','derivative','fused_d','hybrid','minco']:
                    selected=[r for r in accuracy if r['s']==s and r['ratio']==ratio and int(r['case'])>=2 and r['method']==method and r['objective']==mode]
                    assert len(selected)==56
                    def peak(key):return max(float(r[key]) for r in selected)
                    e=[float(r['t']) for r in selected]
                    print(s,ratio,mode,method,len(e),peak('cost'),peak('q'),median(e),max(e),sum(x>1e-6 for x in e),peak('t_relative_inf'),peak('coeff'),sep=',',file=f)
with open('results/focus_summary.csv','w') as f:
    f.write('s,phase,method,median_us,min_us,max_us\n')
    for s in '234':
        for phase in ['backward','objective_backward','complete']:
            for method in ['nubs','power','derivative','fused_d','minco']:
                values=[float(r['us']) for r in focus if r['s']==s and r['phase']==phase and r['method']==method]
                assert len(values)==9
                print(s,phase,method,median(values),min(values),max(values),sep=',',file=f)
