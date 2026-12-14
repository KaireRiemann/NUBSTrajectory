import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
def data(stem):
    with open('results/'+stem+'.csv') as f:return list(csv.DictReader(f))
a=data('accuracy')
b=data('focus_summary')
fig,ax=plt.subplots(1,3,figsize=(14.8,4.9))
colors = {'power':'#b24e31','derivative':'#00776a','nubs':'#70539a','minco':'#295b93','fused_d':'#77a935'}
labels = {'power':'Power basis','derivative':'Derivative controls','nubs':'Original NUBS','minco':'MINCO','fused_d':'Fused + derivative'}
ratios=[1,3,10,100,1000]
for j,methods in enumerate([['power','derivative'],['power','derivative','nubs','minco']]):
    for method in methods:
        field=method+'_velocity' if j==0 else 't'
        v=[max(float(r[field]) for r in a if r['s']=='4' and int(r['case'])>=2 and r['objective']=='full' and r['method']==method and int(r['ratio'])==ratio) for ratio in ratios]
        ax[j].loglog(ratios,v,'o-',color=colors[method],label=labels[method],lw=2,ms=5)
    ax[j].set_xticks(ratios,ratios)
    ax[j].set_xlabel('Duration ratio limit')
    ax[j].set_ylabel('Worst componentwise scaled error')
    ax[j].legend(loc='upper left',frameon=False,fontsize=8)
    ax[j].set_ylim(1e-15,1e10)
    ax[j].yaxis.set_major_locator(LogLocator(base=10,numticks=8))
    ax[j].grid(axis='y',alpha=.25)
ax[0].set_title('Septic spline · interface velocity')
ax[1].set_title('Septic spline · duration gradient')
for j,m in enumerate(['nubs','derivative','fused_d','minco']):
    v=[float(next(r['median_us'] for r in b if r['s']==s and r['method']==m and r['phase']=='complete')) for s in '234']
    ax[2].bar([x+.19*(j-1.5) for x in range(3)],v,.18,color=colors[m],label=labels[m])
ax[2].set_xticks([0,1,2],['Cubic','Quintic','Septic'])
ax[2].set_ylim(0,125)
ax[2].set_title('64 pieces · full evaluation')
ax[2].set_ylabel('Median time (µs)')
ax[2].set_xlabel('Duration ratio 10 · 8 intervals per piece')
ax[2].legend(ncol=2,frameon=False,fontsize=8,loc='upper center')
fig.tight_layout(pad=1.8)
fig.savefig('results/comparison.png',dpi=130)
