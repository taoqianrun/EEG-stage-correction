"""Table 2 replay with participant resampling. Python 3.9+ standard library."""
from stage_audit import rows
import random
from statistics import mean

def percentile(values, q):
    u = sorted(values)
    rank = (len(u)-1)*q
    low = int(rank)
    return u[low]+(rank-low)*(u[min(low+1,len(u)-1)]-u[low])

def primary():
    rng=random.Random(20261113)
    results={}
    for m in 'AB':
        r=sorted((i for i in rows() if i['method']==m and i['control']=='shift'),key=lambda i:i['case'])
        x=[i['own_R0'] for i in r]
        n=len(x)
        assert n==41 and len(set(i['case'] for i in r))==41
        boot=[sum(rng.choices(x,k=n))/n for _ in range(5000)]
        threshold=abs(sum(x))-1e-14
        hits=sum(abs(sum(k*rng.choice([-1,1]) for k in x))>=threshold for _ in range(10000))
        results[m]=dict(mean=mean(x),positive=sum(k>0 for k in x),
                        lower=percentile(boot,.025),upper=percentile(boot,.975),
                        raw=(hits+1)/10001)
    adj=0
    for j,m in enumerate(sorted(results,key=lambda i:results[i]['raw'])):
        adj=max(adj,min(1,(2-j)*results[m]['raw']))
        results[m]['holm']=adj
    return results
if __name__=='__main__':
    for method,metrics in primary().items():
        print(method,metrics)
