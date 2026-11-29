"""Compare SPHinXsys profiles against Fig. 12 analytical references."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

TIMES = (4.1, 10.1, 20.1, 80.1)
REF = Path(__file__).resolve().parent/'reference'
p=argparse.ArgumentParser()
p.add_argument('profiles', type=Path, help='CSV columns t,y,region,T,uz; region is fluid or solid')
p.add_argument('--layers', choices=('two','three'),default='two')
p.add_argument('--out',type=Path,required=True)
a=p.parse_args()
rows=np.genfromtxt(a.profiles,delimiter=',',names=True,dtype=None,encoding='utf-8',ndmin=1)
if not {'t','y','region','T','uz'}.issubset(rows.dtype.names or ()):
    p.error('expected columns t,y,region,T,uz')
ref_t=np.genfromtxt(REF/f'exact_temperature_{a.layers}.csv',delimiter=',',names=True)
ref_u=np.genfromtxt(REF/'exact_velocity.csv',delimiter=',',names=True)
scores=[]
pairs=[]
for time in TIMES:
    for region in ('fluid','solid'):
        inp=rows[np.isclose(rows['t'],time,rtol=0,atol=1e-7)&(rows['region']==region)]
        inp=np.sort(inp,order='y')
        if len(inp)<3 or not np.isfinite(inp['y']).all() or not np.isfinite(inp['T']).all() or np.any(np.diff(inp['y'])<=0):
            p.error(f'missing, repeated or invalid {region} profile at t={time}')
        if region=='fluid':
            domain=(ref_t['y']>=-.475)&(ref_t['y']<=-.025)
        else:
            domain=(ref_t['y']>=.025)&(ref_t['y']<=.475)
        y=ref_t['y'][domain]
        if inp['y'][0]>y.min() or inp['y'][-1]<y.max():
            p.error(f'{region} samples do not cover comparison interval at t={time}')
        key=f'T_t{str(time).replace(".","p")}'
        exact=ref_t[key][domain]
        simulated=np.interp(y,inp['y'],inp['T'])
        error=simulated-exact
        scores.append(dict(field='T',region=region,t=time,n=len(y),
                           error_pct=100*float(np.sqrt(np.mean(error**2))),
                           max_abs_error=float(np.max(abs(error)))))
        pairs.extend((time,region,'T',yy,ss,rr) for yy,ss,rr in zip(y,simulated,exact))
        if region=='fluid' and time==80.1:
            if not np.isfinite(inp['uz']).all():
                p.error('invalid fluid uz at t=80.1')
            u=np.interp(y,inp['y'],inp['uz'])
            exact_u=np.interp(y,ref_u['y'],ref_u['uz'])
            scores.append(dict(field='uz',region=region,t=time,n=len(y),
                               error_pct=100*float(np.linalg.norm(u-exact_u)/np.linalg.norm(exact_u)),
                               max_abs_error=float(np.max(abs(u-exact_u)))))
            pairs.extend((time,region,'uz',yy,ss,rr) for yy,ss,rr in zip(y,u,exact_u))
for item in scores:
    item['within_10pct']=item['error_pct']<=10
a.out.mkdir(parents=True,exist_ok=True)
with (a.out/'paired_profiles.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(('t','region','field','y','simulation','reference'))
    w.writerows(pairs)
result={'layers':a.layers,'profile_errors_within_10pct':all(i['within_10pct'] for i in scores),'metrics':scores}
(a.out/'metrics.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
raise SystemExit(0 if result['profile_errors_within_10pct'] else 1)
