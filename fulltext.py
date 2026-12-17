"""Recompute the extension from the supplied data. Run with Python 3.9+."""
from pathlib import Path
from decimal import Decimal as D
import csv
from collections import Counter
folder=Path(__file__).resolve().parent
def read(name):
    with (folder/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def save(name,heads,rows):
    with (folder/('ft_'+name+'.csv')).open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f)
        w.writerow(heads.split())
        for row in rows:
            assert len(row)==len(heads.split())
            w.writerow([f'{x:.4f}' if isinstance(x,D) else x for x in row])
def average(xs):
    return sum(xs)/len(xs)
seq=['FLAIR','T1','T1ce','T2']
regions=['WT','TC','ET']
def group(k):
    if k.startswith('U031'):return 'architecture sensitivity'
    if k.startswith('U041'):return 'author version'
    if k.endswith('2021'):return 'other edition'
    return 'main extension'
def winners(x):
    return '+'.join(s for s,n in zip(seq,x) if n==max(x))
audit=read('ft_decisions')
assert len(audit)==13 and sum(x['decision']=='quantitative extension' for x in audit)==12
assert len({x['doi'].lower() for x in read('update_screen')})==81
idx={r['profile']:r for r in read('ft_index')}
grid={k:{} for k in idx}
for r in read('ft_grids'):
    m=int(''.join(r[s] for s in seq),2)
    a=grid[r['profile']]
    assert m not in a
    a[m]={z:D(r[z]) for z in regions}
    assert all(0<=v<=100 for v in a[m].values())
assert len(grid)==15 and all(set(g)==set(range(1,16)) for g in grid.values())
assert len(set(x['id'] for x in idx.values()))==11
assert Counter(x['id'] for x in idx.values())==Counter({e['id']:int(e['complete_profiles']) for e in audit if int(e['complete_profiles'])})
checks=[];summary=[];values=[]
for k,g in grid.items():
    for z in regions:
        p=D(idx[k]['printed_'+z])
        mean=average([r[z] for r in g.values()])
        # Separate the v6 0.01 criterion from a conservative rounding bound.
        bound=max(D(1).scaleb(x[z].as_tuple().exponent) for x in g.values())/2+D(1).scaleb(p.as_tuple().exponent)/2
        diff=abs(mean-p)
        checks.append([k,z,p,mean,mean-p,int(diff>D('.01')+D('1e-20')),bound,int(diff>bound+D('1e-20'))])
        losses=[];contributions=[]
        for bit,s in zip([8,4,2,1],seq):
            adds=[g[m|bit][z]-g[m][z] for m in g if not m&bit]
            assert len(adds)==7
            L=g[15][z]-g[15-bit][z]
            C=average(adds)
            losses.append(L);contributions.append(C)
            values.append([k,group(k),z,s,g[15][z],g[15-bit][z],L,C,C-L])
        summary.append([k,group(k),z,winners(losses),winners(contributions),losses[2],contributions[2],contributions[2]-losses[2]])
save('mean_checks','profile region printed cell_mean difference exceeds_0.01 rounding_bound exceeds_bound',checks)
save('sequence_effects','profile stratum region sequence full without L C C_minus_L',values)
save('summary','profile stratum region largest_L largest_C L_T1ce C_T1ce C_minus_L_T1ce',summary)
base=[r for r in read('profiles') if r['stratum']=='main' and not r['source'].startswith('u0')]
entries={(r['source'],r['BraTS'],r['configuration'],r['region']):r for r in read('summary')}
for k,_,z,Lmax,Cmax,L,C,gap in summary:
    x=idx[k]
    r=entries[x['id'].lower(),x['BraTS'],x['model'],z]
    assert abs(L-D(r['drop_T1ce']))<D('.001') and abs(C-D(r['marginal_T1ce']))<D('.001')
assert len(base)==81
impact=[]
for z in regions:
    target='FLAIR' if z=='WT' else 'T1ce'
    orig=[(x['largest_drop'],x['largest_marginal'],D(x['extra_T1ce'])) for x in base if x['region']==z]
    new=[(x[3],x[4],x[7]) for x in summary if x[1]=='main extension' and x[2]==z]
    assert len(new)==11
    for label,q in [('v6',orig),('new',new),('combined',orig+new)]:
        impact.append([label,z,len(q),target,sum(x==target for x,y,d in q),sum(y==target for x,y,d in q),sum(d>0 for x,y,d in q)])
save('impact','set region profiles target largest_L_target largest_C_target C_T1ce_above_L_T1ce',impact)
ref=grid['U031-2020-ref'];var=grid['U031-2020']
contexts=[];pairs=[]
for label,bit in [('printed',2),('hypothetical_T1_T1ce_swap',4)]:
    for z in regions:
        a=[]
        for m in sorted(ref):
            if m&bit:continue
            u,v=ref[m][z],ref[m|bit][z]
            w,x=var[m][z],var[m|bit][z]
            A=(v-u)-(x-w)
            assert A==(w-u)-(x-v)
            contexts.append([label,z,format(m,'04b'),format(m|bit,'04b'),u,v,w,x,v-u,x-w,A])
            a.append(A)
        pairs.append([label,z,v,x,u,w,v-u,x-w,a[-1],average(a),sum(t>0 for t in a)])
save('paired_contexts','labels region absent_printed_FNCT present_printed_FNCT ref_without ref_with var_without var_with ref_penalty var_penalty A',contexts)
save('paired_sensitivity','labels region full_ref full_var without_ref without_var L_ref L_var A_full A_mean positive_of_seven',pairs)
arms=read('ft_ablation_arms')
factor=[]
for i,t,a,b in [('U028','IV','RFIM','DSAM'),('U041','4','PMMR','DFMC')]:
    rows={r['arm']:r for r in arms if r['id']==i and r['table']==t}
    for z in regions:
        v,x,y,w=[D(rows[h][z]) for h in ('baseline',a,b,'both')]
        factor.append([i,t,z,a,b,x-v,w-y,y-v,w-x,w-x-y+v])
save('factorial','id table region X Y X_without_Y X_with_Y Y_without_X Y_with_X interaction',factor)
print('Verified 225 input sets, 675 scores and 45 printed means.')
print('Above rounding bound:',[(k,z) for k,z,*rest in checks if rest[-1]])
# The broader sets add one proposed configuration per disputed source, never its control.
scenarios=[]
for name,extra,drop in [('main',[],[]),('exclude specialized guided models',[],['U071-2018']),('omit flagged profiles',[],['U064-2020','U065-2018']),('include MBDR-V2',['U031-2020'],[]),('include SSRN',['U041-2020'],[]),('include both',['U031-2020','U041-2020'],[])]:
    for z in regions:
        target='FLAIR' if z=='WT' else 'T1ce'
        orig=[(x['largest_drop'],x['largest_marginal'],D(x['extra_T1ce'])) for x in base if x['region']==z]
        ext=[(x[3],x[4],x[7]) for x in summary if x[2]==z and ((x[1]=='main extension' and x[0] not in drop) or x[0] in extra)]
        q=orig+ext
        scenarios.append([name,z,len(q),target,sum(x==target for x,y,d in q),sum(y==target for x,y,d in q),sum(d>0 for x,y,d in q)])
save('scenarios','scenario region profiles target largest_L_target largest_C_target C_T1ce_above_L_T1ce',scenarios)
