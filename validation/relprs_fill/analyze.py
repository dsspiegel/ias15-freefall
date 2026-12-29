"""Rebuild summaries and test exact archive and repeat agreement. Python stdlib."""
from matched import V, MODES, SCALES, ARCHIVE_KEYS, read
from pathlib import Path
from statistics import median
import csv, math

def save(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def identical_subset(src,repeat,count):
    header,*body=Path(src).read_bytes().splitlines(keepends=True)
    selected=[line for line in body if line.split(b',')[1]==b'RELPRS']
    assert len(selected)==count and header+b''.join(selected)==Path(repeat).read_bytes()
    print(f'{src} RELPRS repeat byte-identical for {count} rows including header.')

def outcomes(rows):
    good=[r for r in rows if r['completed']=='1']
    for r in rows:
        assert r['completed'] in ('0','1') and float(r['min_dt'])>0
        if r['completed']=='1':
            assert r['stalled']==r['status']=='0' and float(r['t'])==float(r['T'])
        else:
            assert r['status']!='0' or float(r['t'])!=float(r['T'])
    return good,dict(n=len(rows),completed=len(good),incomplete=len(rows)-len(good),
                     **{k:sum(int(r[k]) for r in rows) for k in
                        ('stalled','wall_capped','floor_hits','floor_clamps','iterations_max_exceeded')},
                     runs_at_floor=sum(int(r['floor_hits'])+int(r['floor_clamps'])>0 for r in rows))

def stat(rows,key,fn=median):
    return fn(float(r[key]) for r in rows) if rows else math.nan

def sweep():
    path='aext_sweep_with_relprs.csv'
    identical_subset(path,'aext_relprs_repeat.csv',84)
    allrows=read(path)
    plain=read('aext_plain.csv')
    assert len(plain)==len(allrows)==440
    assert all({k:r[k] for k in q}==q for r,q in zip(allrows,plain))
    print('Counter-free sweep matches 440/440 on all 26 shared fields.')
    old=read(V/'aext_sweep_pr2.csv')
    new=[r for r in allrows if r['mode']!='RELPRS']
    assert len(old)==len(new)==356
    diffs=[]
    for a,b in zip(old,new):
        for k,x in a.items():
            if b[k]!=x:
                diffs.append(dict(ecc=a['ecc'],mode=a['mode'],a_ext=a['a_ext'],field=k,
                                  archive=x,measured=b[k],stalled=b['stalled'],t=b['t'],T=b['T']))
    if diffs:save('aext_archive_differences.csv',diffs)
    assert len(diffs)==24 and all(r['mode']=='GLOBAL' and r['stalled']=='1' and
        r['field']=='rel_pos_err' and math.isnan(float(r['measured'])) for r in diffs)
    print('Sweep archive 356 rows. All shared values identical except 24 GLOBAL pre-target errors removed.')
    out=[]
    for e in ('0.0','0.7'):
        for m in ('GLOBAL','PRS23','PAIRWISE','RELPRS','FIXED_DT_INV_PC'):
            rows=[r for r in allrows if r['ecc']==e and r['mode']==m]
            assert len(rows)==(52 if m=='FIXED_DT_INV_PC' else 42)
            good,flags=outcomes(rows)
            for r in rows:
                if r['completed']=='1':
                    assert math.isfinite(float(r['rel_pos_err_full'])) and int(r['unbound'])==(float(r['E_rel'])>=0)
                else:assert math.isnan(float(r['rel_pos_err'])) and math.isnan(float(r['target_E_rel'])) and not r['target_unbound']
                assert int(r['unbound'])==(float(r['E_rel'])>=0)
                if r['completed']=='1':assert r['target_E_rel']==r['E_rel'] and r['target_unbound']==r['unbound']
            unbound=[x for x in good if x['unbound']=='1']
            o=dict(ecc=e,mode=m,**flags,unbound_at_target=len(unbound),
                   unbound_at_early_stop=sum(int(r['unbound']) for r in rows if r['completed']=='0'),
                   accepted_floor_hits=sum(int(r['accepted_floor_hits']) for r in rows),first_unbound=unbound[0]['a_ext_full'] if unbound else '',
                   median_steps=stat(good,'steps'),min_steps=stat(good,'steps',min),max_steps=stat(good,'steps',max),
                   max_rel_pos_err=stat(good,'rel_pos_err_full',max),max_E_rel=stat(good,'E_rel',max),
                   corrector_flagged_runs=sum(int(x['iterations_max_exceeded'])>0 for x in rows))
            out.append(o)
    save('aext_summary.csv',out)
    print('Sweep outcomes',outcomes(allrows)[1])

def matched():
    path='weak_torque_matched_4modes.csv'
    identical_subset(path,'weak_torque_relprs_repeat.csv',32)
    data=read(path)
    a=read(V/'weak_torque/matched_modes/results.csv')
    b=read('../session12_matched/results.csv')
    new=[{k:r[k] for k in ARCHIVE_KEYS} for r in data if r['mode']!='RELPRS']
    assert len(a)==96 and a==b==new
    assert all(r['stock_final_match']=='1' for r in data if r['mode']=='PAIRWISE')
    print('Torque matches both archives on all 15 fields of 96 rows. PAIRWISE 32/32 final states match stock.')
    assert len(data)==128
    out=[]
    for S in sorted(SCALES):
        for m in MODES:
            rows=[r for r in data if float(r['S'])==S and r['mode']==m]
            assert len(rows)==8 and {int(r['seed']) for r in rows}==set(range(8))
            good,flags=outcomes(rows)
            assert all(r['passages']=='128' for r in good)
            assert len(set((r['m1_over_Mstar'],r['m2_over_Mstar']) for r in rows))==1
            o=dict(S0=int(S),mode=m,m1_over_Mstar=rows[0]['m1_over_Mstar'],m2_over_Mstar=rows[0]['m2_over_Mstar'],**flags)
            for k in ('steps','calls','rejected','frac','absfrac','abs_delta_transfer','drift','lock','nominal_lock','length'):
                o['median_'+k]=stat(good,k)
            for k in ('absfrac','abs_delta_transfer','drift','reference_gap'):
                o['max_'+k]=stat(good,k,max)
            o['resolved']=sum(int(r['resolved']) for r in good)
            out.append(o)
    save('weak_torque_summary.csv',out)
    print('Torque outcomes',outcomes(data)[1])
    print('Largest absolute reference gap',stat(data,'reference_gap',max))
    print('Largest RELPRS absolute transfer discrepancy',stat([r for r in data if r['mode']=='RELPRS'],'abs_delta_transfer',max))
if __name__=='__main__':
    sweep()
    matched()
