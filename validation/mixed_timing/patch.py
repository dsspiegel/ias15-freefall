from pathlib import Path
import shutil,difflib
src=Path('build/src')
v=Path('../bench_overhead_pr2.c').read_text()
h=v[:v.index('int main(')]
h=h[:h.index('static int cmp_double')]+h[h.index('static unsigned long long rng_s'):]
h=h[:h.index('static int g_steps')]+h[h.index('static struct reb_simulation* make_sim'):]
h=h[:h.index('    st->min_dt')]+h[h.index('    r->gravity'):]
h=h.replace('double e = 0.01;', 'if(mixed) a=1.+14.*(i-1)/(N-2);\n            double e = 0.01;')
h=h.replace('r->N_active = 5;', 'if(mixed) addbin(r);\n        r->N_active = mixed ? 7 : 5;')
Path('setup.h').write_text(h+v[v.index('    struct { const char* kind'):v.index('    const int NC')])
for kind in ['stock','single','kep']:
 d=Path('build')/kind/'src'
 shutil.copytree(src,d,dirs_exist_ok=True)
 p=d/'simulation.c';s=p.read_text()
 mark='void reb_simulation_update_acceleration(struct reb_simulation* r){'
 assert s.count(mark)==1
 p.write_text(s.replace(mark,'unsigned long long evaluations;\n'+mark+'\n    evaluations++;'))
 p=d/'integrator_ias15.c';s=p.read_text()
 mark='if (fabs(dt_new)<ias15->min_dt) dt_new'
 assert s.count(mark)==1
 s='unsigned long long clamps;\n'+s.replace(mark,'if (fabs(dt_new)<ias15->min_dt) clamps++;\n        '+mark)
 orig=s
 if kind=='single':
  s=s[:s.index('static inline double ias15_pair_r2_fast')]+s[s.index('static inline int ias15_pair_prefilter_detail_skip'):]
  s=''.join(l for l in s.splitlines(True) if not any(x in l for x in ['r2_fast','const double v2i =','const double a2i =']))
  assert 'worst_rhs' in s
 if kind=='kep':
  mark='        }else if (relprs_has_pairs)'
  assert s.count(mark)==1
  s=s.replace(mark,Path('kep.inc').read_text()+mark)
 p.write_text(s)
 Path(kind+'.diff').write_text(''.join(difflib.unified_diff(orig.splitlines(True),s.splitlines(True))))
