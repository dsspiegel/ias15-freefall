"""Applied after session 6 patch_modes.py: adds modes 8-14 and a read-only probe hook. Experiment only."""
import sys
p=sys.argv[1]+'/integrator_ias15.c'; s=open(p).read()
def sub(a,b):
    global s; assert s.count(a)==1,(s.count(a),a); s=s.replace(a,b)
sub('}else if ((int)ias15->adaptive_mode >= 5){','}else if ((int)ias15->adaptive_mode >= 5 && (int)ias15->adaptive_mode <= 7){')
sub('static inline void ias15_restore_state(','''#include "s7_eval.h"
void (*s7_probe)(struct reb_simulation* r, size_t N, const double* x0, const double* v0, const double* a0, const double* csx, const double* csv, const double* const* b, double dt_done, double dt_new, int accepted) = NULL;
static double s7_pair_ts2(struct reb_simulation* r, size_t N, const double* x0, const double* v0, const double* a0, const double* csx, const double* csv, const double* const* b, double T, int mode, double seed){
    if (mode==8) return seed; // P1 only
    struct s7_part* P = malloc(N*sizeof(*P)); s7_fill(P,N,x0,v0,a0,csx,csv,b,T);
    for (size_t i=0;i<N;i++) P[i].gm = r->G*r->particles[i].m; // all particles active, no map, in these tests
    double m = INFINITY;
    for (size_t i=0;i<N;i++) for (size_t j=i+1;j<N;j++){ struct s7_pair o=s7_eval(P+i,P+j); double t=s7_pick(&o,mode); if (isnormal(t)&&t<m) m=t; }
    free(P); m/=T*T; return m<seed?m:seed;
}

static inline void ias15_restore_state(''')
sub('double pair_ts2 = reb_integrator_ias15_pair_timescale2(r, ias15, N, map, x0, v0, a0, csx, csv, b, dt_done, min_timescale2);',
 '''const double* const s7b[7] = {b.p0,b.p1,b.p2,b.p3,b.p4,b.p5,b.p6};
                double pair_ts2 = (int)ias15->adaptive_mode >= 8 ? s7_pair_ts2(r, N, x0, v0, a0, csx, csv, s7b, dt_done, (int)ias15->adaptive_mode, min_timescale2)
                    : reb_integrator_ias15_pair_timescale2(r, ias15, N, map, x0, v0, a0, csx, csv, b, dt_done, min_timescale2);''')
a='        if (fabs(dt_new)<ias15->min_dt) dt_new = copysign(ias15->min_dt,dt_new);\n'
sub(a,'''        if (s7_probe){ const double* const s7b[7] = {b.p0,b.p1,b.p2,b.p3,b.p4,b.p5,b.p6};
            s7_probe(r, N, x0, v0, a0, csx, csv, s7b, dt_done, dt_new, !(fmax(fabs(dt_new),ias15->min_dt)/fabs(dt_done) < safety_factor)); }
'''+a)
open(p,'w').write(s)
