"""Modify only the exported frozen library. All benchmarks have active massive bodies and no map."""
from pathlib import Path
base=Path('build/src')
q=base/'simulation.c'
q.write_text('#include "stats.h"\n'+q.read_text().replace('void reb_simulation_update_acceleration(struct reb_simulation* r){','void reb_simulation_update_acceleration(struct reb_simulation* r){\n    z9.forces++;'))
q=base/'integrator_ias15.c'
s='#include "stats.h"\nstruct stats9 z9;\n'+q.read_text()
def edit(a,b):
    global s
    assert s.count(a)==1,a
    s=s.replace(a,b)
edit('if (s > 1.0){\n        const double w', '''if (s > 1.0 && z9.p!=7){
        if (z9.p) ts2 *= pow(s,2./z9.p);
    }else if (s > 1.0){
        const double w''')
edit('*min_ptr = ts2;', '*min_ptr = ts2; z9.s=fmax(1.,s);')
edit('return min / dt2;', '''if (z9.audit){
        // Direct unsoftened oracle, no warm start, no short circuit, no q^7 rejection.
        if(map || N_active!=N || eps2!=0.) abort();
        double brute=min_seed_ts2_norm*dt2;
        for(size_t i=0;i<N;i++) for(size_t j=i+1;j<N;j++){
            const double *dx[]={dxc,dyc,dzc}, *dv[]={dvxc,dvyc,dvzc}, *ac[]={ax,ay,az};
            double r[3],v[3],a[3],rr=0,rv=0,vv=0,ra=0,aa=0;
            for(int k=0;k<3;k++){
                r[k]=(x0[3*j+k]-x0[3*i+k])+(dx[k][j]-dx[k][i]);
                v[k]=(v0[3*j+k]-v0[3*i+k])+(dv[k][j]-dv[k][i]);
                a[k]=ac[k][j]-ac[k][i];
                rr+=r[k]*r[k];rv+=r[k]*v[k];vv+=v[k]*v[k];ra+=r[k]*a[k];aa+=a[k]*a[k];
            }
            double alpha=rv/rr,beta=(vv+ra)/rr+alpha*alpha,jj=0,ss=0;
            for(int k=0;k<3;k++){
                double u=v[k]-3*alpha*r[k], w=a[k]-6*alpha*u-3*beta*r[k];
                jj+=u*u;ss+=w*w;
            }
            double S=fmax(1.,sqrt(aa)*rr/(gm[i]+gm[j]));
            double cand=2*rr/(jj+sqrt(rr*ss))*(z9.p?pow(S,2./z9.p):1.);
            brute=fmin(brute,cand);
        }
        double err=fabs(min/brute-1.);
        if(!(err<1e-10)) {fprintf(stderr,"oracle %.17g %.17g\\n",min,brute);abort();}
        z9.checks++;z9.oracle_err=fmax(z9.oracle_err,err);
    }
    return min / dt2;''')
edit('double pair_ts2 = reb_integrator_ias15_pair_timescale2(r, ias15, N, map, x0, v0, a0, csx, csv, b, dt_done, min_timescale2);','''double b2=z9.b*z9.b;
                z9.s=0.;
                double pair_ts2 = reb_integrator_ias15_pair_timescale2(r, ias15, N, map, x0, v0, a0, csx, csv, b, dt_done, min_timescale2/b2)*b2;''')
edit('if (isnormal(pair_ts2) && pair_ts2 < min_timescale2){','''if (isnormal(pair_ts2) && pair_ts2 < min_timescale2){''')
edit('min_timescale2 = pair_ts2;', '''min_timescale2 = pair_ts2;
                    if(z9.s>0){
                        z9.pairs++;
                        z9.maxs=fmax(z9.maxs,z9.s);
                        z9.bins[(z9.s>1.01)+(z9.s>10)+(z9.s>1e3)+(z9.s>1e6)]++;
                    }''')
edit('if (fabs(dt_new)<ias15->min_dt) dt_new', '''z9.attempts++;
        if(fabs(dt_new)<ias15->min_dt) z9.clamps++;
        if (fabs(dt_new)<ias15->min_dt) dt_new''')
edit('return 0; // Step rejected.', 'z9.rejected++; return 0; // Step rejected.')
edit('dt_new = dt_done /safety_factor; // Don', 'z9.growth++; dt_new = dt_done /safety_factor; // Don')
q.write_text(s)
# Before the accepted update, b is still the acceleration polynomial for this step.
s=q.read_text()
edit('    // Find new position and velocity values at end of the sequence','''    if(map || N_var || N!=r->N || r->G!=1.) abort();
    for(size_t k=0;k<N;k++){
        for(int i=0;i<3;i++){
            size_t j=3*k+(i+1)%3, l=3*k+(i+2)%3;
            double t=particles[k].m*(b.p5[j]*b.p6[l]-b.p5[l]*b.p6[j]);
            z9.torque[i]+=t*dt_done*dt_done*dt_done;
        }
    }
    z9.h16+=pow(dt_done,16.);
    z9.maxh=fmax(z9.maxh,dt_done);
    // Find new position and velocity values at end of the sequence''')
q.write_text(s)
