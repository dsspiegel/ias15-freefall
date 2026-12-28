/* All REBOUND (IAS15 @ 79cf263) candidate runs for the session 5 diagnostics.
 * Every run: heartbeat with step cap + wall-clock cap, non-zero min_dt, floor counter, completion check.
 * NOTE: min_dt acts only on adaptive runs (epsilon > 0); for fixed-step runs it is set but inert, so the
 * heartbeat caps are the operative guard there.
 * Output: data/ics.csv (hex-float initial states), data/runs_triples.csv, data/runs_aext.csv, data/steps_*.txt */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "rebound.h"

extern const char* reb_githash_str;
typedef struct {
    int i1, i2; double GM; int cap; double wall_cap; struct timespec t0;
    double tmax; int stalled, wall; long floor_hits; double dt_min;
    double Epeak, tEpeak, tfirst, rmax; long n_unbound; FILE* steplog;
} Mon;
static double g_aext;
static void af_x(struct reb_simulation* r){ for (size_t i=0;i<r->N;i++) r->particles[i].ax += g_aext; }

static void rel(const struct reb_simulation* r, const Mon* m, double* s){
    const struct reb_particle *a=&r->particles[m->i1], *b=&r->particles[m->i2];
    s[0]=b->x-a->x; s[1]=b->y-a->y; s[2]=b->z-a->z; s[3]=b->vx-a->vx; s[4]=b->vy-a->vy; s[5]=b->vz-a->vz;
}
static double Erel(const double* s, double GM, double* rr){
    double R=sqrt(s[0]*s[0]+s[1]*s[1]+s[2]*s[2]); *rr=R;
    return 0.5*(s[3]*s[3]+s[4]*s[4]+s[5]*s[5])-GM/R;
}
static void hb(struct reb_simulation* r){
    Mon* m=r->extras; struct reb_integrator_ias15_state* st=r->integrator.state;
    if (r->steps_done>0){
        double d=fabs(r->dt_last_done);
        if (r->t < m->tmax*(1-1e-10)){            /* exclude the clipped final step */
            if (d<m->dt_min) m->dt_min=d;
            if (st->epsilon>0 && (d<=st->min_dt*(1+1e-9) || fabs(r->dt)<=st->min_dt*(1+1e-9))) m->floor_hits++;
        }
        if (m->steplog) fprintf(m->steplog,"%a\n",r->dt_last_done);
    }
    double s[6],rr; rel(r,m,s); double E=Erel(s,m->GM,&rr);
    if (E>m->Epeak){m->Epeak=E; m->tEpeak=r->t;}
    if (rr>m->rmax) m->rmax=rr;
    if (E>=0){ m->n_unbound++; if (m->tfirst<0) m->tfirst=r->t; }
    int trip=(r->steps_done>=(uint64_t)m->cap);
    if ((r->steps_done&255)==0){ struct timespec n; clock_gettime(CLOCK_MONOTONIC,&n);
        if ((n.tv_sec-m->t0.tv_sec)+1e-9*(n.tv_nsec-m->t0.tv_nsec)>m->wall_cap){trip=1;m->wall=1;} }
    if (trip && r->t<m->tmax){ m->stalled=1; r->status=REB_STATUS_USER; }
}
typedef struct { double m_bin,q,R_out,e_out,r_in,e_in,inc,Om,om,M_in,M_out; } IC;
/* identical arithmetic to setup_triple in bench_triples_fresh_pr2.c / bench_core_torture_pr2.c */
static void setup(struct reb_simulation* r,const IC* t){
    struct reb_particle star={0}; star.m=1.0; reb_simulation_add(r,star);
    double m1=t->m_bin/(1.0+t->q), m2=t->m_bin-m1;
    struct reb_particle com=reb_particle_from_orbit(1.0,r->particles[0],t->m_bin,t->R_out,t->e_out,0,0,0,t->M_out);
    struct reb_particle b1=com; b1.m=m1;
    struct reb_particle b2=reb_particle_from_orbit(1.0,b1,m2,t->r_in,t->e_in,t->inc,t->Om,t->om,t->M_in);
    double f2=m2/t->m_bin;
    double dx=b2.x-b1.x,dy=b2.y-b1.y,dz=b2.z-b1.z,dvx=b2.vx-b1.vx,dvy=b2.vy-b1.vy,dvz=b2.vz-b1.vz;
    b1.x=com.x-f2*dx;b1.y=com.y-f2*dy;b1.z=com.z-f2*dz;b1.vx=com.vx-f2*dvx;b1.vy=com.vy-f2*dvy;b1.vz=com.vz-f2*dvz;
    b2.x=b1.x+dx;b2.y=b1.y+dy;b2.z=b1.z+dz;b2.vx=b1.vx+dvx;b2.vy=b1.vy+dvy;b2.vz=b1.vz+dvz;
    reb_simulation_add(r,b1); reb_simulation_add(r,b2);
}
/* Same physical IVP, Galilean frame whose origin rides (at t=0) on body 1. All subtractions are exact in FP64
 * (star starts at 0; b1,b2 agree to within a factor 2 per component) and this is verified below. */
static int boost(struct reb_simulation* r){
    struct reb_particle o=r->particles[1]; int bad=0;
    for (int i=0;i<3;i++){ struct reb_particle*p=&r->particles[i];
#define S(c) { double n=p->c-o.c; if (n+o.c!=p->c || p->c-n!=o.c) bad++; p->c=n; }
        S(x)S(y)S(z)S(vx)S(vy)S(vz)
    } return bad; }

static FILE *fic,*frun;
static void dump_ic(const char* id,const IC* t,double P){
    struct reb_simulation* r=reb_simulation_create(); setup(r,t);
    fprintf(fic,"%s,%a,%a,%a",id,P,r->particles[1].m,r->particles[2].m);
    for(int i=0;i<3;i++){struct reb_particle*p=&r->particles[i]; fprintf(fic,",%a,%a,%a,%a,%a,%a",p->x,p->y,p->z,p->vx,p->vy,p->vz);}
    /* "ideal" relative state computed straight from the elements about an origin primary */
    double m1=t->m_bin/(1+t->q); struct reb_particle o={0}; o.m=m1;
    struct reb_particle b=reb_particle_from_orbit(1.0,o,t->m_bin-m1,t->r_in,t->e_in,t->inc,t->Om,t->om,t->M_in);
    fprintf(fic,",%a,%a,%a,%a,%a,%a\n",b.x,b.y,b.z,b.vx,b.vy,b.vz); reb_simulation_free(r);
}
static void run(const char* id,const char* tag,const IC* t,double P,double norb,int mode,const char* mn,double eps,double dt0,
                int cap,int boosted,const char* steplog){
    struct reb_simulation* r=reb_simulation_create(); reb_simulation_set_integrator(r,"ias15");
    struct reb_integrator_ias15_state* st=r->integrator.state;
    st->adaptive_mode=mode; st->epsilon=eps; st->min_dt=1e-13*P; setup(r,t);
    int bad=boosted?boost(r):0;
    double T=norb*P; Mon m={.i1=1,.i2=2,.GM=r->particles[1].m+r->particles[2].m,.cap=cap,.wall_cap=120,.tmax=T,.dt_min=INFINITY,
        .Epeak=-INFINITY,.tfirst=-1};
    if(steplog) m.steplog=fopen(steplog,"w");
    clock_gettime(CLOCK_MONOTONIC,&m.t0); r->extras=&m; r->heartbeat=hb; r->dt=dt0;
    int rc=reb_simulation_integrate(r,T);
    if(m.steplog) fclose(m.steplog);
    int done=(rc==REB_STATUS_SUCCESS)&&!m.stalled&&r->t>=T*(1-1e-10);
    double s[6]; rel(r,&m,s);
    fprintf(frun,"%s,%s,%s,%g,%.17g,%g,%d,%d,%d,%d,%a,%a,%llu,%ld,%.6e,%llu,%.17e,%.6e,%.6e,%ld,%.17e,%d",id,tag,mn,eps,dt0/P,norb,cap,done,m.stalled,rc,
        r->t,T,(unsigned long long)r->steps_done,m.floor_hits,m.dt_min/P,(unsigned long long)st->iterations_max_exceeded,m.Epeak,m.tEpeak/P,m.tfirst<0?-1:m.tfirst/P,m.n_unbound,m.rmax,bad);
    for(int i=0;i<6;i++) fprintf(frun,",%a",s[i]);
    fprintf(frun,"\n"); reb_simulation_free(r);
}
static const int MD[3]={REB_IAS15_ADAPTIVEMODE_GLOBAL,REB_IAS15_ADAPTIVEMODE_PRS23,REB_IAS15_ADAPTIVEMODE_PAIRWISE};
static const char* MN[3]={"GLOBAL","PRS23","PAIRWISE"};
static unsigned long long rng_s;
static double randu(void){ rng_s=rng_s*6364136223846793005ULL+1442695040888963407ULL; return (rng_s>>11)*(1.0/9007199254740992.0);}

static void outliers(int only){
    rng_s=2026122801ULL;
    for(int i=0;i<1000;i++){
        double m_bin=pow(10.0,-16.0+14.0*randu()),q=pow(10.0,-3.0+3.0*randu()),R=0.5*pow(80.0,randu()),eo=0.6*randu();
        double rh=R*(1.0-eo)*pow(m_bin/3.0,1.0/3.0),frac=0.005*pow(60.0,randu()),ri=frac*rh,ei=0.95*randu();
        double inc=acos(2.0*randu()-1.0),Om=2.0*M_PI*randu(),om=2.0*M_PI*randu(),Mi=2.0*M_PI*randu(),Mo=2.0*M_PI*randu();
        double P=2.0*M_PI*sqrt(ri*ri*ri/m_bin);
        if(i!=only) continue;
        IC t={m_bin,q,R,eo,ri,ei,inc,Om,om,Mi,Mo}; char id[32],fn[96]; sprintf(id,"triple_%d",i);
        fprintf(stderr,"%s frac_hill=%.4f\n",id,frac);
        dump_ic(id,&t,P);
        for(int k=0;k<3;k++) for(int b=0;b<2;b++){                               /* reproduce CSV; then boosted frame */
            sprintf(fn,"data/steps_%d_%s%s.txt",i,MN[k],b?"_boost":"");
            run(id,b?"adaptive_boosted":"adaptive",&t,P,10,MD[k],MN[k],1e-9,0.01*P,50000,b,k?fn:NULL);
        }
        double T=10.0*P,dr=P/1000.0,dp=P*pow(1.0-ei,1.5)/200.0; if(dp<dr)dr=dp; if(dr<T/300000.0)dr=T/300000.0;
        for(int k=-3;k<=2;k++) for(int b=0;b<2;b++)                               /* fixed-step ladder: /25../800 */
            run(id,b?"fixed_boosted":"fixed",&t,P,10,MD[1],"FIXED",0.0,dr*pow(2.0,-k),1300000,b,(i==75&&k==0&&!b)?"data/steps_75_FIXED200.txt":NULL);
        for(int d=5;d<=12;d++) for(int b=0;b<2;b++)                               /* PAIRWISE tolerance ladder */
            run(id,b?"eps_boosted":"eps",&t,P,10,MD[2],"PAIRWISE",pow(10.0,-d),0.01*P,50000,b,NULL);
        for(int k=0;k<64;k++) for(int m=1;m<3;m++) for(int b=0;b<2;b++)           /* identical physics, only dt0 varied */
            run(id,b?"dt0_boosted":"dt0",&t,P,10,MD[m],MN[m],1e-9,0.01*P*(0.85+0.30*k/63.0),50000,b,NULL);
    }
}
static void physical(int only){
    struct { const char* n; double mb,q,R,eo,a,e,Mo; int longrun; } C[6]={
        {"didymoslike_peri",2.655e-19+2.16e-21,2.16e-21/2.655e-19,1.644,0.384,2.0*7.948e-9,0.5,0,0},
        {"icy_1e14",1e-14,1.0,10.0,0.0,1e-5,0.5,0,0},
        {"didymos_e0_peri",2.655e-19+2.16e-21,2.16e-21/2.655e-19,1.644,0.384,7.948e-9,0.0,0,1},
        {"didymos_e0_apo",2.655e-19+2.16e-21,2.16e-21/2.655e-19,1.644,0.384,7.948e-9,0.0,M_PI,1},
        {"didymos_e0.03_peri",2.655e-19+2.16e-21,2.16e-21/2.655e-19,1.644,0.384,7.948e-9,0.03,0,1},
        {"didymos_e0.03_apo",2.655e-19+2.16e-21,2.16e-21/2.655e-19,1.644,0.384,7.948e-9,0.03,M_PI,1}};
    for(int c=only;c==only;c++) for(int s=0;s<20;s++){
        double mb=C[c].mb; if(c==1) mb=2.0*5e-15;
        IC t={mb,C[c].q,C[c].R,C[c].eo,C[c].a,C[c].e,0,0,0,2.0*M_PI*s/20.0,C[c].Mo};
        double P=2.0*M_PI*sqrt(C[c].a*C[c].a*C[c].a/mb), dt0=0.01*P*(0.85+0.30*(s/19.0));
        char id[64]; sprintf(id,"%s_s%02d",C[c].n,s); dump_ic(id,&t,P);
        double N[3]={10,20,300};
        for(int k=0;k<(C[c].longrun?3:2);k++) for(int m=0;m<3;m++)
            run(id,"physical",&t,P,N[k],MD[m],MN[m],1e-9,dt0,50000,0,NULL);
    }
}
static void aext(void){
    FILE* f=fopen("data/runs_aext.csv","w");
    fprintf(f,"# rebound=%s T=10P G*M=1 a0=1; a_ext = common acceleration per particle along +x, units GM/a0^2; energies per unit reduced mass\n",reb_githash_str);
    fprintf(f,"ecc,mode,a_ext,completed,stalled,t_over_T,steps,floor_hits,rel_pos_err,E_final,E_peak,t_Epeak_P,t_first_unbound_P,n_unbound_steps,a_rel,e_rel,r_over_r0,rmax_over_r0,E_quant\n");
    const double P=2.0*M_PI,T=10.0*P;
    for(int ei=0;ei<2;ei++) for(int k=0;k<4;k++) for(int j=-1;j<=40;j++){
        double e=ei?0.7:0.0,r0=1.0-e,v0=sqrt((1.0+e)/(1.0-e)); g_aext=j<0?0.0:pow(10.0,-2.0+10.0*j/40.0);
        struct reb_simulation* r=reb_simulation_create(); reb_simulation_set_integrator(r,"ias15");
        struct reb_integrator_ias15_state* st=r->integrator.state;
        st->adaptive_mode=k<3?MD[k]:MD[1]; st->epsilon=k<3?1e-9:0.0; st->min_dt=1e-13;
        struct reb_particle p0={0},p1={0}; p0.m=p1.m=0.5; p0.x=-0.5*r0;p0.vy=-0.5*v0;p1.x=0.5*r0;p1.vy=0.5*v0;
        reb_simulation_add(r,p0);reb_simulation_add(r,p1);
        Mon m={.i1=0,.i2=1,.GM=1.0,.cap=50000,.wall_cap=120,.tmax=T,.dt_min=INFINITY,.Epeak=-INFINITY,.tfirst=-1};
        clock_gettime(CLOCK_MONOTONIC,&m.t0); r->extras=&m; r->heartbeat=hb; r->additional_forces=af_x;
        r->dt=k<3?0.05*pow(1.0-e,1.5):P/200.0;
        int rc=reb_simulation_integrate(r,T);
        int done=(rc==REB_STATUS_SUCCESS)&&!m.stalled&&r->t>=T*(1-1e-10);
        double s[6],rr; rel(r,&m,s); double E=Erel(s,1.0,&rr),v=sqrt(s[3]*s[3]+s[4]*s[4]+s[5]*s[5]);
        double dx=s[0]-r0, err=sqrt(dx*dx+s[1]*s[1]+s[2]*s[2])/r0, a=-0.5/E;
        double rv=s[0]*s[3]+s[1]*s[4]+s[2]*s[5],ec=0; for(int c=0;c<3;c++){double q=(v*v-1.0/rr)*s[c]-rv*s[3+c]; ec+=q*q;} ec=sqrt(ec);
        /* one-ulp spacing of the inertial x, vx at the final state propagated linearly into E_rel */
        double ux=nextafter(fabs(r->particles[0].x),INFINITY)-fabs(r->particles[0].x), uv=nextafter(fabs(r->particles[0].vx),INFINITY)-fabs(r->particles[0].vx);
        fprintf(f,"%.1f,%s,%.6g,%d,%d,%.12f,%llu,%ld,%.6e,%.9e,%.9e,%.4f,%.4f,%ld,%.6e,%.6e,%.6e,%.6e,%.3e\n",e,k<3?MN[k]:"FIXED_P200",g_aext,done,m.stalled,r->t/T,
            (unsigned long long)r->steps_done,m.floor_hits,err,E,m.Epeak,m.tEpeak/P,m.tfirst<0?-1:m.tfirst/P,m.n_unbound,a,ec,rr/r0,m.rmax/r0,v*uv+ux/(rr*rr));
        reb_simulation_free(r);
    }
    fclose(f);
}
int main(int argc,char**argv){ /* argv[1]: 75 | 482 | 553 | physical0..physical5 | aext */
    if(argc!=2) return 2;
    if(!strcmp(argv[1],"aext")){aext(); return 0;}
    char fn[96];
    sprintf(fn,"data/part_ics_%s.csv",argv[1]); fic=fopen(fn,"w"); sprintf(fn,"data/part_runs_%s.csv",argv[1]); frun=fopen(fn,"w");
    fprintf(fic,"# rebound=%s\nid,P,m1,m2",reb_githash_str);
    const char* bn[3]={"s","b1","b2"}; for(int i=0;i<3;i++) fprintf(fic,",%s_x,%s_y,%s_z,%s_vx,%s_vy,%s_vz",bn[i],bn[i],bn[i],bn[i],bn[i],bn[i]);
    fprintf(fic,",id_x,id_y,id_z,id_vx,id_vy,id_vz\n");
    fprintf(frun,"# rebound=%s\nid,tag,mode,eps,dt0_over_P,norb,step_cap,completed,stalled,status,t_hex,T_hex,steps,floor_hits,dt_min_over_P,iter_exceeded,E_peak,t_Epeak_P,t_first_unbound_P,n_unbound_steps,r_max,boost_inexact,x,y,z,vx,vy,vz\n",reb_githash_str);
    if(!strncmp(argv[1],"physical",8)) physical(argv[1][8]-'0'); else outliers(atoi(argv[1])); fclose(fic); fclose(frun); return 0;
}
