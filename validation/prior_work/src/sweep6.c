/* Literature timestep rules vs PAIRWISE inside IAS15. usage (cwd = seedX/): sweep6 ics SEED | sweep6 runs SEED
 * Every run: step cap 50,000 and 120 s wall cap (heartbeat), min_dt = 1e-13 P with floor counter, completion check. */
#define main session5_main
#include "../../session5_diagnostics/src/rebound_runs.c"
#undef main
#include <pthread.h>
#include <stdatomic.h>
#define NT 1000
#define NTH 7
#define NM 6
static const double EPSV[9]={1e-4,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10,1e-11,1e-12};
static const int MODE[NM]={1,2,4,5,6,7}; static const char* NAME[NM]={"GLOBAL","PRS23","PAIRWISE","RELPRS","KEPPAIR","TIDAL"};
static IC ics[NT]; static double PB[NT],RH[NT]; static char* out[NT]; static atomic_int nxt; static _Thread_local long nf;
static void cnt(struct reb_simulation* r){ (void)r; nf++; }
static void gen(unsigned long long seed){ rng_s=seed; for(int i=0;i<NT;i++){
    double m_bin=pow(10.0,-16.0+14.0*randu()),q=pow(10.0,-3.0+3.0*randu()),R=0.5*pow(80.0,randu()),eo=0.6*randu();
    double rh=R*(1.0-eo)*pow(m_bin/3.0,1.0/3.0),frac=0.005*pow(60.0,randu()),ri=frac*rh,ei=0.95*randu();
    double inc=acos(2.0*randu()-1.0),Om=2.0*M_PI*randu(),om=2.0*M_PI*randu(),Mi=2.0*M_PI*randu(),Mo=2.0*M_PI*randu();
    PB[i]=2.0*M_PI*sqrt(ri*ri*ri/m_bin); RH[i]=rh; ics[i]=(IC){m_bin,q,R,eo,ri,ei,inc,Om,om,Mi,Mo}; } }
static int one(char* o,int i,int k,double eps,int boosted){
    const double P=PB[i],T=10.0*P; struct reb_simulation* r=reb_simulation_create(); reb_simulation_set_integrator(r,"ias15");
    struct reb_integrator_ias15_state* st=r->integrator.state; *(int*)&st->adaptive_mode=MODE[k]; st->epsilon=eps; st->min_dt=1e-13*P; setup(r,&ics[i]);
    int bad=boosted?boost(r):0;
    Mon m={.i1=1,.i2=2,.GM=r->particles[1].m+r->particles[2].m,.cap=50000,.wall_cap=120,.tmax=T,.dt_min=INFINITY,.Epeak=-INFINITY,.tfirst=-1};
    clock_gettime(CLOCK_MONOTONIC,&m.t0); r->extras=&m; r->heartbeat=hb; r->additional_forces=cnt; nf=0; r->dt=0.01*P;
    int rc=reb_simulation_integrate(r,T); int done=(rc==REB_STATUS_SUCCESS)&&!m.stalled&&fabs(r->t-T)<=1e-14*T; double s[6]; rel(r,&m,s);
    int n=sprintf(o,"%d,%s,%g,%d,%d,%.6g,%llu,%ld,%ld,%llu,%d",i,NAME[k],eps,boosted,done,r->t/T,(unsigned long long)r->steps_done,nf,m.floor_hits,(unsigned long long)st->iterations_max_exceeded,bad);
    for(int c=0;c<3;c++) n+=sprintf(o+n,",%a",s[c]);
    n+=sprintf(o+n,"\n"); reb_simulation_free(r); return n; }
static void* w(void* a){ (void)a; int i; while((i=atomic_fetch_add(&nxt,1))<NT){ char* o=out[i]=malloc(110*400); int n=0;
    for(int e=0;e<9;e++) for(int k=0;k<NM;k++) n+=one(o+n,i,k,EPSV[e],0);
    for(int e=0;e<9;e++) for(int k=1;k<NM;k++) n+=one(o+n,i,k,EPSV[e],1); } return NULL; }
int main(int argc,char** argv){ if(argc!=3) return 2; unsigned long long seed=strtoull(argv[2],0,10); gen(seed);
    if(!strcmp(argv[1],"ics")){ FILE* f=fopen("data/ics1000.csv","w"); fprintf(f,"# seed=%llu; hex-float FP64 states\nidx,e_in,r_hill,r_in,q,R_out,m_bin,P,m1,m2",seed);
        const char* bn[3]={"s","b1","b2"}; for(int i=0;i<3;i++) fprintf(f,",%s_x,%s_y,%s_z,%s_vx,%s_vy,%s_vz",bn[i],bn[i],bn[i],bn[i],bn[i],bn[i]);
        fprintf(f,"\n"); for(int i=0;i<NT;i++){ struct reb_simulation* r=reb_simulation_create(); setup(r,&ics[i]);
            fprintf(f,"%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%a,%a,%a",i,ics[i].e_in,RH[i],ics[i].r_in,ics[i].q,ics[i].R_out,ics[i].m_bin,PB[i],r->particles[1].m,r->particles[2].m);
            for(int k=0;k<3;k++){struct reb_particle*p=&r->particles[k]; fprintf(f,",%a,%a,%a,%a,%a,%a",p->x,p->y,p->z,p->vx,p->vy,p->vz);} fprintf(f,"\n"); reb_simulation_free(r); }
        fclose(f); return 0; }
    pthread_t t[NTH]; for(int k=0;k<NTH;k++) pthread_create(&t[k],NULL,w,NULL); for(int k=0;k<NTH;k++) pthread_join(t[k],NULL);
    FILE* f=fopen("data/runs.csv","w"); fprintf(f,"# base=79cf263+patch_modes.py seed=%llu T=10P cap=50000 steps, 120 s; min_dt=1e-13P\nidx,mode,eps,boosted,completed,t_over_T,steps,force_evals,min_dt_hit,iter_exceeded,boost_inexact,x,y,z\n",seed);
    for(int i=0;i<NT;i++) fputs(out[i],f);
    fclose(f); return 0; }
