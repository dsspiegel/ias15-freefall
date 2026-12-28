/* 1,000-triple sweep (seed 2026122801) on REBOUND 79cf263. Reuses setup/heartbeat/boost from ../src/rebound_runs.c.
 * Every run: heartbeat with step cap AND wall cap, min_dt = 1e-13 P, floor counter, completion check.
 * min_dt is inert for fixed-step runs (epsilon = 0); the heartbeat caps are the operative guard there.
 *   sweep1000 ics            -> data/ics1000.csv
 *   sweep1000 runs           -> data/runs_raw.csv   (3 modes x 9 eps inertial; PRS23+PAIRWISE x 9 eps boosted; old /200 and /400 fixed step)
 *   sweep1000 steps LIST     -> build/steps/<idx>_<mode>_<eps>.txt and data/runs_steps_rerun.csv (accepted dt logs for replay) */
#define main session5_main
#include "../../src/rebound_runs.c"
#undef main
#include <pthread.h>
#include <stdatomic.h>
#define NT 1000
#define NTH 7
static const double EPSV[9]={1e-4,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10,1e-11,1e-12};
static IC ics[NT]; static double PB[NT],RH[NT];
static char* out[NT]; static atomic_int nxt;
typedef struct{int idx,mode,boosted;double eps;}Req; static Req* rq; static int nrq; static char** rout;

static void gen(void){ rng_s=2026122801ULL;
    for(int i=0;i<NT;i++){
        double m_bin=pow(10.0,-16.0+14.0*randu()),q=pow(10.0,-3.0+3.0*randu()),R=0.5*pow(80.0,randu()),eo=0.6*randu();
        double rh=R*(1.0-eo)*pow(m_bin/3.0,1.0/3.0),frac=0.005*pow(60.0,randu()),ri=frac*rh,ei=0.95*randu();
        double inc=acos(2.0*randu()-1.0),Om=2.0*M_PI*randu(),om=2.0*M_PI*randu(),Mi=2.0*M_PI*randu(),Mo=2.0*M_PI*randu();
        PB[i]=2.0*M_PI*sqrt(ri*ri*ri/m_bin); RH[i]=rh; ics[i]=(IC){m_bin,q,R,eo,ri,ei,inc,Om,om,Mi,Mo};
    } }
static double dtref(int i){ double P=PB[i],T=10.0*P,dr=P/1000.0,dp=P*pow(1.0-ics[i].e_in,1.5)/200.0; if(dp<dr)dr=dp; if(dr<T/300000.0)dr=T/300000.0; return dr; }
/* mode 0..2 adaptive; 3 = FIXED200, 4 = FIXED400 */
static int one(char* o,int i,int mode,double eps,int boosted,const char* steplog){
    static const char* N[5]={"GLOBAL","PRS23","PAIRWISE","FIXED200","FIXED400"};
    const double P=PB[i],T=10.0*P; int fixed=mode>=3;
    struct reb_simulation* r=reb_simulation_create(); reb_simulation_set_integrator(r,"ias15");
    struct reb_integrator_ias15_state* st=r->integrator.state;
    if(!fixed) st->adaptive_mode=MD[mode];               /* fixed: library default, as in the old benchmark */
    st->epsilon=fixed?0.0:eps; st->min_dt=1e-13*P; setup(r,&ics[i]);
    int bad=boosted?boost(r):0;
    Mon m={.i1=1,.i2=2,.GM=r->particles[1].m+r->particles[2].m,.cap=mode==3?400000:mode==4?700000:50000,.wall_cap=120,.tmax=T,
        .dt_min=INFINITY,.Epeak=-INFINITY,.tfirst=-1};
    if(steplog){ m.steplog=fopen(steplog,"w"); if(!m.steplog){perror(steplog);exit(1);} }
    clock_gettime(CLOCK_MONOTONIC,&m.t0); r->extras=&m; r->heartbeat=hb; r->dt=fixed?(mode==3?dtref(i):0.5*dtref(i)):0.01*P;
    double s[6],rr; rel(r,&m,s); double E0=Erel(s,m.GM,&rr);
    int rc=reb_simulation_integrate(r,T);
    if(m.steplog) fclose(m.steplog);
    int done=(rc==REB_STATUS_SUCCESS)&&!m.stalled&&fabs(r->t-T)<=1e-14*T;
    rel(r,&m,s); double E=Erel(s,m.GM,&rr);
    int n=sprintf(o,"%d,%s,%g,%d,%d,%d,%d,%.17g,%llu,%ld,%.4e,%llu,%.12e,%.12e,%.12e,%.12e,%d",i,N[mode],fixed?0.0:eps,boosted,done,rc,m.wall,r->t/T,
        (unsigned long long)r->steps_done,m.floor_hits,m.dt_min/P,(unsigned long long)st->iterations_max_exceeded,E0,E,m.Epeak,rr,bad);
    for(int k=0;k<6;k++) n+=sprintf(o+n,",%a",s[k]);
    n+=sprintf(o+n,"\n"); reb_simulation_free(r); return n; }
static const char* HDR="idx,mode,eps,boosted,completed,status,wall_tripped,t_over_T,steps,min_dt_hit,dt_min_over_P,iter_exceeded,E0,E_final,E_peak,r_final,boost_inexact,x,y,z,vx,vy,vz\n";
static void* wruns(void* a){ (void)a; int i; while((i=atomic_fetch_add(&nxt,1))<NT){
        char* o=out[i]=malloc(60*700); int n=0;
        for(int e=0;e<9;e++) for(int k=0;k<3;k++) n+=one(o+n,i,k,EPSV[e],0,NULL);
        for(int e=0;e<9;e++) for(int k=1;k<3;k++) n+=one(o+n,i,k,EPSV[e],1,NULL);
        for(int k=3;k<5;k++) for(int b=0;b<2;b++) n+=one(o+n,i,k,0,b,NULL);
    } return NULL; }
static void* wsteps(void* a){ (void)a; int j; while((j=atomic_fetch_add(&nxt,1))<nrq){ char fn[128];
        sprintf(fn,"build/steps/%d_%d_%g.txt",rq[j].idx,rq[j].mode,rq[j].eps); rout[j]=malloc(700);
        one(rout[j],rq[j].idx,rq[j].mode,rq[j].eps,0,fn); } return NULL; }
static void go(void*(*w)(void*)){ pthread_t t[NTH]; atomic_store(&nxt,0); for(int k=0;k<NTH;k++)pthread_create(&t[k],NULL,w,NULL); for(int k=0;k<NTH;k++)pthread_join(t[k],NULL); }
int main(int argc,char** argv){
    if(argc<2) return 2;
    gen();
    if(!strcmp(argv[1],"ics")){
        fic=fopen("data/ics1000.csv","w"); fprintf(fic,"# rebound=%s seed=2026122801; hex-float FP64 states given to REBOUND; e_in,r_hill,r_in,q,R_out,m_bin decimal\n",reb_githash_str);
        fprintf(fic,"idx,e_in,r_hill,r_in,q,R_out,m_bin,P,m1,m2"); const char* bn[3]={"s","b1","b2"};
        for(int i=0;i<3;i++) fprintf(fic,",%s_x,%s_y,%s_z,%s_vx,%s_vy,%s_vz",bn[i],bn[i],bn[i],bn[i],bn[i],bn[i]);
        fprintf(fic,"\n");
        for(int i=0;i<NT;i++){ struct reb_simulation* r=reb_simulation_create(); setup(r,&ics[i]);
            fprintf(fic,"%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%a,%a,%a",i,ics[i].e_in,RH[i],ics[i].r_in,ics[i].q,ics[i].R_out,ics[i].m_bin,PB[i],r->particles[1].m,r->particles[2].m);
            for(int k=0;k<3;k++){struct reb_particle*p=&r->particles[k]; fprintf(fic,",%a,%a,%a,%a,%a,%a",p->x,p->y,p->z,p->vx,p->vy,p->vz);}
            fprintf(fic,"\n"); reb_simulation_free(r); }
        fclose(fic); return 0; }
    if(!strcmp(argv[1],"runs")){
        go(wruns); FILE* f=fopen("data/runs_raw.csv","w"); fprintf(f,"# rebound=%s seed=2026122801 T=10P caps: adaptive 50000, /200 400000, /400 700000 steps; 120 s wall; min_dt=1e-13P\n%s",reb_githash_str,HDR);
        for(int i=0;i<NT;i++) fputs(out[i],f);
        fclose(f); return 0; }
    if(!strcmp(argv[1],"steps")&&argc==3){
        FILE* l=fopen(argv[2],"r"); rq=malloc(sizeof(Req)*30000); Req q={0}; while(fscanf(l,"%d %d %lf",&q.idx,&q.mode,&q.eps)==3) rq[nrq++]=q;
        fclose(l); rout=calloc(nrq,sizeof(char*)); go(wsteps); FILE* f=fopen("data/runs_steps_rerun.csv","w"); fputs(HDR,f);
        for(int j=0;j<nrq;j++) fputs(rout[j],f);
        fclose(f); return 0; }
    return 2;
}
