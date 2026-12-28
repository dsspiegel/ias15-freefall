/* Session 7 driver.  Usage: run7 probe | pair | rerun K S0 S1 | ref K S0 S1  (K=0 disk, 1 plummer; starts S0..S1-1; data/shards must exist).
   Guards on every run: 20000-step cap (200000 for refs), wall cap, min_dt floor counter, completion check.
   setup(), u(), sph() are copied verbatim from validation/prior_work/src/nbody6.c. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "rebound.h"
#include "s7_eval.h"
extern void (*s7_probe)(struct reb_simulation*, size_t, const double*, const double*, const double*, const double*, const double*, const double* const*, double, double, int);
static unsigned long long s; static double u(void){ s=s*6364136223846793005ULL+1442695040888963407ULL; return (s>>11)*(1.0/9007199254740992.0);}
static struct timespec t0; static int capped; static long fl; static double dmin, tmax, wallcap=60; static unsigned long long stepcap=20000;
static void hb(struct reb_simulation* r){ struct timespec n; clock_gettime(CLOCK_MONOTONIC,&n); struct reb_integrator_ias15_state* st=r->integrator.state;
  if(r->steps_done>0&&r->t<tmax*(1-1e-10)){ double d=fabs(r->dt_last_done); if(d<dmin)dmin=d; if(d<=st->min_dt*(1+1e-9)) fl++; }
  if(r->t<tmax&&(r->steps_done>=stepcap||n.tv_sec-t0.tv_sec>wallcap)){capped=1;r->status=REB_STATUS_USER;} }
static void sph(double R,double*v){double c=2*u()-1,p=2*M_PI*u(),q=sqrt(1-c*c);v[0]=R*q*cos(p);v[1]=R*q*sin(p);v[2]=R*c;}
static void setup(struct reb_simulation* r,int kind,int N,int sd){ s=2026122950ULL+1000*kind+17*N+sd; for(int k=0;k<10;k++)u();
  if(kind==0){ reb_simulation_add_fmt(r,"m",1.0); for(int i=1;i<N;i++) reb_simulation_add_fmt(r,"m a e inc Omega omega M",1e-9,1+9*(i-1+0.5*u())/(double)N,0.02*u(),0.01*u(),2*M_PI*u(),2*M_PI*u(),2*M_PI*u()); }
  else { for(int i=0;i<N;i++){ double x[3],v[3],X; do X=u(); while(X>0.95||X<1e-3); double R=1/sqrt(pow(X,-2./3.)-1); sph(R,x); double q,g; do{q=u();g=0.1*u();}while(g>q*q*pow(1-q*q,3.5)); sph(q*sqrt(2.)*pow(1+R*R,-0.25),v);
      struct reb_particle p={0}; p.m=1./N;p.x=x[0];p.y=x[1];p.z=x[2];p.vx=v[0];p.vy=v[1];p.vz=v[2]; reb_simulation_add(r,p);} if(kind==2) r->softening=0.05; reb_simulation_move_to_com(r);} }
static const char* K[2]={"disk","plummer"};
static const char* name(int m){ switch(m){case 2:return "PRS23";case 4:return "PAIRWISE";case 5:return "RELPRS";case 8:return "P1";case 9:return "P1+REL";case 10:return "P1+REL*stretch";case 11:return "P1+MUT";case 12:return "P1+MUT*stretch";case 13:return "P1+REL+rescue.25";case 14:return "P1+REL+rescue1";} return "?"; }
/* ---- probe ---- */
static FILE *fs,*fm; static const char* tag; static int psd,pmode; static long pstep, attempts, rejected; static double worst; static int full;
#define NR 6
static const int RM[NR]={9,10,11,12,13,14}; static const char* RN[NR]={"REL","RELst","MUT","MUTst","REL25","REL100"};
static void analytic(struct reb_simulation* r,size_t N,const struct s7_part*P,double (*a)[9]){ /* Newtonian acc, jerk, snap at the endpoint state */
  double (*ac)[3]=calloc(N,sizeof(*ac)); memset(a,0,N*sizeof(*a));
  for(int pass=0;pass<2;pass++) for(size_t i=0;i<N;i++) for(size_t j=0;j<N;j++) if(i!=j){ double d[3],v[3],g=r->G*r->particles[j].m,r2=0,dv=0,v2=0; for(int k=0;k<3;k++){ d[k]=(P[j].x0[k]-P[i].x0[k])+(P[j].dx[k]-P[i].dx[k]); v[k]=(P[j].v0[k]-P[i].v0[k])+(P[j].dv[k]-P[i].dv[k]); r2+=d[k]*d[k]; dv+=d[k]*v[k]; v2+=v[k]*v[k]; }
     double r3=g/(r2*sqrt(r2)); if(!pass){ for(int k=0;k<3;k++) ac[i][k]+=r3*d[k]; continue; }
     double al=dv/r2, A[3], da=0; for(int k=0;k<3;k++){A[k]=ac[j][k]-ac[i][k]; da+=d[k]*A[k];} double be=(v2+da)/r2+al*al;
     for(int k=0;k<3;k++){ double J=v[k]-3*al*d[k]; a[i][k]+=r3*d[k]; a[i][3+k]+=r3*J; a[i][6+k]+=r3*(A[k]-6*al*J-3*be*d[k]); } }
  free(ac); }
static double relan(const double*p,const double*q){ double A=0,J=0,S=0; for(int k=0;k<3;k++){A+=(q[k]-p[k])*(q[k]-p[k]);J+=(q[3+k]-p[3+k])*(q[3+k]-p[3+k]);S+=(q[6+k]-p[6+k])*(q[6+k]-p[6+k]);} return 2*A/(J+sqrt(A*S)); }
static void probe(struct reb_simulation* r,size_t N,const double*x0,const double*v0,const double*a0,const double*csx,const double*csv,const double*const*b,double T,double dt_new,int acc){
  attempts++; if(!acc){rejected++;return;} pstep++; if(!full) return;
  struct s7_part* P=malloc(N*sizeof(*P)); s7_fill(P,N,x0,v0,a0,csx,csv,b,T); double p1=INFINITY,prs=INFINITY; int i1=-1;
  for(size_t i=0;i<N;i++){ P[i].gm=r->G*r->particles[i].m; double A=s7_n(P[i].a),J=s7_n(P[i].j),S=s7_n(P[i].s),C=s7_n(P[i].c),t=s7_resc(A,J,S,C,0.25),q=2*A*A/(J*J+A*S); if(isnormal(t)&&t<p1){p1=t;i1=(int)i;} if(isnormal(q)&&q<prs)prs=q; }
  double m[NR]; int I[NR],Jx[NR]; for(int k=0;k<NR;k++){m[k]=INFINITY;I[k]=Jx[k]=-1;}
  size_t np=N*(N-1)/2,c=0; double* chi=malloc(np*sizeof(double)); double* rel=malloc(np*sizeof(double)); double relnostar=INFINITY; long zeroA=0;
  double (*an)[9]=malloc(N*sizeof(*an)); analytic(r,N,P,an); double relA=INFINITY;
  for(size_t i=0;i<N;i++) for(size_t j=i+1;j<N;j++){ struct s7_pair o=s7_eval(P+i,P+j); for(int k=0;k<NR;k++){ double t=s7_pick(&o,RM[k]); if(isnormal(t)&&t<m[k]){m[k]=t;I[k]=(int)i;Jx[k]=(int)j;} }
    if(o.A==0) zeroA++; double den=s7_n(P[i].a)+s7_n(P[j].a); chi[c]=den>0?o.A/den:NAN; rel[c++]=o.rel; if(!(tag==K[0]&&i==0)&&isnormal(o.rel)&&o.rel<relnostar) relnostar=o.rel; double q=relan(an[i],an[j]); if(isnormal(q)&&q<relA) relA=q; }
  double F=pow(5040e-9,1./7.), pw=fmin(p1,m[3]); long nres=0; for(size_t k=0;k<np;k++) if(isnormal(rel[k])&&rel[k]<pw*(1-1e-12)) nres++;
  double mine=pmode==5?m[0]:pmode==2?prs:pmode==4||pmode==12?pw:pmode==11?fmin(p1,m[2]):pmode==9?fmin(p1,m[0]):NAN; double er=fabs(sqrt(mine)*F/dt_new-1); if(er>worst) worst=er;
  fprintf(fs,"%s,%d,%s,%ld,%.10g,%.10g,%.10g,%.6e,%.10g,%.10g,%d",tag,psd,name(pmode),pstep,r->t+T,T,dt_new,er,F*sqrt(prs),F*sqrt(p1),i1); for(int k=0;k<NR;k++) fprintf(fs,",%.10g",F*sqrt(m[k])); fprintf(fs,",%.10g,%.10g,%ld,%ld\n",F*sqrt(relnostar),F*sqrt(relA),nres,zeroA);
  for(int k=0;k<NR;k++){ if(I[k]<0) continue; int i=I[k],j=Jx[k]; struct s7_pair o=s7_eval(P+i,P+j); double x=o.A/(s7_n(P[i].a)+s7_n(P[j].a)); long lo=0; for(size_t q=0;q<np;q++) if(chi[q]<x) lo++;
    fprintf(fm,"%s,%d,%s,%ld,%s,%d,%d,%d,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",tag,psd,name(pmode),pstep,RN[k],i,j,tag==K[0]&&i==0,r->particles[i].m,r->particles[j].m,o.d,o.V,o.A,o.J,o.S,x,(double)lo/np,o.mu/(o.d*o.d*o.A),o.J*o.J/(o.A*o.S),F*sqrt(o.rel),F*sqrt(o.raw),sqrt(o.w2),F*sqrt(o.str),F*sqrt(relan(an[i],an[j]))); }
  free(an);free(rel);free(chi);free(P); }
static struct reb_simulation* mk(int k,int sd,int mode,double eps){ struct reb_simulation* r=reb_simulation_create(); reb_simulation_set_integrator(r,"ias15"); struct reb_integrator_ias15_state* st=r->integrator.state; *(int*)&st->adaptive_mode=mode; st->epsilon=eps; st->min_dt=1e-13; setup(r,k,200,sd); tmax=k?0.3:30; r->dt=1e-3; r->heartbeat=hb; return r; }
static int go(struct reb_simulation* r){ capped=0;fl=0;dmin=INFINITY;pstep=attempts=rejected=0;worst=0; clock_gettime(CLOCK_MONOTONIC,&t0); int rc=reb_simulation_integrate(r,tmax); return rc==REB_STATUS_SUCCESS&&!capped&&fabs(r->t/tmax-1)<1e-12; }
static double el(void){ struct timespec n; clock_gettime(CLOCK_MONOTONIC,&n); return n.tv_sec-t0.tv_sec+1e-9*(n.tv_nsec-t0.tv_nsec); }
int main(int c,char**v){ const char* w=c>1?v[1]:""; s7_probe=probe;
  if(!strcmp(w,"probe")){ wallcap=1200; full=1; fs=fopen("data/steps.csv","w"); fm=fopen("data/minimizers.csv","w"); FILE* fr=fopen("data/probe_runs.csv","w");
    fprintf(fs,"system,start,controller,step,t_end,dt_done,dt_new,dt_check_relerr,dt_PRS23,dt_P1,P1_particle,dt_REL,dt_RELst,dt_MUT,dt_MUTst,dt_REL25,dt_REL100,dt_REL_nostar,dt_REL_analytic,n_pairs_REL_below_PAIRWISE,n_pairs_zero_A\n");
    fprintf(fm,"system,start,controller,step,rule,i,j,star,mi,mj,d,V,A,J,S,chi,chi_quantile,w,Q,dt_rel,dt_mut_raw,stretch_time,dt_mut_stretched,dt_rel_analytic\n");
    fprintf(fr,"system,start,controller,completed,steps,attempts,rejected,min_dt_hits,max_dt_check_relerr\n");
    int M[5]={2,4,5,9,11}; for(int k=0;k<2;k++) for(int sd=0;sd<5;sd++) for(int m=0;m<5;m++){ tag=K[k];psd=sd;pmode=M[m]; struct reb_simulation* r=mk(k,sd,M[m],1e-9); int ok=go(r); fprintf(fr,"%s,%d,%s,%d,%llu,%ld,%ld,%ld,%.3e\n",tag,sd,name(M[m]),ok,(unsigned long long)r->steps_done,attempts,rejected,fl,worst); fflush(NULL); printf("%s %d %s ok=%d steps=%llu %.1fs\n",tag,sd,name(M[m]),ok,(unsigned long long)r->steps_done,el()); fflush(stdout); reb_simulation_free(r);} }
  else if(!strcmp(w,"rerun")||!strcmp(w,"ref")){ int ref=w[2]=='f'; if(c<5) return 2; int k0=atoi(v[2]), s0=atoi(v[3]), s1=atoi(v[4]); char fn[128]; snprintf(fn,128,"data/shards/%s_states_%d_%02d.csv",w,k0,s0); FILE* f=fopen(fn,"w"); snprintf(fn,128,"data/shards/%s_runs_%d_%02d.csv",w,k0,s0); FILE* g=fopen(fn,"w"); if(!f||!g) return 3; wallcap=ref?900:120; if(ref) stepcap=200000;
    fprintf(f,"system,start,rule,eps,particle,x,y,z\n"); fprintf(g,"system,start,rule,eps,completed,t_over_T,steps,attempts,rejected,dt_min,min_dt_hits,dE_over_E,seconds\n");
    int M[10]={2,4,5,8,9,10,11,12,13,14}; double RE[3]={1e-10,1e-11,1e-12};
    for(int k=k0;k<=k0;k++) for(int sd=s0;sd<s1;sd++) for(int m=0;m<(ref?6:10);m++){ int mode=ref?(m<3?4:5):M[m]; double eps=ref?RE[m%3]:1e-9; tag=K[k]; struct reb_simulation* r=mk(k,sd,mode,eps); double E=reb_simulation_energy(r); int ok=go(r); double E1=reb_simulation_energy(r);
      fprintf(g,"%s,%d,%s,%g,%d,%.6g,%llu,%ld,%ld,%.3e,%ld,%.3e,%.3f\n",tag,sd,name(mode),eps,ok,r->t/tmax,(unsigned long long)r->steps_done,attempts,rejected,dmin,fl,fabs((E1-E)/E),el());
      if(sd<5&&ok) for(int i=0;i<200;i++) fprintf(f,"%s,%d,%s,%g,%d,%.17g,%.17g,%.17g\n",tag,sd,name(mode),eps,i,r->particles[i].x,r->particles[i].y,r->particles[i].z);
      fflush(NULL); if(m==0){printf("%s start %d\n",tag,sd);fflush(stdout);} reb_simulation_free(r);} }
  else if(!strcmp(w,"pair")){ /* star + two circular coplanar tracers, r=1 and 1+d, centred on conjunction */
    FILE* g=fopen("data/pair_runs.csv","w"); fprintf(g,"d,m,mu_over_n2d3,window,rule,completed,steps,min_dt_hits,dt_min\n"); int M[7]={2,4,5,8,9,10,11}; double D[2]={0.01,0.001},MM[4]={0,1e-18,1e-15,1e-12};
    for(int a=0;a<2;a++) for(int b=0;b<4;b++) for(int win=0;win<2;win++) for(int m=0;m<7;m++){ struct reb_simulation* r=reb_simulation_create(); reb_simulation_set_integrator(r,"ias15"); struct reb_integrator_ias15_state* st=r->integrator.state; *(int*)&st->adaptive_mode=M[m]; st->epsilon=1e-9; st->min_dt=1e-13*2*M_PI; r->heartbeat=hb; r->dt=1e-2; double d=D[a],n2=pow(1+d,-1.5),T=win?2*M_PI/(1-n2):10*2*M_PI; tmax=T;
      double f=-T/2; reb_simulation_add_fmt(r,"m",1.0); reb_simulation_add_fmt(r,"m a f primary",MM[b],1.0,f,r->particles[0]); reb_simulation_add_fmt(r,"m a f primary",MM[b],1+d,f*n2,r->particles[0]); int ok=go(r);
      fprintf(g,"%g,%g,%.3g,%s,%s,%d,%llu,%ld,%.4e\n",d,MM[b],2*MM[b]/(d*d*d),win?"synodic":"10_orbits",name(M[m]),ok,(unsigned long long)r->steps_done,fl,dmin); reb_simulation_free(r);} }
  else return 2; return 0; }
