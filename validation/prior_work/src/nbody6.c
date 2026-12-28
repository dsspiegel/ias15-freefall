/* Larger-N check of the literature rules. Guards: step cap 20000, 60 s wall cap, min_dt floor counter, completion check. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "rebound.h"
static unsigned long long s; static double u(void){ s=s*6364136223846793005ULL+1442695040888963407ULL; return (s>>11)*(1.0/9007199254740992.0);}
static struct timespec t0; static int capped; static long fl; static double dmin, tmax;
static void hb(struct reb_simulation* r){ struct timespec n; clock_gettime(CLOCK_MONOTONIC,&n); struct reb_integrator_ias15_state* st=r->integrator.state;
  if(r->steps_done>0&&r->t<tmax*(1-1e-10)){ double d=fabs(r->dt_last_done); if(d<dmin)dmin=d; if(d<=st->min_dt*(1+1e-9)) fl++; }
  if(r->t<tmax&&(r->steps_done>=20000||n.tv_sec-t0.tv_sec>60)){capped=1;r->status=REB_STATUS_USER;} }
static void sph(double R,double*v){double c=2*u()-1,p=2*M_PI*u(),q=sqrt(1-c*c);v[0]=R*q*cos(p);v[1]=R*q*sin(p);v[2]=R*c;}
static void setup(struct reb_simulation* r,int kind,int N,int sd){ s=2026122950ULL+1000*kind+17*N+sd; for(int k=0;k<10;k++)u();
  if(kind==0){ reb_simulation_add_fmt(r,"m",1.0); for(int i=1;i<N;i++) reb_simulation_add_fmt(r,"m a e inc Omega omega M",1e-9,1+9*(i-1+0.5*u())/(double)N,0.02*u(),0.01*u(),2*M_PI*u(),2*M_PI*u(),2*M_PI*u()); }
  else { for(int i=0;i<N;i++){ double x[3],v[3],X; do X=u(); while(X>0.95||X<1e-3); double R=1/sqrt(pow(X,-2./3.)-1); sph(R,x); double q,g; do{q=u();g=0.1*u();}while(g>q*q*pow(1-q*q,3.5)); sph(q*sqrt(2.)*pow(1+R*R,-0.25),v);
      struct reb_particle p={0}; p.m=1./N;p.x=x[0];p.y=x[1];p.z=x[2];p.vx=v[0];p.vy=v[1];p.vz=v[2]; reb_simulation_add(r,p);} if(kind==2) r->softening=0.05; reb_simulation_move_to_com(r);} }
int main(void){ const char* K[3]={"disk","plummer","plummer_soft"}; int Ns[4]={5,20,50,200}; int M[5]={2,4,5,6,7}; const char* NM[5]={"PRS23","PAIRWISE","RELPRS","KEPPAIR","TIDAL"};
  printf("system,N,seed,mode,T,completed,t_over_T,steps,dt_min,min_dt_hits,dE_over_E\n");
  for(int k=0;k<3;k++) for(int n=0;n<4;n++) for(int sd=0;sd<5;sd++) for(int m=0;m<5;m++){ int N=Ns[n]; struct reb_simulation* r=reb_simulation_create(); reb_simulation_set_integrator(r,"ias15");
    struct reb_integrator_ias15_state* st=r->integrator.state; *(int*)&st->adaptive_mode=M[m]; st->epsilon=1e-9; st->min_dt=1e-13; setup(r,k,N,sd); tmax=k?(N>50?0.3:1.0):(N>50?30:100); r->dt=1e-3; r->heartbeat=hb; capped=0;fl=0;dmin=INFINITY; clock_gettime(CLOCK_MONOTONIC,&t0);
    double E=reb_simulation_energy(r); int rc=reb_simulation_integrate(r,tmax); double E1=reb_simulation_energy(r); int ok=rc==REB_STATUS_SUCCESS&&!capped;
    printf("%s,%d,%d,%s,%g,%d,%.4g,%llu,%.3e,%ld,%.3e\n",K[k],N,sd,NM[m],tmax,ok,r->t/tmax,(unsigned long long)r->steps_done,dmin,fl,ok?fabs((E1-E)/E):NAN); fflush(stdout); reb_simulation_free(r);} return 0; }
