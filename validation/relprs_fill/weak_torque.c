/* Codex (OpenAI). Session 12 matched driver with explicit production modes.
 * Emit each accepted interval, then the deterministic result and final state. */
#define _GNU_SOURCE
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#include "rebound.h"

_Static_assert(REB_IAS15_ADAPTIVEMODE_RELPRS == 5, "RELPRS enum");
extern unsigned long long force_calls, rejected, floor_clamps, pairwins;
static double stop, start, prev, sp, cp, hpass;
static int stalled, wall, hits, npass;
static double now(void){
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec+1e-9*t.tv_nsec;
}
static void guard(struct reb_simulation *r){
    struct reb_integrator_ias15_state *st=r->integrator.state;
    if(r->steps_done) printf("@ %.17g %.17g\n",r->t,r->dt_last_done);
    struct reb_particle a=r->particles[1],b=r->particles[2];
    double g=(a.x-b.x)*(a.vx-b.vx)+(a.y-b.y)*(a.vy-b.vy)+(a.z-b.z)*(a.vz-b.vz);
    if(r->steps_done && prev<0 && g>=0){
        double ph=2*M_PI*prev/(prev-g);
        sp+=sin(ph); cp+=cos(ph); npass++; hpass+=r->dt_last_done;
    }
    prev=g;
    if(r->steps_done && fabs(r->dt_last_done)<=st->min_dt*(1+1e-10)) hits++;
    if(r->t<stop && (r->steps_done>=150000 || now()-start>15)){
        stalled=1; wall=now()-start>15; r->status=REB_STATUS_USER;
    }
}
int main(int argc,char **argv){
    if(argc!=2) return 2;
    int mode;
    if(!strcmp(argv[1],"GLOBAL")) mode=REB_IAS15_ADAPTIVEMODE_GLOBAL;
    else if(!strcmp(argv[1],"PRS23")) mode=REB_IAS15_ADAPTIVEMODE_PRS23;
    else if(!strcmp(argv[1],"PAIRWISE")) mode=REB_IAS15_ADAPTIVEMODE_PAIRWISE;
    else if(!strcmp(argv[1],"RELPRS")) mode=REB_IAS15_ADAPTIVEMODE_RELPRS;
    else return 2;
    double eps,dt,floor;
    if(scanf("%lf%lf%lf%lf",&eps,&dt,&floor,&stop)!=4 ||
       eps!=1e-9 || !(dt>0 && floor>0 && stop>0)) return 2;
    struct reb_simulation *r=reb_simulation_create();
    reb_simulation_set_integrator(r,"ias15");
    struct reb_integrator_ias15_state *st=r->integrator.state;
    st->adaptive_mode=mode;
    st->epsilon=eps; st->min_dt=floor; r->dt=dt; r->G=1.;
    for(int i=0;i<3;i++){
        struct reb_particle p={0};
        if(scanf("%lf%lf%lf%lf%lf%lf%lf",&p.m,&p.x,&p.y,&p.z,&p.vx,&p.vy,&p.vz)!=7) return 2;
        reb_simulation_add(r,p);
    }
    r->heartbeat=guard;
    start=now();
    int rc=reb_simulation_integrate(r,stop);
    int ok=rc==REB_STATUS_SUCCESS && !stalled && r->t==stop;
    for(size_t i=0;i<r->N;i++){
        struct reb_particle p=r->particles[i];
        if(!isfinite(p.x+p.y+p.z+p.vx+p.vy+p.vz)) ok=0;
    }
    printf("%d %d %d %d %.17g %llu %llu %llu %llu %d %llu %llu %d %.17g %.17g %.17g",
        ok,rc,stalled,wall,r->t,force_calls,(unsigned long long)r->steps_done,rejected,floor_clamps,hits,
        (unsigned long long)st->iterations_max_exceeded,pairwins,npass,hpass,sp,cp);
    for(size_t i=0;i<r->N;i++){
        struct reb_particle p=r->particles[i];
        printf(" %.17g %.17g %.17g %.17g %.17g %.17g",p.x,p.y,p.z,p.vx,p.vy,p.vz);
    }
    puts("");
    reb_simulation_free(r);
    return ferror(stdout);
}
