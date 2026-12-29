// Codex (OpenAI). Positive masses, internal Newtonian gravity, unit G.
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "rebound.h"
#include "stats.h"
static double stop,start;
static int stalled,hits,npass;
static double prev,sp,cp,hpass,hmax;
static double now(void){
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec+1e-9*t.tv_nsec;
}
static void guard(struct reb_simulation *r){
    struct reb_integrator_ias15_state *st=r->integrator.state;
    if(r->N==3){
        if(r->steps_done) printf("@ %.17g %.17g\n",r->t,r->dt_last_done);
        struct reb_particle a=r->particles[1],b=r->particles[2];
        double g=(a.x-b.x)*(a.vx-b.vx)+(a.y-b.y)*(a.vy-b.vy)+(a.z-b.z)*(a.vz-b.vz);
        if(r->steps_done && prev<0 && g>=0){
            double ph=2*M_PI*prev/(prev-g);
            sp+=sin(ph);cp+=cos(ph);npass++;hpass+=r->dt_last_done;
            hmax=fmax(hmax,r->dt_last_done);
        }
        prev=g;
    }
    if(r->steps_done && fabs(r->dt_last_done)<=st->min_dt*(1+1e-10)) hits++;
    if(r->t<stop && (r->steps_done>=150000 || now()-start>15)){
        stalled=1;r->status=REB_STATUS_USER;
    }
}
int main(int argc,char **argv){
    int n,p,audit;
    double b,eps,dt,floor;
    while(scanf("%d %d %lf %lf %lf %lf %lf %d",&n,&p,&b,&eps,&dt,&floor,&stop,&audit)==8){
        struct reb_simulation *r=reb_simulation_create();
        reb_simulation_set_integrator(r,"ias15");
        struct reb_integrator_ias15_state *st=r->integrator.state;
        st->adaptive_mode=argv[1][0]==71?1:argv[1][1]==82?2:4;
        st->epsilon=eps;st->min_dt=floor;
        r->dt=dt;
        for(int i=0;i<n;i++){
            struct reb_particle t={0};
            if(scanf("%lf %lf %lf %lf %lf %lf %lf",&t.m,&t.x,&t.y,&t.z,&t.vx,&t.vy,&t.vz)!=7)abort();
            reb_simulation_add(r,t);
        }
        r->heartbeat=guard;
        stalled=hits=npass=0;sp=cp=hpass=hmax=prev=0.;
        z9=(struct stats9){.p=p,.b=b,.audit=audit};
        start=now();
        int rc=reb_simulation_integrate(r,stop);
        double sec=now()-start;
        int ok=rc==REB_STATUS_SUCCESS && !stalled && r->t==stop;
        for(size_t i=0;i<r->N;i++){
            struct reb_particle t=r->particles[i];
            if(!isfinite(t.x+t.y+t.z+t.vx+t.vy+t.vz))ok=0;
        }
        printf("%d %d %d %.17g %.17g %d %d %d %d %d %d %d %d %.17g %d %.17g %.17g %.17g %.17g %.17g",
            ok,rc,stalled,r->t,sec,z9.forces,z9.attempts-z9.rejected,z9.rejected,z9.clamps,hits,
            (int)st->iterations_max_exceeded,z9.pairs,z9.checks,z9.oracle_err,(int)r->steps_done,
            z9.torque[0],z9.torque[1],z9.torque[2],z9.h16,z9.maxh);
        for(size_t i=0;i<r->N;i++){
            struct reb_particle t=r->particles[i];
            printf(" %.17g %.17g %.17g %.17g %.17g %.17g",t.x,t.y,t.z,t.vx,t.vy,t.vz);
        }
        printf(" %d %.17g %.17g %.17g %.17g",npass,hpass,hmax,sp,cp);
        puts("");fflush(stdout);reb_simulation_free(r);
    }
}
