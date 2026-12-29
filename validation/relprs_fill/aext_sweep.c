/* Figure 1. Adapted by Codex from validation/bench_aext_sweep_pr2.c.
 * First seven columns retain the archive's formatting for direct comparison. */
#define _GNU_SOURCE
#include "run_guard.h"
_Static_assert(REB_IAS15_ADAPTIVEMODE_RELPRS == 5, "RELPRS enum");
extern unsigned long long floor_clamps;
static double ax, last_energy, last_time, first_floor;
static unsigned long long accepted_floor;
static void snapshot(const struct reb_simulation* r){
    const struct reb_particle a=r->particles[0],b=r->particles[1];
    const double x=b.x-a.x,y=b.y-a.y,z=b.z-a.z;
    const double vx=b.vx-a.vx,vy=b.vy-a.vy,vz=b.vz-a.vz;
    last_energy=.5*(vx*vx+vy*vy+vz*vz)-r->G*(a.m+b.m)/sqrt(x*x+y*y+z*z);
    last_time=r->t;
    const struct reb_integrator_ias15_state *st=r->integrator.state;
    if(r->steps_done && fabs(r->dt_last_done)<=st->min_dt*(1.+1e-9)){
        if(!accepted_floor) first_floor=r->t;
        accepted_floor++;
    }
}
static void uniform(struct reb_simulation* r){
    for (size_t i=0; i<r->N; ++i) r->particles[i].ax += ax;
}

static void trial(double ecc, const char* name, int mode, int fixed, double acceleration){
    const double P = 2.0*M_PI, T=10.0*P, r0=1.0-ecc;
    const double v0=sqrt((1.0+ecc)/(1.0-ecc));
    struct reb_simulation *r=reb_simulation_create();
    reb_simulation_set_integrator(r,"ias15");
    struct reb_integrator_ias15_state *st=r->integrator.state;
    st->adaptive_mode=mode;
    st->epsilon=fixed ? 0.0 : 1e-9;
    st->min_dt=1e-13;
    r->G=1.0;
    reb_simulation_add(r,(struct reb_particle){.m=.5,.x=-.5*r0,.vy=-.5*v0});
    reb_simulation_add(r,(struct reb_particle){.m=.5,.x= .5*r0,.vy= .5*v0});
    ax=acceleration;
    r->additional_forces=uniform;
    const double dt0=fixed ? P/200.0 : 0.05*pow(1.0-ecc,1.5);
    r->dt=dt0;
    floor_clamps=accepted_floor=0; first_floor=last_energy=last_time=NAN;
    /* The archived guard counts the initial heartbeat as well. */
    int completed=guard_run(r,T,50000,120.,st->min_dt) && r->t==T;
    if(last_time!=r->t || !isfinite(last_energy)) abort();
    double err=NAN;
    const int unbound=last_energy>=0.;
    if(completed){
        const struct reb_particle a=r->particles[0],b=r->particles[1];
        const double x=b.x-a.x, y=b.y-a.y, z=b.z-a.z;
        const double dx=x-r0;
        err=sqrt(dx*dx+y*y+z*z)/r0;
    }
    const double mean=r->steps_done ? r->t/(double)r->steps_done : 0.;
    printf("%.1f,%s,%.6g,%.6e,%.6e,%llu,%d,%llu,%llu,%.17g,%s,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%llu,%.17g,%.17g,%.17g,%.17g,%s,%llu,%.17g\n",
        ecc,name,ax,err,mean,(unsigned long long)r->steps_done,g_guard.capped,
        (unsigned long long)g_guard.floor_hits,(unsigned long long)st->iterations_max_exceeded,
        last_energy,unbound?"1":"0",completed,r->status,g_guard.wall_capped,
        r->t,T,st->min_dt,dt0,st->epsilon,floor_clamps,ax,err,mean,
        completed?last_energy:NAN,completed?(unbound?"1":"0"):"",accepted_floor,first_floor);
    fflush(stdout);
    reb_simulation_free(r);
}

int main(int argc,char **argv){
    const int repeat=argc==2 && !strcmp(argv[1],"RELPRS");
    if(argc!=1 && !repeat) return 2;
    const int modes[]={REB_IAS15_ADAPTIVEMODE_GLOBAL,REB_IAS15_ADAPTIVEMODE_PRS23,
        REB_IAS15_ADAPTIVEMODE_PAIRWISE,REB_IAS15_ADAPTIVEMODE_RELPRS,REB_IAS15_ADAPTIVEMODE_PRS23};
    const char *names[]={"GLOBAL","PRS23","PAIRWISE","RELPRS","FIXED_DT_INV_PC"};
    puts("ecc,mode,a_ext,rel_pos_err,mean_dt_rad,steps,stalled,floor_hits,iterations_max_exceeded,E_rel,unbound,completed,status,wall_capped,t,T,min_dt,dt0,epsilon,floor_clamps,a_ext_full,rel_pos_err_full,mean_dt_rad_full,target_E_rel,target_unbound,accepted_floor_hits,first_accepted_floor_t");
    for(int e=0;e<2;e++) for(int m=0;m<5;m++){
        if(repeat && m!=3) continue;
        int fixed=m==4, n=fixed?50:40;
        for(int j=-1;j<=n;j++)
            trial(e?.7:0., names[m], modes[m], fixed, j<0 ? 0. : pow(10.,-2.+10.*j/n));
    }
    return ferror(stdout);
}
