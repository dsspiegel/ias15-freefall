#include "rebound.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static int mixed,idx,stalled,wall,hits;
static double R,m,a,T,start;
extern unsigned long long evaluations,clamps;
static void addbin(struct reb_simulation*r){
 idx=r->N;
 double v=sqrt((1+m)/R),u=sqrt(m/(3*a));
 for(int j=-1;j<=1;j+=2){
  struct reb_particle p={0};p.m=m/2;p.x=R+j*.75*a;p.vy=v+j*.5*u;
  reb_simulation_add(r,p);
 }
}
#include "setup.h"
static void hb(struct reb_simulation*r){
 struct reb_integrator_ias15_state*s=r->integrator.state;
 if(r->steps_done && fabs(r->dt_last_done)<=s->min_dt*(1+1e-10))hits++;
 if(r->t<T && (r->steps_done>=500000 || (wall=now_sec()-start>=120))){
  stalled=1;r->status=REB_STATUS_USER;
 }
}
static const char* tags[]={"mixed_disk_N50_outerbin","mixed_disk_N200_outerbin","mixed_disk_N200_fastbin","mixed_4p_2000tp_bin"};
int main(int argc,char**argv){
 if(argc!=7)return 2;
 int c=atoi(argv[1]),mode=atoi(argv[2]),variant=atoi(argv[3]),dump=atoi(argv[5]),def=atoi(argv[6]);
 double eps=atof(argv[4]),P=2*M_PI;
 mixed=c<4;int j=mixed?0:c-4;
 const char*tag=mixed?tags[c]:cfgs[j].tag;
 if(!eps)eps=mixed?1e-9:cfgs[j].eps;
 R=c<2?5:c==2?1.5:1.6;
 m=c<2?1e-11:1e-10;a=c<2?1.5e-4:2e-4;
 if(variant==1){a*=.1;m*=.001;}
 if(variant>=2 && variant<10){double sizes[]={3e-5,1e-5,3e-6,1e-6};double per=(variant<6?(c<2?1.:2*M_PI*sqrt(a*a*a/m)):(c<2?.6:1.));a=sizes[(variant-2)%4];m=4*M_PI*M_PI*a*a*a/(per*per);}
 if(variant>=10 && variant<14){double sizes[]={5e-5,3e-5,4e-5,2.5e-5};double per=variant<12?2.:1.5;a=sizes[variant-10];m=4*M_PI*M_PI*a*a*a/(per*per);}
 if(variant>=14){double sizes[]={2.5e-5,2e-5,1.5e-5};a=sizes[variant-14];m=4*M_PI*M_PI*a*a*a/1.5625;}
 double Pb=2*M_PI*sqrt(a*a*a/m);
 T=mixed?(c<2?30:20*Pb):cfgs[j].T;
 struct reb_simulation*r=make_sim(mixed?(c==3?"4p_2000tp":"smooth_disk"):cfgs[j].kind,mixed?(c==0?50:200):cfgs[j].N,mode,eps,mixed?0:cfgs[j].soft);
 if(mixed && c!=3)addbin(r);
 if(def)r->N_active=SIZE_MAX;
 if(mixed){P=Pb;r->dt=.01*P;}
 else if(!strcmp(cfgs[j].kind,"plummer")){
  P=INFINITY;
  for(size_t i=0;i<r->N;i++)for(size_t k=0;k<i;k++){
   struct reb_particle b=r->particles[i],d=r->particles[k];
   double x=b.x-d.x,y=b.y-d.y,z=b.z-d.z;
   P=fmin(P,2*M_PI*sqrt(pow(x*x+y*y+z*z+r->softening*r->softening,1.5)/(b.m+d.m)));
  }
 }else if(c==18){
  P=INFINITY;
  for(size_t i=1;i<r->N;i++)P=fmin(P,2*M_PI*pow(hypot(r->particles[i].x,r->particles[i].y),1.5));
 }
 struct reb_integrator_ias15_state*s=r->integrator.state;
 s->min_dt=1e-13*P;r->heartbeat=hb;r->exact_finish_time=1;
 if(dump){
  char path[180];sprintf(path,"ic/%s_%d.csv",tag,variant);FILE*f=fopen(path,"w");if(!f)abort();
  fprintf(f,"id,m,x,y,z,vx,vy,vz\n");
  for(size_t i=0;i<r->N;i++){
   struct reb_particle p=r->particles[i];
   fprintf(f,"%zu,%a,%a,%a,%a,%a,%a,%a\n",i,p.m,p.x,p.y,p.z,p.vx,p.vy,p.vz);
  }
  fclose(f);
 }
 double E=compute_softened_energy(r),dt=r->dt;
 evaluations=clamps=0;
 clock_t cpu=clock();start=now_sec();
 int rc=reb_simulation_integrate(r,T);
 double ms=1000*(now_sec()-start),cpu_ms=1000.*(clock()-cpu)/CLOCKS_PER_SEC;
 int ok=!stalled && rc==REB_STATUS_SUCCESS && r->t==T;
 double x=NAN,y=NAN,z=NAN,er=NAN,de=NAN;
 for(size_t i=0;i<r->N;i++){
  struct reb_particle p=r->particles[i];
  if(!isfinite(p.x+p.y+p.z+p.vx+p.vy+p.vz))ok=0;
 }
 if(ok){
  de=fabs((compute_softened_energy(r)-E)/E);
  if(mixed){
   struct reb_particle b=r->particles[idx],d=r->particles[idx+1];
   x=d.x-b.x;y=d.y-b.y;z=d.z-b.z;
   double u=d.vx-b.vx,v=d.vy-b.vy,w=d.vz-b.vz;
   er=.5*(u*u+v*v+w*w)-m/sqrt(x*x+y*y+z*z);
  }
 }
 printf("%s,%zu,%zu,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%d,%d,%d,%llu,%llu,%llu,%llu,%.12g,%.12g,%.17g,%.17g,%.17g,%.17g,%.17g\n",tag,r->N,r->N_active,mode,eps,dt,s->min_dt,T,r->t,ok,rc,stalled,wall,hits,clamps,(unsigned long long)s->iterations_max_exceeded,(unsigned long long)r->steps_done,evaluations,ms,cpu_ms,x,y,z,er,de);
 reb_simulation_free(r);
}
