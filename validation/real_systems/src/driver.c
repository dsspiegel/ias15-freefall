/* Session 13 WS2: initial conditions and IAS15 candidate/tight runs, REBOUND a54221f.
 *   driver ics  < data/systems.tsv > data/ics.csv      initial states (hex floats) made with REBOUND's own orbit routines
 *   driver runs data/ics.csv < jobs                    one job per line: ic_id mode eps boosted cap
 * If STEPDIR is set, accepted steps are written there for the truncation-only replay (refs replay).
 * Every run has a heartbeat with a step cap and a 120 s wall cap, min_dt = 1e-13*P_short, a floor counter, and status and
 * end-epoch checks. No random numbers. Wall time is only a guard; it is not a measurement. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "rebound.h"
#define WALL 120.0
#define MAXB 11
#define DEG (M_PI/180.0)
extern const char* reb_githash_str;
typedef struct { char id[96]; int suite; char sys[48]; int k; char outer[8]; double norb,P_in,P_short,T; long cap; int N,npair; double m[MAXB],s[MAXB][6]; } IC;

/* Standish J2000 elements (JPL SSD "Approximate Positions of the Planets", Table 1, 1800-2050 AD; T=0): a,e,I,L,varpi,Omega.
 * GM (km^3/s^2) from JPL SSD "Astrodynamic Parameters" (DE440). Earth row = Earth-Moon barycentre with GM_Earth+GM_Moon. */
static const double PL[8][7]={
 {0.38709927,0.20563593,7.00497902,252.25032350,77.45779628,48.33076593,22031.868551},
 {0.72333566,0.00677672,3.39467605,181.97909950,131.60246718,76.67984255,324858.592000},
 {1.00000261,0.01671123,-0.00001531,100.46457166,102.93768193,0.0,398600.435507+4902.800118},
 {1.52371034,0.09339410,1.84969142,-4.55343205,-23.94362959,49.55953891,42828.375816},
 {5.20288700,0.04838624,1.30439695,34.39644051,14.72847983,100.47390909,126712764.100000},
 {9.53667594,0.05386179,2.48599187,49.95424423,92.59887831,113.66242448,37940584.841800},
 {19.18916464,0.04725744,0.77263783,313.23810451,170.95427630,74.01692503,5794556.400000},
 {30.06992276,0.00859048,1.77004347,-55.12002969,44.96476227,131.78422574,6836527.100580}};
static const double GMSUN=1.32712440018e11; /* catalog.json value, so masses share the catalog's code units */

static void put(IC*c,struct reb_particle p){int i=c->N++;c->m[i]=p.m;double*s=c->s[i];s[0]=p.x;s[1]=p.y;s[2]=p.z;s[3]=p.vx;s[4]=p.vy;s[5]=p.vz;}
/* split a body at its centre of mass into inner (mass mi) and outer (mo) parts separated by orbit d (d relative to inner) */
static void split(struct reb_particle com,struct reb_particle d,double mi,double mo,struct reb_particle*A,struct reb_particle*B){
    double f=mo/(mi+mo); struct reb_particle a=com,b=com; a.m=mi; b.m=mo;
#define F(c) a.c=com.c-f*d.c; b.c=a.c+d.c;
    F(x)F(y)F(z)F(vx)F(vy)F(vz)
    *A=a;*B=b;
}
static int make_ics(void){
    printf("# rebound=%s; heliocentric start (Sun at rest at origin); hex floats; bodies: Sun, primary, satellite(s), planets\n",reb_githash_str);
    printf("id,suite,system,k,outer,norb,P_in,P_short,T,cap,N,npair");for(int i=0;i<MAXB;i++)printf(",m%d,x%d,y%d,z%d,vx%d,vy%d,vz%d",i,i,i,i,i,i,i);printf("\n");
    char l[4096];while(fgets(l,sizeof l,stdin)){ if(l[0]=='#')continue;
        IC c;memset(&c,0,sizeof c);double m1,m2,m3,R,eo,fo,a,e,inc,f,P,a2,e2,f2;int pl;
        if(sscanf(l,"%95s %d %47s %d %7s %lf %ld %d %la %la %la %la %la %la %la %la %la %la %la %la %la %la",c.id,&c.suite,c.sys,&c.k,c.outer,&c.norb,&c.cap,&pl,
            &m1,&m2,&m3,&R,&eo,&fo,&a,&e,&inc,&f,&P,&a2,&e2,&f2)!=22){fprintf(stderr,"bad line %s",l);return 1;}
        struct reb_particle sun={0};sun.m=1.0;put(&c,sun);
        double mb=m1+m2+m3; struct reb_particle com=reb_particle_from_orbit(1.0,sun,mb,R,eo,0,0,0,fo);
        struct reb_particle o={0},A,B,C={0};
        if(m3>0){ /* Jacobi: satellite 2 about the centre of mass of primary + satellite 1 */
            o.m=m1+m2;struct reb_particle d2=reb_particle_from_orbit(1.0,o,m3,a2,e2,inc,0,0,f2),in;split(com,d2,m1+m2,m3,&in,&C);com=in;}
        o.m=m1;struct reb_particle d=reb_particle_from_orbit(1.0,o,m2,a,e,inc,0,0,f);split(com,d,m1,m2,&A,&B);
        put(&c,A);put(&c,B);c.npair=1;if(m3>0){put(&c,C);c.npair=2;}
        c.P_in=P;c.P_short=P;c.T=c.norb*P;
        if(pl)for(int i=0;i<8;i++){const double*q=PL[i];double M=(q[3]-q[4])*DEG;
            struct reb_particle p=reb_particle_from_orbit(1.0,sun,q[6]/GMSUN,q[0],q[1],q[2]*DEG,q[5]*DEG,(q[4]-q[5])*DEG,reb_M_to_f(q[1],M));put(&c,p);
            double Pp=2*M_PI*sqrt(q[0]*q[0]*q[0]);if(Pp<c.P_short)c.P_short=Pp;}
        double Tov;if(sscanf(strrchr(l,' '),"%la",&Tov)==1&&Tov>0)c.T=Tov; /* last column: explicit end time (Sylvia: 20 P_Romulus) */
        printf("%s,%d,%s,%d,%s,%g,%a,%a,%a,%ld,%d,%d",c.id,c.suite,c.sys,c.k,c.outer,c.norb,c.P_in,c.P_short,c.T,c.cap,c.N,c.npair);
        for(int i=0;i<MAXB;i++){if(i<c.N){printf(",%a",c.m[i]);for(int j=0;j<6;j++)printf(",%a",c.s[i][j]);}else printf(",,,,,,,");}
        printf("\n");}
    return 0;
}
typedef struct { const IC*c; long cap; struct timespec t0; int why; long floor_hits; double dt_min; double Epk[2],tfirst[2]; long nun[2]; FILE*sl; } Mon;
static double Erel(const struct reb_simulation*r,int j){const struct reb_particle*a=&r->particles[1],*b=&r->particles[2+j];
    double x=b->x-a->x,y=b->y-a->y,z=b->z-a->z,u=b->vx-a->vx,v=b->vy-a->vy,w=b->vz-a->vz;return 0.5*(u*u+v*v+w*w)-(a->m+b->m)/sqrt(x*x+y*y+z*z);}
static void hb(struct reb_simulation*r){
    Mon*m=r->extras;struct reb_integrator_ias15_state*st=r->integrator.state;
    if(m->sl&&r->steps_done>0)fprintf(m->sl,"%a\n",r->dt_last_done);
    if(r->steps_done>0&&r->t<m->c->T*(1-1e-10)){double d=fabs(r->dt_last_done);if(d<m->dt_min)m->dt_min=d;
        if(d<=st->min_dt*(1+1e-9)||fabs(r->dt)<=st->min_dt*(1+1e-9))m->floor_hits++;}
    for(int j=0;j<m->c->npair;j++){double E=Erel(r,j);if(E>m->Epk[j])m->Epk[j]=E;if(!(E<0)){m->nun[j]++;if(m->tfirst[j]<0)m->tfirst[j]=r->t;}}
    if(r->t<m->c->T){
        if(r->steps_done>=(uint64_t)m->cap){m->why=1;r->status=REB_STATUS_USER;}
        else if((r->steps_done&63)==0){struct timespec n;clock_gettime(CLOCK_MONOTONIC,&n);
            if((n.tv_sec-m->t0.tv_sec)+1e-9*(n.tv_nsec-m->t0.tv_nsec)>WALL){m->why=2;r->status=REB_STATUS_USER;}}}
}
static const char*MN[6]={"INDIVIDUAL","GLOBAL","PRS23","AARSETH85","PAIRWISE","RELPRS"};
static void run(const IC*c,int mode,double eps,int boosted,long cap){
    struct reb_simulation*r=reb_simulation_create();reb_simulation_set_integrator(r,"ias15");
    struct reb_integrator_ias15_state*st=r->integrator.state;st->adaptive_mode=mode;st->epsilon=eps;st->min_dt=1e-13*c->P_short;
    int inexact=0;
    for(int i=0;i<c->N;i++){double s[6];for(int j=0;j<6;j++){s[j]=c->s[i][j];if(boosted){double o=c->s[1][j],n=s[j]-o;if(n+o!=s[j]||s[j]-n!=o)inexact++;s[j]=n;}}
        struct reb_particle p={0};p.m=c->m[i];p.x=s[0];p.y=s[1];p.z=s[2];p.vx=s[3];p.vy=s[4];p.vz=s[5];reb_simulation_add(r,p);}
    Mon m={.c=c,.cap=cap,.dt_min=INFINITY,.Epk={-INFINITY,-INFINITY},.tfirst={-1,-1}};
    if(getenv("STEPDIR")){char fn[512];snprintf(fn,sizeof fn,"%s/%s_%s_%s.txt",getenv("STEPDIR"),c->id,MN[mode],boosted?"boosted":"original");m.sl=fopen(fn,"w");}
    clock_gettime(CLOCK_MONOTONIC,&m.t0);r->extras=&m;r->heartbeat=hb;r->dt=0.01*c->P_short;
    int rc=reb_simulation_integrate(r,c->T); if(m.sl)fclose(m.sl);
    int done=rc==REB_STATUS_SUCCESS&&m.why==0&&fabs(r->t-c->T)<=1e-14*c->T;
    const char*out=done?"completed":m.why==1?"step_cap":m.why==2?"wall_cap":"other";
    printf("%s,%s,%g,%s,%ld,%s,%d,%a,%.17g,%llu,%ld,%.6e,%.6e,%llu,%d",c->id,MN[mode],eps,boosted?"boosted":"original",cap,out,rc,r->t,r->t/c->T,(unsigned long long)r->steps_done,
        m.floor_hits,m.dt_min/c->P_in,fabs(r->dt_last_done)/c->P_in,(unsigned long long)st->iterations_max_exceeded,inexact);
    for(int j=0;j<2;j++){if(j<c->npair)printf(",%.12e,%.12e,%ld,%.8g",Erel(r,j),m.Epk[j],m.nun[j],m.tfirst[j]<0?-1.0:m.tfirst[j]/c->P_in);else printf(",,,,");}
    printf(",");for(int i=1;i<c->N;i++){int o=(i>=2&&i<2+c->npair)?1:0;const struct reb_particle*a=&r->particles[o],*b=&r->particles[i]; /* satellites relative to primary; others to Sun */
        printf("%s%a %a %a %a %a %a",i>1?" ":"",b->x-a->x,b->y-a->y,b->z-a->z,b->vx-a->vx,b->vy-a->vy,b->vz-a->vz);}
    printf("\n");fflush(stdout);reb_simulation_free(r);
}
int main(int argc,char**argv){
    if(argc==2&&!strcmp(argv[1],"ics"))return make_ics();
    if(argc!=3||strcmp(argv[1],"runs"))return 2;
    int n=0,capn=1024;IC*v=calloc(capn,sizeof*v);FILE*f=fopen(argv[2],"r");if(!f)return 3;static char l[16384];
    while(fgets(l,sizeof l,f)){if(l[0]=='#'||!strncmp(l,"id,",3))continue;if(n==capn)return 4;IC*c=&v[n++];char*q=l,*t;int fld=0;
        while((t=strsep(&q,",\n"))){switch(fld){case 0:strncpy(c->id,t,95);break;case 1:c->suite=atoi(t);break;case 2:strncpy(c->sys,t,47);break;case 3:c->k=atoi(t);break;case 4:strncpy(c->outer,t,7);break;
            case 5:c->norb=atof(t);break;case 6:c->P_in=strtod(t,0);break;case 7:c->P_short=strtod(t,0);break;case 8:c->T=strtod(t,0);break;case 9:c->cap=atol(t);break;case 10:c->N=atoi(t);break;case 11:c->npair=atoi(t);break;
            default:{int b=(fld-12)/7,j=(fld-12)%7;if(b<c->N&&b<MAXB){if(j==0)c->m[b]=strtod(t,0);else c->s[b][j-1]=strtod(t,0);}}}fld++;}}
    fclose(f);char id[96];int mode,b;double eps;long cap;
    while(scanf("%95s %d %lf %d %ld",id,&mode,&eps,&b,&cap)==5){int i=0;while(i<n&&strcmp(v[i].id,id))i++;if(i==n||mode<0||mode>5||!(eps>0)||cap<=0||cap>1000000){fprintf(stderr,"bad job %s\n",id);return 5;}run(&v[i],mode,eps,b,cap);}
    return 0;
}
