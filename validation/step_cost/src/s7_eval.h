/* Shared endpoint/pair evaluator, used by the experimental controllers (in the library) and by the read-only probe (in the driver). */
#ifndef S7_EVAL_H
#define S7_EVAL_H
#include <math.h>
#include <stddef.h>
struct s7_part { double x0[3], v0[3], dx[3], dv[3], a[3], j[3], s[3], c[3], gm; };
struct s7_pair { double d, V, A, J, S, mu, rel, rel25, rel100, relst, raw, str, w2; }; /* times are tau^2 in physical units; 0 = undefined/skipped */
static inline double s7_n(const double* q){ return sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]); }
static inline void s7_fill(struct s7_part* P, size_t N, const double* x0,const double* v0,const double* a0,const double* csx,const double* csv,const double* const* b,double T){
  for(size_t i=0;i<N;i++) for(int q=0;q<3;q++){ size_t k=3*i+q; double b0=b[0][k],b1=b[1][k],b2=b[2][k],b3=b[3][k],b4=b[4][k],b5=b[5][k],b6=b[6][k];
    P[i].x0[q]=x0[k]; P[i].v0[q]=v0[k];
    P[i].dx[q]=-csx[k]+T*(v0[k]+T*(a0[k]/2.+b0/6.+b1/12.+b2/20.+b3/30.+b4/42.+b5/56.+b6/72.));
    P[i].dv[q]=-csv[k]+T*(a0[k]+b0/2.+b1/3.+b2/4.+b3/5.+b4/6.+b5/7.+b6/8.);
    P[i].a[q]=a0[k]+b0+b1+b2+b3+b4+b5+b6;
    P[i].j[q]=(b0+2.*b1+3.*b2+4.*b3+5.*b4+6.*b5+7.*b6)/T;
    P[i].s[q]=(2.*b1+6.*b2+12.*b3+20.*b4+30.*b5+42.*b6)/(T*T);
    P[i].c[q]=(6.*b2+24.*b3+60.*b4+120.*b5+210.*b6)/(T*T*T); } }
/* max(PRS23, c*A85) */
static inline double s7_resc(double A,double J,double S,double C,double c){ double p=2*A*A/(J*J+A*S), q=c*(A*S+J*J)/(J*C+S*S); if(!isnormal(p)) p=0; return (isnormal(q)&&q>p)?q:p; }
static inline struct s7_pair s7_eval(const struct s7_part* p,const struct s7_part* q){
  struct s7_pair o={0}; double d[3],v[3],A[3],J[3],S[3],C[3];
  for(int k=0;k<3;k++){ d[k]=(q->x0[k]-p->x0[k])+(q->dx[k]-p->dx[k]); v[k]=(q->v0[k]-p->v0[k])+(q->dv[k]-p->dv[k]); A[k]=q->a[k]-p->a[k]; J[k]=q->j[k]-p->j[k]; S[k]=q->s[k]-p->s[k]; C[k]=q->c[k]-p->c[k]; }
  o.d=s7_n(d); o.V=s7_n(v); o.A=s7_n(A); o.J=s7_n(J); o.S=s7_n(S); o.mu=p->gm+q->gm; double c5=s7_n(C), r2=o.d*o.d;
  o.rel=2*o.A*o.A/(o.J*o.J+o.A*o.S); if(!isnormal(o.rel)) o.rel=0;
  o.rel25=s7_resc(o.A,o.J,o.S,c5,0.25); o.rel100=s7_resc(o.A,o.J,o.S,c5,1.0);
  if(o.mu>0 && isnormal(r2)){ /* same formula as ias15_eval_pair, unsoftened */
    double al=(d[0]*v[0]+d[1]*v[1]+d[2]*v[2])/r2, be=(o.V*o.V+d[0]*A[0]+d[1]*A[1]+d[2]*A[2])/r2+al*al, y3=0,y4=0;
    for(int k=0;k<3;k++){ double j=v[k]-3*al*d[k], s=A[k]-6*al*j-3*be*d[k]; y3+=j*j; y4+=s*s; }
    o.raw=2*r2/(y3+sqrt(y4)*o.d); double s=o.A*r2/o.mu; o.w2=s>1?pow(s,2./7.):1; o.str=o.raw*o.w2; o.relst=o.rel*o.w2; }
  return o; }
static inline double s7_pick(const struct s7_pair* o,int mode){ switch(mode){case 9:return o->rel;case 10:return o->relst;case 11:return o->raw;case 12:return o->str;case 13:return o->rel25;case 14:return o->rel100;} return 0; }
#endif
