// References independent of IAS15 and of REBOUND: arbitrary-order Taylor-series integration of the three-body problem in
// Jacobi coordinates (r = b2-b1, R = COM_bin - star), in double-double (~32 digits) and GMP 256-bit (~77 digits).
// Also replays recorded IAS15 step sequences with a converged 8-node Gauss-Radau collocation step (IAS15's formula)
// in double-double, which isolates pure truncation error from FP64 roundoff.
// Initial states are the exact values of the FP64 inertial states given to REBOUND, differenced without rounding.
#include <gmpxx.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <string>
#include <vector>
#include <array>
#include <map>
#include <thread>
#include <atomic>
#include <random>
#include <chrono>
#include <fstream>
#include <sstream>
#include <algorithm>
using std::vector; using std::string;

struct dd { double h,l; dd(double a=0,double b=0):h(a),l(b){} };
static inline dd qts(double a,double b){double s=a+b;return dd(s,b-(s-a));}
static inline dd ts(double a,double b){double s=a+b,v=s-a;return dd(s,(a-(s-v))+(b-v));}
static inline dd operator+(dd a,dd b){dd s=ts(a.h,b.h),t=ts(a.l,b.l);s=qts(s.h,s.l+t.h);return qts(s.h,s.l+t.l);}
static inline dd operator-(dd a){return dd(-a.h,-a.l);}
static inline dd operator-(dd a,dd b){return a+(-b);}
static inline dd operator*(dd a,dd b){double p=a.h*b.h,e=std::fma(a.h,b.h,-p);e+=a.h*b.l+a.l*b.h;return qts(p,e);}
static inline dd operator/(dd a,dd b){double q=a.h/b.h;dd r=a-b*dd(q);double q2=r.h/b.h;r=r-b*dd(q2);double q3=r.h/b.h;return qts(q,q2)+dd(q3);}
static inline dd sqrt(dd a){double x=std::sqrt(a.h);dd r=a-dd(x)*dd(x);dd y=ts(x,r.h/(2*x));r=a-y*y;return y+dd(r.h/(2*x));}
static inline double D(const dd&a){return a.h;} static inline double D(const mpf_class&a){return a.get_d();}
template<class T> using St=std::array<T,12>;   // r,v,R,V
static double now(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}

struct Info{long steps=0;bool ok=false;double Epk=-INFINITY,tEpk=0,tfirst=-1,rmax=0,qmin=INFINITY,rmin=INFINITY;};
template<class T> double Erel(const St<T>&s,const T&m,double*rr=nullptr){
    T r2=s[0]*s[0]+s[1]*s[1]+s[2]*s[2]; T v2=s[3]*s[3]+s[4]*s[4]+s[5]*s[5]; T r=sqrt(r2); if(rr)*rr=D(r); T e=v2*T(0.5)-m/r; return D(e);}
template<class T> double peri(const St<T>&s,double m){double x[6];for(int i=0;i<6;i++)x[i]=D(s[i]);double r;double E=Erel(s,T(m),&r);
    double hx=x[1]*x[5]-x[2]*x[4],hy=x[2]*x[3]-x[0]*x[5],hz=x[0]*x[4]-x[1]*x[3],h2=hx*hx+hy*hy+hz*hz;
    return h2/m/(1+std::sqrt(std::max(0.,1+2*E*h2/(m*m))));}

template<class T> struct Taylor{
    int K; double tol; long cap; double wall;
    Info run(St<T>&s,double m1d,double m2d,double Tend,FILE*log=nullptr,double P=1){
        Info I; T m1(m1d),m2(m2d); T m=m1+m2; T f1=m1/m,f2=m2/m; T one(1.0),zero(0.0);
        vector<std::array<T,12>> c(K+1,std::array<T,12>{}); // Taylor coeffs of state
        vector<std::array<T,3>> d[3]; vector<T> u[3],w[3]; for(int p=0;p<3;p++){d[p].resize(K+1);u[p].resize(K+1);w[p].resize(K+1);}
        double t0=now(); T t(0.0),TE(Tend);
        auto obs=[&](){double r;double E=Erel(s,m,&r);double tt=D(t);if(E>I.Epk){I.Epk=E;I.tEpk=tt;}if(E>=0&&I.tfirst<0)I.tfirst=tt;
            I.rmax=std::max(I.rmax,r);I.rmin=std::min(I.rmin,r);double q=peri(s,D(m));I.qmin=std::min(I.qmin,q);
            if(log){double R=std::sqrt(D(s[6])*D(s[6])+D(s[7])*D(s[7])+D(s[8])*D(s[8]));fprintf(log,"%.10e,%.10e,%.10e,%.10e,%.10e\n",tt/P,r,E,q,R);}};
        obs();
        while(true){
            T rem=TE-t; if(D(rem)<=0){I.ok=true;break;}
            if(I.steps>=cap||now()-t0>wall)break;
            for(int i=0;i<12;i++)c[0][i]=s[i];
            for(int n=0;n<=K;n++){
                for(int i=0;i<3;i++){d[0][n][i]=c[n][i];d[1][n][i]=c[n][6+i]-f2*c[n][i];d[2][n][i]=c[n][6+i]+f1*c[n][i];}
                if(n==K)break;
                T F[3][3];
                for(int p=0;p<3;p++){
                    T a(0.0);for(int k=0;k<=n;k++)for(int i=0;i<3;i++)a=a+d[p][k][i]*d[p][n-k][i];
                    u[p][n]=a;
                    if(n==0){T q=sqrt(a);w[p][0]=one/(a*q);}
                    else{T b(0.0);for(int k=0;k<n;k++)b=b+T(-1.5*(n-k)-k)*u[p][n-k]*w[p][k];w[p][n]=b/(T((double)n)*u[p][0]);}
                    for(int i=0;i<3;i++){T g(0.0);for(int k=0;k<=n;k++)g=g+d[p][k][i]*w[p][n-k];F[p][i]=g;}
                }
                T in=one/T((double)(n+1));
                for(int i=0;i<3;i++){
                    c[n+1][i]=c[n][3+i]*in; c[n+1][6+i]=c[n][9+i]*in;
                    T ar=zero-m*F[0][i]-(F[2][i]-F[1][i]); T aR=zero-(one+m)*(f1*F[1][i]+f2*F[2][i]);
                    c[n+1][3+i]=ar*in; c[n+1][9+i]=aR*in;
                }
            }
            double h=INFINITY;                       // step from the last two coefficients of r and R
            for(int o=0;o<=6;o+=6){double s0=0;for(int i=0;i<3;i++)s0+=std::pow(D(c[0][o+i]),2);s0=std::sqrt(s0);
                for(int n=K-1;n<=K;n++){double z=0;for(int i=0;i<3;i++)z=std::max(z,std::fabs(D(c[n][o+i])));
                    if(z>0)h=std::min(h,std::exp((std::log(tol)+std::log(s0)-std::log(z))/n));}}
            T H=(h>=D(rem))?rem:T(h);
            for(int i=0;i<12;i++){T a=c[K][i];for(int n=K-1;n>=0;n--)a=a*H+c[n][i];s[i]=a;}
            bool last=h>=D(rem); t=t+H; I.steps++; obs(); if(last){I.ok=true;break;}
        }
        return I;
    }
};
// ---- Gauss-Radau collocation (identical mathematical scheme to a converged IAS15 step) in dd ----
struct Radau{
    dd c[8],A1[8][8],A2[8][8],B1[8],B2[8];
    static void leg(dd x,dd&f,dd&fp){dd p0(1),p1=x,d0(0),d1(1);dd s,sp;for(int n=1;n<8;n++){dd a=dd(2.*n+1),N=dd(n+1.);dd p2=(a*x*p1-dd(n)*p0)/N;dd d2=(a*(p1+x*d1)-dd(n)*d0)/N;if(n==7){s=p1+p2;sp=d1+d2;}p0=p1;p1=p2;d0=d1;d1=d2;}f=s;fp=sp;}
    Radau(){
        const double h[8]={0,0.0562625605369221464656521910318,0.180240691736892364987579942780,0.352624717113169637373907769648,0.547153626330555383001448554766,0.734210177215410531523210605558,0.885320946839095768090359771030,0.977520613561287501891174488626};
        c[0]=dd(0);for(int j=1;j<8;j++){dd x=dd(2)*dd(h[j])-dd(1);for(int k=0;k<4;k++){dd f,p;leg(x,f,p);x=x-f/p;}c[j]=(x+dd(1))*dd(0.5);
            if(std::fabs(c[j].h-h[j])>1e-15){fprintf(stderr,"Radau node mismatch\n");exit(1);}}
        for(int j=0;j<8;j++){vector<dd>L{dd(1)};for(int k=0;k<8;k++)if(k!=j){dd den=c[j]-c[k];vector<dd>M(L.size()+1,dd(0));for(size_t q=0;q<L.size();q++){M[q+1]=M[q+1]+L[q]/den;M[q]=M[q]-L[q]*c[k]/den;}L=M;}
            auto I1=[&](dd x){dd s(0),p=x;for(size_t q=0;q<L.size();q++){s=s+L[q]*p/dd(q+1.);p=p*x;}return s;};
            auto I2=[&](dd x){dd s(0),p=x*x;for(size_t q=0;q<L.size();q++){s=s+L[q]*p/dd((q+1.)*(q+2.));p=p*x;}return s;};
            for(int i=0;i<8;i++){A1[i][j]=I1(c[i]);A2[i][j]=I2(c[i]);}B1[j]=I1(dd(1));B2[j]=I2(dd(1));}
    }
    static void acc(const dd*q,dd m1,dd m2,dd*a){dd m=m1+m2,f1=m1/m,f2=m2/m,w[3],d[3][3];
        for(int i=0;i<3;i++){d[0][i]=q[i];d[1][i]=q[3+i]-f2*q[i];d[2][i]=q[3+i]+f1*q[i];}
        for(int p=0;p<3;p++){dd u=d[p][0]*d[p][0]+d[p][1]*d[p][1]+d[p][2]*d[p][2];w[p]=dd(1)/(u*sqrt(u));}
        for(int i=0;i<3;i++){a[i]=-(m*d[0][i]*w[0])-(d[2][i]*w[2]-d[1][i]*w[1]);a[3+i]=-((dd(1)+m)*(f1*d[1][i]*w[1]+f2*d[2][i]*w[2]));}}
    int step(St<dd>&s,dd m1,dd m2,dd h){ // returns iterations, -1 if unconverged
        dd q0[6],v0[6];for(int i=0;i<3;i++){q0[i]=s[i];v0[i]=s[3+i];q0[3+i]=s[6+i];v0[3+i]=s[9+i];}
        dd F[8][6];acc(q0,m1,m2,F[0]);for(int j=1;j<8;j++)for(int i=0;i<6;i++)F[j][i]=F[0][i];
        double an=0,best=INFINITY;int stag=0,it;for(int i=0;i<3;i++)an=std::max(an,std::fabs(F[0][i].h));
        for(it=1;it<=500;it++){double ch=0;
            for(int n=1;n<8;n++){dd q[6];for(int i=0;i<6;i++){dd z(0);for(int j=0;j<8;j++)z=z+A2[n][j]*F[j][i];q[i]=q0[i]+h*(c[n]*v0[i]+h*z);}
                dd a[6];acc(q,m1,m2,a);for(int i=0;i<6;i++){if(i<3)ch=std::max(ch,std::fabs((a[i]-F[n][i]).h));F[n][i]=a[i];}}
            ch/=an; if(ch<1e-29)break; if(ch<best){best=ch;stag=0;}else if(++stag>8)break;}
        bool ok=(it<=500)&&(best<1e-20||it<3);
        for(int i=0;i<6;i++){dd z2(0),z1(0);for(int j=0;j<8;j++){z2=z2+B2[j]*F[j][i];z1=z1+B1[j]*F[j][i];}
            dd q=q0[i]+h*(v0[i]+h*z2),v=v0[i]+h*z1;if(i<3){s[i]=q;s[3+i]=v;}else{s[3+i]=q;s[6+i]=v;}}
        return ok?it:-1;}
};
struct Ic{string id;double P,m1,m2;double p[18],idl[6];};
template<class T> St<T> init(const Ic&c,const double*p){ // exact differences
    St<T> s;T m1(c.m1),m2(c.m2);T m=m1+m2;
    for(int i=0;i<3;i++)for(int k=0;k<2;k++){int q=i+3*k;T S(p[q]),a(p[6+q]),b(p[12+q]);T r=b-a;T R=(a-S)+m2/m*r;s[i+3*k]=r;s[6+i+3*k]=R;}
    return s;}
template<class T> St<T> init_ideal(const Ic&c){St<T> s=init<T>(c,c.p);for(int i=0;i<6;i++)s[i]=T(c.idl[i]);return s;} // same R,V; r,v from elements
template<class T> double rdiff(const St<T>&a,const St<T>&b){double z=0,n=0;for(int i=0;i<3;i++){T d=a[i]-b[i];z+=std::pow(D(d),2);n+=std::pow(D(b[i]),2);}return std::sqrt(z/n);}
template<class T> void put(FILE*f,const string&id,double norb,const char*kind,int bits,int K,double tol,const St<T>&s,const Info&I,double P){
    fprintf(f,"%s,%g,%s,%d,%d,%g,%d,%ld",id.c_str(),norb,kind,bits,K,tol,I.ok,I.steps);
    for(int i=0;i<6;i++){double h=D(s[i]);T r=s[i]-T(h);fprintf(f,",%a,%a",h,D(r));}
    fprintf(f,",%.12e,%.6e,%.6e,%.12e,%.12e,%.12e\n",I.Epk,I.tEpk/P,I.tfirst<0?-1:I.tfirst/P,I.rmax,I.rmin,I.qmin);}

template<class F> void pfor(int n,F fn){std::atomic<int> nx{0};vector<std::thread> th;for(int t=0;t<6;t++)th.emplace_back([&]{for(int i;(i=nx++)<n;)fn(i);});for(auto&t:th)t.join();}
int main(int argc,char**argv){ // argv[1]: triple_75 | triple_482 | triple_553 | physical
    if(argc!=2)return 2; string part=argv[1];
    mpf_set_default_prec(256);
    vector<Ic> ics;{std::ifstream f("data/ics.csv");string l;while(getline(f,l)){if(l[0]=='#'||l.rfind("id,",0)==0)continue;std::stringstream ss(l);string x;Ic c;getline(ss,c.id,',');
        double v[27];for(double&q:v){getline(ss,x,',');q=strtod(x.c_str(),0);}c.P=v[0];c.m1=v[1];c.m2=v[2];std::copy(v+3,v+21,c.p);std::copy(v+21,v+27,c.idl);ics.push_back(c);}}
    const char*H="id,norb,kind,bits,order,tol,completed,steps,x,x_lo,y,y_lo,z,z_lo,vx,vx_lo,vy,vy_lo,vz,vz_lo,E_peak,t_Epeak_P,t_first_unbound_P,r_max,r_min,q_min\n";
    FILE*f=fopen(("data/part_refs_"+part+".csv").c_str(),"w");fputs(H,f);
    FILE*fe=fopen(("data/part_sensitivity_"+part+".csv").c_str(),"w");fprintf(fe,"id,quantity,index,value\n");
    FILE*fr=fopen(("data/part_replay_"+part+".csv").c_str(),"w");fprintf(fr,"id,sequence,steps,unconverged_steps,max_iter,sum_dt_minus_T_over_T,trunc_err_vs_ref,da_over_a\n");
    const long CAP=2000000;const double WALL=600;Radau rad; const double tstart=now();
    std::ofstream summary("logs/reference_"+part+".log");
    for(auto&c:ics)if(c.id==part){
        double T=10.0*c.P;
        struct L_{int bits,K;double tol;}; const L_ L[6]={{106,24,1e-24},{106,30,1e-30},{106,36,1e-32},{106,44,1e-32},{256,40,1e-38},{256,50,1e-46}};
        St<dd> sd[4],best;St<mpf_class> sm[2];Info IL[6];
        pfor(6,[&](int q){int i=5-q;if(i<4){sd[i]=init<dd>(c,c.p);Taylor<dd> ty{L[i].K,L[i].tol,CAP,WALL};IL[i]=ty.run(sd[i],c.m1,c.m2,T);}
            else{sm[i-4]=init<mpf_class>(c,c.p);Taylor<mpf_class> ty{L[i].K,L[i].tol,CAP,WALL};IL[i]=ty.run(sm[i-4],c.m1,c.m2,T);}
            fprintf(stderr,"%s bits=%d K=%d steps=%ld ok=%d t=%.1fs\n",c.id.c_str(),L[i].bits,L[i].K,IL[i].steps,IL[i].ok,now()-tstart);});
        for(int i=0;i<4;i++)put(f,c.id,10,"actual_ic",106,L[i].K,L[i].tol,sd[i],IL[i],c.P);
        for(int i=0;i<2;i++)put(f,c.id,10,"actual_ic",256,L[4+i].K,L[4+i].tol,sm[i],IL[4+i],c.P);
        best=sd[2]; fflush(f);
        {auto s=init_ideal<dd>(c);Taylor<dd> ty{36,1e-32,CAP,WALL};auto I=ty.run(s,c.m1,c.m2,T);put(f,c.id,10,"ideal_ic",106,36,1e-32,s,I,c.P);
         fprintf(fe,"%s,ideal_vs_actual_ic,0,%.6e\n",c.id.c_str(),rdiff(s,best));}
        {FILE*g=fopen(("data/timeseries_"+c.id+".csv").c_str(),"w");fprintf(g,"t_over_P,r,E_rel,q_osc,R\n");auto s=init<dd>(c,c.p);Taylor<dd> ty{36,1e-32,CAP,WALL};ty.run(s,c.m1,c.m2,T,g,c.P);fclose(g);}
        // 1-ulp random rounding of every inertial coordinate of b1,b2
        {std::mt19937_64 g(20261227);const int NE=128;vector<std::array<double,18>> pp(NE);
        for(auto&p:pp){std::copy(c.p,c.p+18,p.begin());for(int i=6;i<18;i++){int k=(int)(g()%3)-1;if(k)p[i]=std::nextafter(p[i],k*INFINITY);}}
        vector<St<dd>> es(NE);vector<Info> ei(NE);pfor(NE,[&](int e){es[e]=init<dd>(c,pp[e].data());Taylor<dd> ty{36,1e-32,CAP,WALL};ei[e]=ty.run(es[e],c.m1,c.m2,T);});
        for(int e=0;e<NE;e++){fprintf(fe,"%s,ulp_ic_shift%s,%d,%.6e\n",c.id.c_str(),ei[e].ok?"":"_INCOMPLETE",e,rdiff(es[e],best));
            fprintf(fe,"%s,ulp_ic_Efinal,%d,%.9e\n",c.id.c_str(),e,Erel(es[e],dd(c.m1)+dd(c.m2)));}}
        // finite-difference relative-motion monodromy matrix at whole orbits; r in a0, v in sqrt(GM/a0)
        double m=c.m1+c.m2,a0=std::cbrt(m*std::pow(c.P/(2*M_PI),2)),sc[6]={a0,a0,a0,std::sqrt(m/a0),std::sqrt(m/a0),std::sqrt(m/a0)};
        double SG[11];pfor(10,[&](int n0){int n=n0+1;auto b=init<dd>(c,c.p);Taylor<dd> t2{36,1e-32,CAP,WALL};t2.run(b,c.m1,c.m2,n*c.P);double J[6][6];
            for(int k=0;k<6;k++){auto s=init<dd>(c,c.p);s[k]=s[k]+dd(1e-16*sc[k]);t2.run(s,c.m1,c.m2,n*c.P);for(int i=0;i<6;i++)J[i][k]=((s[i]-b[i]).h)/sc[i]/1e-16;}
            double x[6]={1,.3,-.7,.2,.9,-.4},sg=0;for(int it=0;it<200;it++){double y[6]={0},z[6]={0};for(int i=0;i<6;i++)for(int k=0;k<6;k++)y[i]+=J[i][k]*x[k];for(int k=0;k<6;k++)for(int i=0;i<6;i++)z[k]+=J[i][k]*y[i];
                double nz=0;for(double q:z)nz+=q*q;nz=std::sqrt(nz);sg=std::sqrt(nz);for(int i=0;i<6;i++)x[i]=z[i]/nz;}
            SG[n]=sg;});
        for(int n=1;n<=10;n++)fprintf(fe,"%s,sigma_max_after_n_orbits,%d,%.6e\n",c.id.c_str(),n,SG[n]);
        // truncation-only replays
        string num=c.id.substr(7);for(const char*q:{"PRS23","PAIRWISE","PRS23_boost","PAIRWISE_boost","FIXED200"}){
            if(string(q)=="FIXED200"&&num!="75")continue;
            std::ifstream sf("data/steps_"+num+"_"+q+".txt");string l;auto s=init<dd>(c,c.p);dd sum(0);long n=0,bad=0;int mx=0;
            while(getline(sf,l)){dd h(strtod(l.c_str(),0));int it=rad.step(s,dd(c.m1),dd(c.m2),h);if(it<0)bad++;mx=std::max(mx,it);sum=sum+h;n++;}
            double a1=Erel(s,dd(c.m1)+dd(c.m2)),a2=Erel(best,dd(c.m1)+dd(c.m2));
            fprintf(fr,"%s,%s,%ld,%ld,%d,%.3e,%.6e,%.6e\n",c.id.c_str(),q,n,bad,mx,(sum-dd(T)).h/T,rdiff(s,best),std::fabs(a2/a1-1));}
        fflush(f);fflush(fe);fflush(fr);fprintf(stderr,"%s done\n",c.id.c_str());
    }
    // physical cases, two (order, tol) settings each
    struct Job{const Ic*c;double n;int K;double tol;};vector<Job> J;
    if(part=="physical")for(auto&c:ics)if(c.id.rfind("triple_",0)!=0)for(double n:{10.,20.,300.}){if(n==300&&c.id.rfind("didymos_",0)!=0)continue;J.push_back({&c,n,24,1e-24});J.push_back({&c,n,30,1e-28});}
    vector<St<dd>> R(J.size());vector<Info> II(J.size());std::atomic<size_t> nx{0};vector<std::thread> th;
    for(int t=0;t<6;t++)th.emplace_back([&]{for(size_t i;(i=nx++)<J.size();){R[i]=init<dd>(*J[i].c,J[i].c->p);Taylor<dd> ty{J[i].K,J[i].tol,CAP,WALL};II[i]=ty.run(R[i],J[i].c->m1,J[i].c->m2,J[i].n*J[i].c->P);}});
    for(auto&t:th)t.join();
    for(size_t i=0;i<J.size();i++)put(f,J[i].c->id,J[i].n,"actual_ic",106,J[i].K,J[i].tol,R[i],II[i],J[i].c->P);
    fclose(f);fclose(fe);fclose(fr);return 0;
}
