// Converged references for all 1,000 triples. Reuses the Taylor/Radau code of ../src/reference.cpp unchanged.
//   ref1000 refs        : double-double, orders 24 (tol 1e-24) and 36 (tol 1e-32) on every triple; any triple with
//                         max_order_diff >= 1e-12 (or an incomplete run) is escalated to GMP 256-bit, orders 40/50.
//   ref1000 gmp LIST    : GMP 256-bit, orders 40 and 50, for the listed idx (audit of the double-double references)
//   ref1000 replay LIST : replay accepted IAS15 dt sequences with a converged Gauss-Radau step in double-double
// Guards on every integration: step cap 2e6, wall cap 600 s, completion flag.
#define main session5_main
#include "../../src/reference.cpp"
#undef main
static const int NTHR=7; static const long CAPS=2000000; static const double WALLS=600;
template<class F> void par(int n,F fn){std::atomic<int> nx{0};vector<std::thread> th;for(int t=0;t<NTHR;t++)th.emplace_back([&]{for(int i;(i=nx++)<n;)fn(i);});for(auto&t:th)t.join();}
static vector<Ic> load(){vector<Ic> v;std::ifstream f("data/ics1000.csv");string l;while(getline(f,l)){if(l[0]=='#'||l.rfind("idx,",0)==0)continue;std::stringstream ss(l);string x;Ic c;getline(ss,c.id,',');
    for(int i=0;i<6;i++)getline(ss,x,',');double q[21];for(double&z:q){getline(ss,x,',');z=strtod(x.c_str(),0);}c.P=q[0];c.m1=q[1];c.m2=q[2];std::copy(q+3,q+21,c.p);v.push_back(c);}return v;}
template<class T> double diff(const St<T>&a,const St<T>&b){double w=0;for(int o=0;o<6;o+=3){double z=0,n=0;for(int i=o;i<o+3;i++){T d=a[i]-b[i];z+=D(d)*D(d);n+=D(b[i])*D(b[i]);}w=std::max(w,std::sqrt(z/n));}return w;} // max of relative position and velocity difference
static St<mpf_class> up(const St<dd>&s){St<mpf_class> o;for(int i=0;i<12;i++){mpf_class a(s[i].h),b(s[i].l);o[i]=a+b;}return o;}
static St<dd> down(const St<mpf_class>&s){St<dd> o;for(int i=0;i<12;i++){double h=s[i].get_d();mpf_class r=s[i]-mpf_class(h);o[i]=qts(h,r.get_d());}return o;}
struct G{St<mpf_class> a,b;Info ia,ib;};
static void gmp(const Ic&c,G&g){double T=10.0*c.P;g.a=init<mpf_class>(c,c.p);g.b=g.a;Taylor<mpf_class> t1{40,1e-38,CAPS,WALLS},t2{50,1e-46,CAPS,WALLS};g.ia=t1.run(g.a,c.m1,c.m2,T);g.ib=t2.run(g.b,c.m1,c.m2,T);}
int main(int argc,char**argv){
    if(argc<2)return 2; string cmd=argv[1]; mpf_set_default_prec(256); auto ic=load(); if(ic.size()!=1000)return 3; const double t0=now();
    if(cmd=="refs"){
        vector<St<dd>> A(1000),B(1000);vector<Info> IA(1000),IB(1000);vector<double> df(1000);
        par(1000,[&](int i){auto&c=ic[i];double T=10.0*c.P;A[i]=init<dd>(c,c.p);B[i]=A[i];Taylor<dd> a{24,1e-24,CAPS,WALLS},b{36,1e-32,CAPS,WALLS};
            IA[i]=a.run(A[i],c.m1,c.m2,T);IB[i]=b.run(B[i],c.m1,c.m2,T);df[i]=diff(A[i],B[i]);});
        fprintf(stderr,"dd done %.1fs\n",now()-t0);
        vector<int> esc;for(int i=0;i<1000;i++)if(!(IA[i].ok&&IB[i].ok&&df[i]<1e-12))esc.push_back(i);
        vector<G> g(esc.size());par(esc.size(),[&](int k){gmp(ic[esc[k]],g[k]);});
        FILE*f=fopen("data/refs1000.csv","w");fprintf(f,"idx,arith,orders,completed,max_order_diff,converged,escalated,dd_order_diff,steps_lo,steps_hi,E0,E_final,E_peak,t_Epeak_P,t_first_unbound_P,r_max,r_min,q_min,x,x_lo,y,y_lo,z,z_lo,vx,vx_lo,vy,vy_lo,vz,vz_lo\n");
        int bad=0;for(int i=0,k=0;i<1000;i++){bool e=k<(int)esc.size()&&esc[k]==i;St<dd> s=B[i];Info a=IA[i],b=IB[i];double d=df[i];if(e){s=down(g[k].b);a=g[k].ia;b=g[k].ib;d=diff(g[k].a,g[k].b);k++;}
            bool ok=a.ok&&b.ok&&d<1e-12;bad+=!ok;dd m=dd(ic[i].m1)+dd(ic[i].m2);
            fprintf(f,"%d,%s,%s,%d,%.4e,%d,%d,%.4e,%ld,%ld,%.12e,%.12e,%.12e,%.6f,%.6f,%.12e,%.12e,%.12e",i,e?"gmp256":"dd",e?"40/50":"24/36",a.ok&&b.ok,d,ok,e,df[i],a.steps,b.steps,Erel(init<dd>(ic[i],ic[i].p),m),Erel(s,m),b.Epk,b.tEpk/ic[i].P,b.tfirst<0?-1:b.tfirst/ic[i].P,b.rmax,b.rmin,b.qmin);
            for(int j=0;j<6;j++)fprintf(f,",%a,%a",s[j].h,s[j].l);fprintf(f,"\n");}
        fclose(f);fprintf(stderr,"escalated=%zu unresolved=%d total %.1fs\n",esc.size(),bad,now()-t0);return 0;}
    if(argc!=3)return 2;
    if(cmd=="gmp"){vector<int> L;{std::ifstream f(argv[2]);int i;while(f>>i)L.push_back(i);}
        vector<string> o(L.size());par(L.size(),[&](int k){auto&c=ic[L[k]];G g;gmp(c,g);auto s=init<dd>(c,c.p);Taylor<dd> b{36,1e-32,CAPS,WALLS};auto I=b.run(s,c.m1,c.m2,10.0*c.P);
            char z[256];sprintf(z,"%d,%d,%.4e,%.4e\n",L[k],g.ia.ok&&g.ib.ok&&I.ok,diff(g.a,g.b),diff(up(s),g.b));o[k]=z;});
        FILE*f=fopen("data/gmp_audit.csv","w");fprintf(f,"idx,completed,gmp40_vs_gmp50,dd36_vs_gmp50\n");for(auto&x:o)fputs(x.c_str(),f);fclose(f);fprintf(stderr,"gmp audit %zu, %.1fs\n",L.size(),now()-t0);return 0;}
    if(cmd=="replay"){struct Q{int i,m;double e;};vector<Q> L;{std::ifstream f(argv[2]);Q q;while(f>>q.i>>q.m>>q.e)L.push_back(q);}
        const Radau rad0;vector<string> o(L.size());
        par(L.size(),[&](int k){Radau rad=rad0;auto&c=ic[L[k].i];char fn[128];sprintf(fn,"build/steps/%d_%d_%g.txt",L[k].i,L[k].m,L[k].e);std::ifstream sf(fn);string l;
            auto s=init<dd>(c,c.p);dd sum(0);long n=0,bad=0;int mx=0;bool cap=false;double w=now();
            while(getline(sf,l)){dd h(strtod(l.c_str(),0));int it=rad.step(s,dd(c.m1),dd(c.m2),h);if(it<0)bad++;mx=std::max(mx,it);sum=sum+h;n++;if(n>=CAPS||now()-w>WALLS){cap=true;break;}}
            auto b=init<dd>(c,c.p);Taylor<dd> ty{36,1e-32,CAPS,WALLS};auto I=ty.run(b,c.m1,c.m2,10.0*c.P);double T=10.0*c.P;
            char z[300];sprintf(z,"%d,%d,%g,%d,%ld,%ld,%d,%.3e,%.6e\n",L[k].i,L[k].m,L[k].e,!cap&&n>0&&I.ok,n,bad,mx,(sum-dd(T)).h/T,rdiff(s,b));o[k]=z;});
        FILE*f=fopen("data/replay1000.csv","w");fprintf(f,"idx,mode_id,eps,completed,steps,unconverged_steps,max_iter,sum_dt_minus_T_over_T,trunc_err\n");for(auto&x:o)fputs(x.c_str(),f);fclose(f);fprintf(stderr,"replay %zu, %.1fs\n",L.size(),now()-t0);return 0;}
    return 2;
}
