// Converged references. No REBOUND code is used here.
//   refs jacobi OUT IDS : three-body ICs; Taylor code of ../diagnostics/src/reference.cpp, included unchanged.
//   refs nbody  OUT IDS : any N; Taylor series in inertial coordinates with the same dd / GMP number types (written for session 13).
//   refs replay OUT LIST: replays the accepted IAS15 steps of three-body runs (build/steps/ID_MODE_FRAME.txt) with a converged
//                         8-node Gauss-Radau step in double-double (session 5 Radau code), i.e. timestepping error without FP64 roundoff.
// Policy for both references: double-double orders 24 (tol 1e-24) and 36 (tol 1e-32); if either run is incomplete or the two differ by
// >= 1e-12, repeat in 256-bit GMP at orders 40/50. Guards: 2e6 steps, 600 s wall, completion flag.
#define main session5_main
#include "../../diagnostics/src/reference.cpp"
#undef main
#include <mutex>
#include <set>
static const long CAPS=2000000; static const double WALLS=600; static const int NTHR=getenv("NTHR")?atoi(getenv("NTHR")):7;
struct Row{string id;double P,T;int N,np;double m[11],s[11][6];};
template<class T> using V6=vector<std::array<T,6>>;
static double nrm(const double*v){return std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);}
template<class T> struct NB{
    int K;double tol;
    struct Obs{double Epk[2]={-INFINITY,-INFINITY},tf[2]={-1,-1};long steps=0;bool ok=false;};
    static double E(const Row&c,const V6<T>&s,int j){double d[6];for(int q=0;q<6;q++){T z=s[2+j][q]-s[1][q];d[q]=D(z);}return 0.5*(d[3]*d[3]+d[4]*d[4]+d[5]*d[5])-(c.m[1]+c.m[2+j])/nrm(d);}
    Obs run(const Row&c,V6<T>&s){
        const int N=c.N,NP=N*(N-1)/2;Obs O;vector<T> x((K+1)*N*3),v((K+1)*N*3),d((K+1)*NP*3),u((K+1)*NP),w((K+1)*NP);T one(1.0);
        vector<int> I,J;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){I.push_back(i);J.push_back(j);}
        vector<T> M;for(int i=0;i<N;i++)M.push_back(T(c.m[i]));
        T t(0.0),TE(c.T);double t0=now();
        auto obs=[&]{for(int j=0;j<c.np;j++){double e=E(c,s,j);if(e>O.Epk[j])O.Epk[j]=e;if(e>=0&&O.tf[j]<0)O.tf[j]=D(t);}};obs();
        while(true){T rem=TE-t;if(D(rem)<=0){O.ok=true;break;}if(O.steps>=CAPS||now()-t0>WALLS)break;
            for(int i=0;i<N;i++)for(int q=0;q<3;q++){x[i*3+q]=s[i][q];v[i*3+q]=s[i][3+q];}
            for(int n=0;n<=K;n++){T*xn=&x[n*N*3];
                for(int p=0;p<NP;p++)for(int q=0;q<3;q++)d[(n*NP+p)*3+q]=xn[J[p]*3+q]-xn[I[p]*3+q];
                if(n==K)break;
                vector<T> a(N*3,T(0.0));
                for(int p=0;p<NP;p++){T z(0.0);for(int k=0;k<=n;k++)for(int q=0;q<3;q++)z=z+d[(k*NP+p)*3+q]*d[((n-k)*NP+p)*3+q];u[n*NP+p]=z;
                    if(n==0){T r=sqrt(z);w[p]=one/(z*r);}
                    else{T b(0.0);for(int k=0;k<n;k++)b=b+T(-1.5*(n-k)-k)*u[(n-k)*NP+p]*w[k*NP+p];w[n*NP+p]=b/(T((double)n)*u[p]);}
                    for(int q=0;q<3;q++){T g(0.0);for(int k=0;k<=n;k++)g=g+d[(k*NP+p)*3+q]*w[(n-k)*NP+p];
                        a[I[p]*3+q]=a[I[p]*3+q]+M[J[p]]*g;a[J[p]*3+q]=a[J[p]*3+q]-M[I[p]]*g;}}
                T in=one/T((double)(n+1));for(int i=0;i<N*3;i++){x[(n+1)*N*3+i]=v[n*N*3+i]*in;v[(n+1)*N*3+i]=a[i]*in;}}
            double h=INFINITY; // every pair separation must be resolved relative to its own size
            for(int p=0;p<NP;p++){double z[3];for(int q=0;q<3;q++)z[q]=D(d[p*3+q]);double r0=nrm(z);for(int n=K-1;n<=K;n++){double y=0;for(int q=0;q<3;q++)y=std::max(y,std::fabs(D(d[(n*NP+p)*3+q])));
                if(y>0)h=std::min(h,std::exp((std::log(tol)+std::log(r0)-std::log(y))/n));}}
            bool last=h>=D(rem);T H=last?rem:T(h);
            for(int i=0;i<N;i++)for(int q=0;q<3;q++){T a=x[(K*N+i)*3+q],b=v[(K*N+i)*3+q];for(int n=K-1;n>=0;n--){a=a*H+x[(n*N+i)*3+q];b=b*H+v[(n*N+i)*3+q];}s[i][q]=a;s[i][3+q]=b;}
            t=t+H;O.steps++;obs();if(last){O.ok=true;break;}}
        return O;}
};
template<class T> V6<T> start(const Row&c){V6<T> s(c.N);for(int i=0;i<c.N;i++)for(int j=0;j<6;j++)s[i][j]=T(c.s[i][j]);return s;}
// output coordinates: satellites relative to primary, everything else relative to the Sun
template<class T> vector<T> rels(const Row&c,const V6<T>&s){vector<T> o;for(int i=1;i<c.N;i++){int b=(i>=2&&i<2+c.np)?1:0;for(int j=0;j<6;j++)o.push_back(s[i][j]-s[b][j]);}return o;}
template<class T> double sdiff(const vector<T>&a,const vector<T>&b,size_t i0,size_t i1){double w=0;for(size_t o=i0;o<i1;o+=3){double z=0,n=0;for(int i=0;i<3;i++){T d=a[o+i]-b[o+i];z+=D(d)*D(d);n+=D(b[o+i])*D(b[o+i]);}w=std::max(w,std::sqrt(z/n));}return w;}
static void hl(const dd&a,double&h,double&l){h=a.h;l=a.l;}
static void hl(const mpf_class&a,double&h,double&l){h=a.get_d();mpf_class r=a-mpf_class(h);l=r.get_d();}
struct Out{bool ok=false;double diff=INFINITY,Epk[2]={NAN,NAN},tf[2]={-1,-1},Ef[2]={NAN,NAN};long s1=0,s2=0;vector<std::array<double,2>> r;};
template<class T> Out donb(const Row&c,int K1,double t1,int K2,double t2){Out o;auto a=start<T>(c),b=start<T>(c);NB<T> A{K1,t1},B{K2,t2};auto x=A.run(c,a),y=B.run(c,b);auto p=rels(c,a),q=rels(c,b);
    o.ok=x.ok&&y.ok;o.diff=sdiff(p,q,6,6+6*c.np);o.s1=x.steps;o.s2=y.steps;for(int j=0;j<c.np;j++){o.Epk[j]=y.Epk[j];o.tf[j]=y.tf[j];o.Ef[j]=NB<T>::E(c,b,j);}
    double all=sdiff(p,q,0,p.size());o.diff=std::max(o.diff,all);for(auto&z:q){double h,l;hl(z,h,l);o.r.push_back({h,l});}return o;}
template<class T> Out dojac(const Row&c,int K1,double t1,int K2,double t2){Out o;Ic ic;ic.m1=c.m[1];ic.m2=c.m[2];ic.P=c.P;for(int i=0;i<3;i++)for(int j=0;j<6;j++)ic.p[6*i+j]=c.s[i][j];
    St<T> a=init<T>(ic,ic.p),b=a;Taylor<T> A{K1,t1,CAPS,WALLS},B{K2,t2,CAPS,WALLS};auto x=A.run(a,ic.m1,ic.m2,c.T),y=B.run(b,ic.m1,ic.m2,c.T);
    vector<T> p(a.begin(),a.end()),q(b.begin(),b.end());o.ok=x.ok&&y.ok;o.diff=sdiff(p,q,0,12);o.s1=x.steps;o.s2=y.steps;o.Epk[0]=y.Epk;o.tf[0]=y.tfirst;T m=T(ic.m1)+T(ic.m2);o.Ef[0]=Erel(b,m);
    T f2=T(ic.m2)/m;vector<T> z(12);for(int i=0;i<6;i++){z[i]=b[6+i]-f2*b[i];z[6+i]=b[i];}for(auto&g:z){double h,l;hl(g,h,l);o.r.push_back({h,l});}return o;}
static vector<Row> load(){vector<Row> R;std::ifstream f("data/ics.csv");string l;while(getline(f,l)){if(l[0]=='#'||l.rfind("id,",0)==0)continue;std::stringstream ss(l);string x;vector<string> w;while(getline(ss,x,','))w.push_back(x);
    Row c;c.id=w[0];c.P=strtod(w[6].c_str(),0);c.T=strtod(w[8].c_str(),0);c.N=atoi(w[10].c_str());c.np=atoi(w[11].c_str());
    for(int i=0;i<c.N;i++){c.m[i]=strtod(w[12+7*i].c_str(),0);for(int j=0;j<6;j++)c.s[i][j]=strtod(w[13+7*i+j].c_str(),0);}R.push_back(c);}return R;}
static int replay(const char*out,const char*list){auto R=load();vector<std::array<string,3>> L;{std::ifstream f(list);std::array<string,3> a;while(f>>a[0]>>a[1]>>a[2])L.push_back(a);}
    vector<string> o(L.size());const Radau rad0;std::atomic<size_t> nx{0};vector<std::thread> th;
    for(int k=0;k<NTHR;k++)th.emplace_back([&]{Radau rad=rad0;for(size_t i;(i=nx++)<L.size();){const Row*c=nullptr;for(auto&r:R)if(r.id==L[i][0])c=&r;if(!c||c->N!=3){o[i]="BAD\n";continue;}
        Ic ic;ic.m1=c->m[1];ic.m2=c->m[2];ic.P=c->P;for(int a=0;a<3;a++)for(int j=0;j<6;j++)ic.p[6*a+j]=c->s[a][j];auto s=init<dd>(ic,ic.p),b=s;Taylor<dd> ty{36,1e-32,CAPS,WALLS};auto I=ty.run(b,ic.m1,ic.m2,c->T);
        std::ifstream f("build/steps/"+L[i][0]+"_"+L[i][1]+"_"+L[i][2]+".txt");string l;long n=0,bad=0;dd sum(0);double w=now();bool cap=false;
        while(getline(f,l)){dd h(strtod(l.c_str(),0));if(rad.step(s,dd(ic.m1),dd(ic.m2),h)<0)bad++;sum=sum+h;if(++n>=CAPS||now()-w>WALLS){cap=true;break;}}
        char z[400];snprintf(z,sizeof z,"%s,%s,%s,%d,%ld,%ld,%.3e,%.6e\n",L[i][0].c_str(),L[i][1].c_str(),L[i][2].c_str(),!cap&&n>0&&I.ok,n,bad,(sum-dd(c->T)).h/c->T,rdiff(s,b));o[i]=z;}});
    for(auto&t:th)t.join();FILE*f=fopen(out,"w");fprintf(f,"id,mode,frame,completed,steps,unconverged_steps,sum_dt_minus_T_over_T,truncation_err\n");for(auto&x:o)fputs(x.c_str(),f);fclose(f);return 0;}
int main(int argc,char**argv){
    if(argc==4&&string(argv[1])=="replay")return replay(argv[2],argv[3]);
    if(argc!=4)return 2;bool jac=string(argv[1])=="jacobi";mpf_set_default_prec(256);
    std::set<string> want,have;{std::ifstream f(argv[3]);string l;while(f>>l)want.insert(l);}{std::ifstream f(argv[2]);string l;while(getline(f,l))have.insert(l.substr(0,l.find(',')));}
    vector<Row> R;for(auto&c:load())if(want.count(c.id)&&!have.count(c.id)){if(jac&&c.N!=3)return 4;R.push_back(c);}
    FILE*f=fopen(argv[2],"a");if(!f)return 3;fseek(f,0,SEEK_END);if(ftell(f)==0)fprintf(f,"id,arith,orders,completed,max_order_diff,converged,dd_order_diff,steps_lo,steps_hi,E_final_1,E_peak_1,t_first_unbound_P_1,E_final_2,E_peak_2,t_first_unbound_P_2,rel_hi_lo\n");
    std::atomic<size_t> nx{0};std::atomic<int> done{0};std::mutex mu;double t0=now(),tp=t0;vector<std::thread> th;
    for(int k=0;k<NTHR;k++)th.emplace_back([&]{for(size_t i;(i=nx++)<R.size();){const Row&c=R[i];
        Out o=jac?dojac<dd>(c,24,1e-24,36,1e-32):donb<dd>(c,24,1e-24,36,1e-32);double d0=o.diff;bool e=!(o.ok&&o.diff<1e-12);
        if(e)o=jac?dojac<mpf_class>(c,40,1e-38,50,1e-46):donb<mpf_class>(c,40,1e-38,50,1e-46);
        std::lock_guard<std::mutex> g(mu);fprintf(f,"%s,%s,%s,%d,%.4e,%d,%.4e,%ld,%ld",c.id.c_str(),e?"gmp256":"dd",e?"40/50":"24/36",o.ok,o.diff,o.ok&&o.diff<1e-12,d0,o.s1,o.s2);
        for(int j=0;j<2;j++)fprintf(f,",%.12e,%.12e,%.8g",o.Ef[j],o.Epk[j],o.tf[j]<0?-1:o.tf[j]/c.P);fprintf(f,",");for(size_t q=0;q<o.r.size();q++)fprintf(f,"%s%a %a",q?" ":"",o.r[q][0],o.r[q][1]);fprintf(f,"\n");fflush(f);
        int n=++done;if(now()-tp>10||n==(int)R.size()){tp=now();fprintf(stderr,"refs %s %d/%zu elapsed %.0fs ETA %.0fs\n",argv[1],n,R.size(),tp-t0,(tp-t0)*(R.size()-n)/n);}}});
    for(auto&t:th)t.join();fclose(f);return 0;}
