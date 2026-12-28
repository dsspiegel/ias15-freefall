#define main old_main
#include "../../diagnostics/src/reference.cpp"
#undef main
int main(){
    Ic c;double T;int n;
    Radau rad;
    while(scanf("%lf%lf%lf%d",&c.m1,&c.m2,&T,&n)==4){
        if(n<=0||n>50000)abort();
        for(double &z:c.p)if(scanf("%lf",&z)!=1)abort();
        auto s=init<dd>(c,c.p);
        St<dd> target{};
        for(int i=0;i<3;i++)if(scanf("%lf%lf",&target[i].h,&target[i].l)!=2)abort();
        int bad=0;double start=now();dd sum=0.,fix=0.;
        for(int j=0;j<n;j++){
            double h;if(scanf("%lf",&h)!=1)abort();
            dd dt=h;
            if(j==n-1){fix=dd(T)-sum-dt;dt=dd(T)-sum;}
            if(dt.h<=0||now()-start>120)abort();
            if(rad.step(s,dd(c.m1),dd(c.m2),dt)<0)bad++;
            sum=sum+dt;
        }
        if((sum-dd(T)).h!=0.)abort();
        printf("%d %.15g %.15g\n",bad,fix.h/T,rdiff(s,target));fflush(stdout);
    }
}
