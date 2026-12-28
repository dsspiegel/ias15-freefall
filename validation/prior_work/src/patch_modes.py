"""Adds three literature timestep rules (modes 5-7) to an exported copy of REBOUND 79cf263. Experiment only."""
import sys
d=sys.argv[1]; p=d+'/integrator_ias15.c'; s=open(p).read()
a='        }else{ // REB_IAS15_ADAPTIVEMODE_PAIRWISE\n'; assert s.count(a)==1
new='''        }else if ((int)ias15->adaptive_mode >= 5){ // EXPERIMENT: 5 RELPRS, 6 KEPPAIR, 7 TIDAL
            double tau2_min = INFINITY; // physical time^2
            const double T1 = dt_done, eps2 = r->softening*r->softening;
            for (size_t i=0;i<N;i++){
                double Tij[3][3] = {{0}};
                for (size_t j=0;j<N;j++){
                    if (j==i) continue;
                    if ((int)ias15->adaptive_mode != 7 && j<i) continue;
                    double d[3], v[3], A[3], J[3], S[3], r2=eps2, v2=0, A2=0, J2=0, S2=0;
                    for (int c=0;c<3;c++){
                        const size_t ki=3*i+c, kj=3*j+c;
                        #define DB(q) (b.p##q[kj]-b.p##q[ki])
                        const double b0=DB(0),b1=DB(1),b2=DB(2),b3=DB(3),b4=DB(4),b5=DB(5),b6=DB(6), da=a0[kj]-a0[ki], dv=v0[kj]-v0[ki];
                        #undef DB
                        d[c]=(x0[kj]-x0[ki])-(csx[kj]-csx[ki])+T1*(dv+T1*(da/2.+b0/6.+b1/12.+b2/20.+b3/30.+b4/42.+b5/56.+b6/72.));
                        v[c]=dv-(csv[kj]-csv[ki])+T1*(da+b0/2.+b1/3.+b2/4.+b3/5.+b4/6.+b5/7.+b6/8.);
                        A[c]=da+b0+b1+b2+b3+b4+b5+b6;
                        J[c]=(b0+2.*b1+3.*b2+4.*b3+5.*b4+6.*b5+7.*b6)/T1;
                        S[c]=(2.*b1+6.*b2+12.*b3+20.*b4+30.*b5+42.*b6)/T1/T1;
                        r2+=d[c]*d[c]; v2+=v[c]*v[c]; A2+=A[c]*A[c]; J2+=J[c]*J[c]; S2+=S[c]*S[c];
                    }
                    const double mj=particles[map?map[j]:j].m, mi=particles[map?map[i]:i].m;
                    double t2=0;
                    if ((int)ias15->adaptive_mode == 5){
                        t2 = 2.*A2/(J2+sqrt(S2)*sqrt(A2));
                    }else if ((int)ias15->adaptive_mode == 6){
                        const double w=r->G*(mi+mj)/(r2*sqrt(r2)), f=v2/r2;
                        t2 = sqrt(2.)/sqrt(w*w+f*f);
                    }else{
                        const double w=r->G*mj/(r2*sqrt(r2));
                        for (int e=0;e<3;e++) for (int f=0;f<3;f++) Tij[e][f] += w*(3.*d[e]*d[f]/r2-(e==f));
                    }
                    if (isnormal(t2) && t2<tau2_min) tau2_min=t2;
                }
                if ((int)ias15->adaptive_mode == 7){
                    double n2=0; for (int e=0;e<3;e++) for (int f=0;f<3;f++) n2+=Tij[e][f]*Tij[e][f];
                    const double t2=1./sqrt(n2/6.);
                    if (isnormal(t2) && t2<tau2_min) tau2_min=t2;
                }
            }
            if (isnormal(tau2_min)) dt_new = copysign(sqrt(tau2_min)*sqrt7(ias15->epsilon*5040.0),dt_done);
            else dt_new = dt_done/safety_factor;
'''
s=s.replace(a,new+a); open(p,'w').write(s)
