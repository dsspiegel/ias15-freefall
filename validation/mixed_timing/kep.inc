        }else if ((int)ias15->adaptive_mode==6){
            if(map || r->testparticle_type || N!=r->N) abort();
            if(!reb_integrator_ias15_ensure_pair_buf(NULL,ias15,N)) abort();
            double* delta=ias15->pair_buf;
            double* dv=delta+3*N;
            const double h=dt_done;
            for(size_t k=0;k<3*N;k++){
                delta[k]=-csx[k]+h*(v0[k]+h*(a0[k]/2.+b.p0[k]/6.+b.p1[k]/12.+b.p2[k]/20.+b.p3[k]/30.+b.p4[k]/42.+b.p5[k]/56.+b.p6[k]/72.));
                dv[k]=-csv[k]+h*(a0[k]+b.p0[k]/2.+b.p1[k]/3.+b.p2[k]/4.+b.p3[k]/5.+b.p4[k]/6.+b.p5[k]/7.+b.p6[k]/8.);
            }
            double min_t2=INFINITY;
            for(size_t i=0;i<N && i<r->N_active;i++){
                for(size_t j=i+1;j<N;j++){
                    double mass=particles[i].m+particles[j].m;
                    if(mass==0.) continue;
                    double rr=r->softening*r->softening,vv=0;
                    for(int k=0;k<3;k++){
                        size_t a=3*i+k,c=3*j+k;
                        double x=(x0[c]-x0[a])+(delta[c]-delta[a]);
                        double v=(v0[c]-v0[a])+(dv[c]-dv[a]);
                        rr+=x*x;vv+=v*v;
                    }
                    double w=r->G*mass/(rr*sqrt(rr)),f=vv/rr;
                    double t2=sqrt(2.)/sqrt(w*w+f*f);
                    if(isnormal(t2)&&t2<min_t2)min_t2=t2;
                }
            }
            if(!isnormal(min_t2))abort();
            dt_new=copysign(sqrt(min_t2)*sqrt7(ias15->epsilon*5040.),dt_done);
