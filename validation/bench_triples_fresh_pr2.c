#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <pthread.h>
#include "rebound.h"

/*
 * Step 4.5: Brand-new unseen 1,000-triple holdout (seed 2026122801ULL).
 * Modes: GLOBAL, PRS23, PAIRWISE.
 * Reference: pericenter-scaled fixed-step IAS15 (dt_ref = min(P_bin/1000, P_bin*(1-e)^1.5/200), capped at 300k steps).
 * For EVERY PAIRWISE case with rel_err > 1e-4, automatically runs /200 vs /400 reference convergence
 * and computes osculating |da/a| relative to the /400 reference, labeling cases where the reference itself
 * is not converged below the measured error as "reference-limited / unclassified".
 */

static int cmp_double(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

static unsigned long long rng_s = 0ULL;
static double randu(void) {
    rng_s = rng_s * 6364136223846793005ULL + 1442695040888963407ULL;
    return (rng_s >> 11) * (1.0 / 9007199254740992.0);
}

typedef struct {
    double m_bin, q, R_out, e_out, r_in, e_in, inc, Omega, omega, M_in, M_out, P_bin;
} TripleIC;

static void setup_triple(struct reb_simulation* r, const TripleIC* t) {
    struct reb_particle star = {0}; star.m = 1.0; reb_simulation_add(r, star);
    double m1 = t->m_bin / (1.0 + t->q), m2 = t->m_bin - m1;
    struct reb_particle com = reb_particle_from_orbit(1.0, r->particles[0], t->m_bin, t->R_out, t->e_out, 0.0, 0.0, 0.0, t->M_out);
    struct reb_particle b1 = com; b1.m = m1;
    struct reb_particle b2 = reb_particle_from_orbit(1.0, b1, m2, t->r_in, t->e_in, t->inc, t->Omega, t->omega, t->M_in);
    double f2 = m2 / t->m_bin;
    double dx=b2.x-b1.x, dy=b2.y-b1.y, dz=b2.z-b1.z;
    double dvx=b2.vx-b1.vx, dvy=b2.vy-b1.vy, dvz=b2.vz-b1.vz;
    b1.x = com.x - f2*dx; b1.y = com.y - f2*dy; b1.z = com.z - f2*dz;
    b1.vx = com.vx - f2*dvx; b1.vy = com.vy - f2*dvy; b1.vz = com.vz - f2*dvz;
    b2.x = b1.x + dx; b2.y = b1.y + dy; b2.z = b1.z + dz;
    b2.vx = b1.vx + dvx; b2.vy = b1.vy + dvy; b2.vz = b1.vz + dvz;
    reb_simulation_add(r, b1); reb_simulation_add(r, b2);
}

static double bin_a(const struct reb_simulation* r, double m_bin) {
    double dx = r->particles[2].x - r->particles[1].x;
    double dy = r->particles[2].y - r->particles[1].y;
    double dz = r->particles[2].z - r->particles[1].z;
    double dvx = r->particles[2].vx - r->particles[1].vx;
    double dvy = r->particles[2].vy - r->particles[1].vy;
    double dvz = r->particles[2].vz - r->particles[1].vz;
    double rad = sqrt(dx*dx + dy*dy + dz*dz);
    double v2 = dvx*dvx + dvy*dvy + dvz*dvz;
    return 1.0 / (2.0 / rad - v2 / m_bin);
}

static const int TMODES[3] = {
    REB_IAS15_ADAPTIVEMODE_GLOBAL,
    REB_IAS15_ADAPTIVEMODE_PRS23,
    REB_IAS15_ADAPTIVEMODE_PAIRWISE
};
static const char* TMNAMES[3] = {"GLOBAL", "PRS23", "PAIRWISE"};

static void hb_lim_thread(struct reb_simulation* r) {
    if (r->steps_done >= 50000) r->status = REB_STATUS_USER;
}

static void hb_ref200(struct reb_simulation* r) {
    if (r->steps_done >= 400000) r->status = REB_STATUS_USER;
}

static void hb_ref400(struct reb_simulation* r) {
    if (r->steps_done >= 700000) r->status = REB_STATUS_USER;
}

typedef struct {
    int tid, nthreads, Ntriples;
    const TripleIC* ics;
    double* err;     /* [3 * Ntriples] */
    double* spo;     /* [3 * Ntriples] */
    int* stalled;    /* [3 * Ntriples] */
} Work;

static double compute_dt_ref(const TripleIC* t) {
    double T = 10.0 * t->P_bin;
    double dt_ref = t->P_bin / 1000.0;
    double dt_peri = t->P_bin * pow(1.0 - t->e_in, 1.5) / 200.0;
    if (dt_peri < dt_ref) dt_ref = dt_peri;
    double dt_min_cap = T / 300000.0;
    if (dt_ref < dt_min_cap) dt_ref = dt_min_cap;
    return dt_ref;
}

static void* worker(void* arg) {
    Work* w = (Work*)arg;
    for (int idx = w->tid; idx < w->Ntriples; idx += w->nthreads) {
        const TripleIC* t = &w->ics[idx];
        double T = 10.0 * t->P_bin;
        double dt_ref = compute_dt_ref(t);
        struct reb_simulation* ref = reb_simulation_create();
        reb_simulation_set_integrator(ref, "ias15");
        struct reb_integrator_ias15_state* ref_st = ref->integrator.state;
        ref_st->epsilon = 0.0;
        ref_st->min_dt = 1e-13 * t->P_bin;
        setup_triple(ref, t);
        ref->dt = dt_ref;
        ref->heartbeat = hb_ref200;
        reb_simulation_integrate(ref, T);
        int ref_stalled = (ref->status == REB_STATUS_USER) || (ref->t < T * (1.0 - 1e-10));
        if (ref_stalled) {
            fprintf(stderr, "FATAL: fixed-step reference failed to complete for triple idx=%d (t=%.6e / %.6e, steps=%llu, status=%d)\n",
                    idx, ref->t, T, (unsigned long long)ref->steps_done, ref->status);
            reb_simulation_free(ref);
            exit(1);
        }
        double rdx = ref->particles[2].x - ref->particles[1].x;
        double rdy = ref->particles[2].y - ref->particles[1].y;
        double rdz = ref->particles[2].z - ref->particles[1].z;
        double rn = sqrt(rdx*rdx + rdy*rdy + rdz*rdz);
        if (rn == 0.0) rn = t->r_in;
        reb_simulation_free(ref);

        for (int mi = 0; mi < 3; mi++) {
            struct reb_simulation* r = reb_simulation_create();
            reb_simulation_set_integrator(r, "ias15");
            struct reb_integrator_ias15_state* st = r->integrator.state;
            st->adaptive_mode = TMODES[mi];
            st->epsilon = 1e-9;
            st->min_dt = 1e-13 * t->P_bin;
            setup_triple(r, t);
            r->dt = 0.01 * t->P_bin;
            r->heartbeat = hb_lim_thread;
            reb_simulation_integrate(r, T);
            int stld = (r->status == REB_STATUS_USER) || (r->t < T * (1.0 - 1e-10));
            double dx = (r->particles[2].x - r->particles[1].x) - rdx;
            double dy = (r->particles[2].y - r->particles[1].y) - rdy;
            double dz = (r->particles[2].z - r->particles[1].z) - rdz;
            w->err[mi * w->Ntriples + idx] = sqrt(dx*dx + dy*dy + dz*dz) / rn;
            w->spo[mi * w->Ntriples + idx] = (double)r->steps_done / 10.0;
            w->stalled[mi * w->Ntriples + idx] = stld;
            reb_simulation_free(r);
        }
    }
    return NULL;
}

int main(void) {
    const int NT = 1000;
    const unsigned long long seed = 2026122801ULL;
    printf("=== Fresh Unseen 1,000-Triple Holdout (seed=%llu, commit=%s) ===\n", seed, REB_GITHASH);
    TripleIC* ics = malloc(sizeof(TripleIC) * NT);
    rng_s = seed;
    for (int i = 0; i < NT; i++) {
        double m_bin = pow(10.0, -16.0 + 14.0 * randu());
        double q = pow(10.0, -3.0 + 3.0 * randu());
        double R_out = 0.5 * pow(80.0, randu());
        double e_out = 0.6 * randu();
        double r_hill = R_out * (1.0 - e_out) * pow(m_bin / 3.0, 1.0/3.0);
        double frac = 0.005 * pow(60.0, randu());
        double r_in = frac * r_hill;
        double e_in = 0.95 * randu();
        double inc = acos(2.0 * randu() - 1.0);
        double Omega = 2.0 * M_PI * randu();
        double omega = 2.0 * M_PI * randu();
        double M_in = 2.0 * M_PI * randu();
        double M_out = 2.0 * M_PI * randu();
        double P_bin = 2.0 * M_PI * sqrt(r_in * r_in * r_in / m_bin);
        ics[i] = (TripleIC){m_bin, q, R_out, e_out, r_in, e_in, inc, Omega, omega, M_in, M_out, P_bin};
    }

    double* err = calloc(3 * NT, sizeof(double));
    double* spo = calloc(3 * NT, sizeof(double));
    int* stalled = calloc(3 * NT, sizeof(int));

    const int nthreads = 8;
    Work works[8]; pthread_t th[8];
    for (int t = 0; t < nthreads; t++) {
        works[t] = (Work){t, nthreads, NT, ics, err, spo, stalled};
        pthread_create(&th[t], NULL, worker, &works[t]);
    }
    for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);

    FILE* f = fopen("triples_1000_fresh.csv", "w");
    fprintf(f, "# commit=%s seed=%llu\n", REB_GITHASH, seed);
    fprintf(f, "idx,m_bin,q,R_out,e_out,r_in,e_in,aext_abin,mode,rel_err,steps_per_orb,stalled\n");
    for (int i = 0; i < NT; i++) {
        double a_ext = 1.0 / (ics[i].R_out * ics[i].R_out);
        double a_bin = ics[i].m_bin / (ics[i].r_in * ics[i].r_in);
        for (int mi = 0; mi < 3; mi++) {
            fprintf(f, "%d,%.4e,%.4e,%.4f,%.4f,%.4e,%.4f,%.4e,%s,%.6e,%.3f,%d\n",
                    i, ics[i].m_bin, ics[i].q, ics[i].R_out, ics[i].e_out,
                    ics[i].r_in, ics[i].e_in, a_ext / a_bin, TMNAMES[mi],
                    err[mi*NT+i], spo[mi*NT+i], stalled[mi*NT+i]);
        }
    }
    fclose(f);

    printf("Quantile convention: upper order statistics sorted[500] (med), sorted[950] (p95); plus interpolated med.\n");
    for (int mi = 0; mi < 3; mi++) {
        double* ev = malloc(sizeof(double)*NT);
        double* sv = malloc(sizeof(double)*NT);
        int fails = 0, stls = 0, worst_i = 0; double worst_e = -1.0;
        for (int i = 0; i < NT; i++) {
            double e = err[mi*NT+i];
            ev[i] = e; sv[i] = spo[mi*NT+i];
            if (e > 1e-4) fails++;
            if (stalled[mi*NT+i]) stls++;
            if (e > worst_e) { worst_e = e; worst_i = i; }
        }
        qsort(ev, NT, sizeof(double), cmp_double);
        qsort(sv, NT, sizeof(double), cmp_double);
        printf("  %-10s | med_spo=%5.1f | med(hi)=%.2e med(interp)=%.2e p95=%.2e max=%.2e (idx=%d, e_in=%.4f) | fails(>1e-4)=%3d/%d | stalls=%d/%d\n",
               TMNAMES[mi], sv[NT/2], ev[NT/2], 0.5*(ev[NT/2-1]+ev[NT/2]), ev[(int)(0.95*NT)], ev[NT-1],
               worst_i, ics[worst_i].e_in, fails, NT, stls, NT);
        free(ev); free(sv);
    }

    /* Reference convergence (/200 vs /400) & |da/a| for EVERY PAIRWISE case with rel_err > 1e-4 */
    FILE* fc = fopen("triples_1000_fresh_refconv.csv", "w");
    fprintf(fc, "# commit=%s seed=%llu\n", REB_GITHASH, seed);
    fprintf(fc, "idx,e_in,R_out_over_r_peri,aext_abin,pair_vs_ref200,ref200_vs_ref400,pair_vs_ref400,da_over_a,classification\n");
    printf("\n=== Reference convergence (/200 vs /400) for all PAIRWISE rel_err > 1e-4 ===\n");
    int n_over = 0;
    for (int i = 0; i < NT; i++) {
        double pe200 = err[2 * NT + i];
        if (pe200 <= 1e-4) continue;
        n_over++;
        const TripleIC* t = &ics[i];
        double T = 10.0 * t->P_bin;
        double dt200 = compute_dt_ref(t);
        double dt400 = 0.5 * dt200;

        struct reb_simulation* r200 = reb_simulation_create();
        reb_simulation_set_integrator(r200, "ias15");
        struct reb_integrator_ias15_state* st200 = r200->integrator.state;
        st200->epsilon = 0.0;
        st200->min_dt = 1e-13 * t->P_bin;
        setup_triple(r200, t); r200->dt = dt200; r200->heartbeat = hb_ref200;
        reb_simulation_integrate(r200, T);
        int r200_stalled = (r200->status == REB_STATUS_USER) || (r200->t < T * (1.0 - 1e-10));
        if (r200_stalled) {
            fprintf(stderr, "FATAL: /200 reference failed to complete for triple idx=%d (t=%.6e / %.6e, steps=%llu, status=%d)\n",
                    i, r200->t, T, (unsigned long long)r200->steps_done, r200->status);
            reb_simulation_free(r200);
            exit(1);
        }
        double x200 = r200->particles[2].x - r200->particles[1].x;
        double y200 = r200->particles[2].y - r200->particles[1].y;
        double z200 = r200->particles[2].z - r200->particles[1].z;
        reb_simulation_free(r200);

        struct reb_simulation* r400 = reb_simulation_create();
        reb_simulation_set_integrator(r400, "ias15");
        struct reb_integrator_ias15_state* st400 = r400->integrator.state;
        st400->epsilon = 0.0;
        st400->min_dt = 1e-13 * t->P_bin;
        setup_triple(r400, t); r400->dt = dt400; r400->heartbeat = hb_ref400;
        reb_simulation_integrate(r400, T);
        int r400_stalled = (r400->status == REB_STATUS_USER) || (r400->t < T * (1.0 - 1e-10));
        if (r400_stalled) {
            fprintf(stderr, "FATAL: /400 reference failed to complete for triple idx=%d (t=%.6e / %.6e, steps=%llu, status=%d)\n",
                    i, r400->t, T, (unsigned long long)r400->steps_done, r400->status);
            reb_simulation_free(r400);
            exit(1);
        }
        double x400 = r400->particles[2].x - r400->particles[1].x;
        double y400 = r400->particles[2].y - r400->particles[1].y;
        double z400 = r400->particles[2].z - r400->particles[1].z;
        double a400 = bin_a(r400, t->m_bin);
        double rn = sqrt(x400*x400 + y400*y400 + z400*z400);
        if (rn == 0.0) rn = t->r_in;
        reb_simulation_free(r400);

        struct reb_simulation* rp = reb_simulation_create();
        reb_simulation_set_integrator(rp, "ias15");
        struct reb_integrator_ias15_state* st = rp->integrator.state;
        st->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE;
        st->epsilon = 1e-9; st->min_dt = 1e-13 * t->P_bin;
        setup_triple(rp, t); rp->dt = 0.01 * t->P_bin; rp->heartbeat = hb_lim_thread;
        reb_simulation_integrate(rp, T);
        int rp_stalled = (rp->status == REB_STATUS_USER) || (rp->t < T * (1.0 - 1e-10));
        if (rp_stalled) {
            fprintf(stderr, "WARNING: PAIRWISE refconv run stalled for triple idx=%d (t=%.6e / %.6e, steps=%llu)\n",
                    i, rp->t, T, (unsigned long long)rp->steps_done);
        }
        double xp = rp->particles[2].x - rp->particles[1].x;
        double yp = rp->particles[2].y - rp->particles[1].y;
        double zp = rp->particles[2].z - rp->particles[1].z;
        double ap = bin_a(rp, t->m_bin);
        reb_simulation_free(rp);

        double ref_conv = sqrt(pow(x400-x200,2) + pow(y400-y200,2) + pow(z400-z200,2)) / rn;
        double pe400 = sqrt(pow(xp-x400,2) + pow(yp-y400,2) + pow(zp-z400,2)) / rn;
        double da_a = fabs(ap - a400) / fabs(a400);
        double R_over_rp = t->R_out / (t->r_in * (1.0 - t->e_in));
        double a_ext_bin = (1.0 / (t->R_out * t->R_out)) / (t->m_bin / (t->r_in * t->r_in));
        const char* cls = (ref_conv >= 0.2 * pe400) ? "reference-limited / unclassified" : "resolved_vs_ref400";
        printf("  idx=%3d e_in=%.4f R/rp=%.2e | vs200=%.2e ref_conv=%.2e vs400=%.2e | |da/a|=%.2e | %s\n",
               i, t->e_in, R_over_rp, pe200, ref_conv, pe400, da_a, cls);
        fprintf(fc, "%d,%.4f,%.4e,%.4e,%.6e,%.6e,%.6e,%.6e,%s\n",
                i, t->e_in, R_over_rp, a_ext_bin, pe200, ref_conv, pe400, da_a, cls);
    }
    if (n_over == 0) printf("  (none: 0/1000 PAIRWISE cases exceeded 1e-4)\n");
    fclose(fc);

    free(ics); free(err); free(spo); free(stalled);
    return 0;
}
