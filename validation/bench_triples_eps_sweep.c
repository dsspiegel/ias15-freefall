#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <pthread.h>
#include "run_guard.h"

/*
 * Tolerance sweep on the seed-2026122801 1,000-triple set (same draws and reference
 * definition as session3_pr2_frozen/bench_triples_fresh_pr2.c).
 * Question: are GLOBAL stalls and PRS23 errors on hierarchical triples specific to eps = 1e-9?
 *
 * Usage:  bench_triples_eps_sweep [out_prefix]              run, write <prefix>.csv and <prefix>_summary.csv
 *         bench_triples_eps_sweep --reduce in.csv out.csv   summarize an existing sweep file, no integrations
 * The default prefix is triples_eps_sweep_rerun, so the published files are never overwritten.
 * Summary errors are sorted[n/2] and sorted[(int)(0.95 n)] over completed runs only, nan if none completed.
 * The references here are the superseded fixed-step ones; see converged/ for the results quoted on the site.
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

static const int TMODES[3] = {
    REB_IAS15_ADAPTIVEMODE_GLOBAL,
    REB_IAS15_ADAPTIVEMODE_PRS23,
    REB_IAS15_ADAPTIVEMODE_PAIRWISE
};
#define NEPS 9
static const double EPS[NEPS] = {1e-4,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10,1e-11,1e-12};
static const char* TMNAMES[3] = {"GLOBAL", "PRS23", "PAIRWISE"};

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
        if (!guard_run(ref, T, 400001, 600.0, ref_st->min_dt)) {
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

        for (int ei = 0; ei < NEPS; ei++) for (int mi = 0; mi < 3; mi++) {
            const int slot = (ei*3 + mi) * w->Ntriples + idx;
            struct reb_simulation* r = reb_simulation_create();
            reb_simulation_set_integrator(r, "ias15");
            struct reb_integrator_ias15_state* st = r->integrator.state;
            st->adaptive_mode = TMODES[mi];
            st->epsilon = EPS[ei];
            st->min_dt = 1e-13 * t->P_bin;
            setup_triple(r, t);
            r->dt = 0.01 * t->P_bin;
            int stld = !guard_run(r, T, 50001, 600.0, st->min_dt);
            if (g_guard.floor_hits) fprintf(stderr, "min_dt floor: idx=%d mode=%s eps=%.0e hits=%llu\n", idx, TMNAMES[mi], EPS[ei], (unsigned long long)g_guard.floor_hits);
            double dx = (r->particles[2].x - r->particles[1].x) - rdx;
            double dy = (r->particles[2].y - r->particles[1].y) - rdy;
            double dz = (r->particles[2].z - r->particles[1].z) - rdz;
            w->err[slot] = sqrt(dx*dx + dy*dy + dz*dz) / rn;
            w->spo[slot] = (double)r->steps_done / 10.0;
            w->stalled[slot] = stld;
            reb_simulation_free(r);
        }
    }
    return NULL;
}

/* One summary row per mode and tolerance; arrays are indexed [(ei*3 + mi)*NT + i]. A completed run with a non-finite
 * error is an error in the pipeline, not a data point, so stop. */
static void write_summary(const char* path, const char* header, int NT, const double* err, const double* spo, const int* stalled) {
    FILE* g = fopen(path, "w");
    if (!g) { perror(path); exit(1); }
    fprintf(g, "%s\nmode,eps,median_steps_per_orb,n_completed,completed_median_err,completed_p95_err,n_gt_1e-4_or_stalled,n_stalled\n", header);
    double* ev = malloc(sizeof(double)*NT); double* sv = malloc(sizeof(double)*NT);
    for (int mi = 0; mi < 3; mi++) for (int ei = 0; ei < NEPS; ei++) {
        int nc = 0, bad = 0;
        for (int i = 0; i < NT; i++) {
            const int k = (ei*3 + mi)*NT + i;
            sv[i] = spo[k];
            if (stalled[k]) continue;
            if (!isfinite(err[k])) { fprintf(stderr, "FATAL: non-finite error on completed run %d\n", i); exit(1); }
            ev[nc++] = err[k]; bad += err[k] > 1e-4;
        }
        qsort(ev, nc, sizeof(double), cmp_double); qsort(sv, NT, sizeof(double), cmp_double);
        fprintf(g, "%s,%.0e,%.1f,%d,%.2e,%.2e,%d,%d\n", TMNAMES[mi], EPS[ei], sv[NT/2], nc,
                nc ? ev[nc/2] : NAN, nc ? ev[(int)(0.95*nc)] : NAN, bad + NT - nc, NT - nc);
    }
    free(ev); free(sv); fclose(g);
}

static int reduce(const char* in, const char* out) {
    const int NT = 1000, total = 3 * NEPS * NT;
    FILE* f = fopen(in, "r");
    if (!f) { perror(in); return 1; }
    double* err = calloc(total, sizeof(double)); double* spo = calloc(total, sizeof(double));
    int* stalled = calloc(total, sizeof(int)); char* seen = calloc(total, 1);
    char line[512], header[512] = "#"; int n = 0;
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#') { line[strcspn(line, "\r\n")] = 0; snprintf(header, sizeof(header), "%.300s | recomputed from %.150s", line, in); continue; }
        int idx, st, mi = -1, ei = -1; char mode[16], ee[32]; double eps, s;
        if (sscanf(line, "%d,%*[^,],%15[^,],%lf,%31[^,],%lf,%d", &idx, mode, &eps, ee, &s, &st) != 6) continue;
        for (int k = 0; k < 3; k++) if (!strcmp(mode, TMNAMES[k])) mi = k;
        for (int k = 0; k < NEPS; k++) if (fabs(eps/EPS[k] - 1.0) < 1e-6) ei = k;
        if (mi < 0 || ei < 0 || idx < 0 || idx >= NT) { fprintf(stderr, "bad row: %s", line); return 1; }
        const int k = (ei*3 + mi)*NT + idx;
        if (seen[k]) { fprintf(stderr, "duplicate row: %s", line); return 1; }
        seen[k] = 1; n++; err[k] = strtod(ee, NULL); spo[k] = s; stalled[k] = st;
    }
    fclose(f);
    if (n != total) { fprintf(stderr, "expected %d rows, read %d\n", total, n); return 1; }
    write_summary(out, header, NT, err, spo, stalled);
    free(err); free(spo); free(stalled); free(seen);
    return 0;
}

int main(int argc, char** argv) {
    if (argc == 4 && !strcmp(argv[1], "--reduce")) return reduce(argv[2], argv[3]);
    const char* prefix = (argc > 1) ? argv[1] : "triples_eps_sweep_rerun";
    char fn[512], gn[512], header[128];
    snprintf(fn, sizeof(fn), "%s.csv", prefix); snprintf(gn, sizeof(gn), "%s_summary.csv", prefix);
    const int NT = 1000;
    const unsigned long long seed = 2026122801ULL;
    printf("=== 1,000-Triple Tolerance Sweep (seed=%llu, commit=%s) ===\n", seed, REB_GITHASH);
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

    double* err = calloc(3 * NEPS * NT, sizeof(double));
    double* spo = calloc(3 * NEPS * NT, sizeof(double));
    int* stalled = calloc(3 * NEPS * NT, sizeof(int));

    const int nthreads = 8;
    Work works[8]; pthread_t th[8];
    for (int t = 0; t < nthreads; t++) {
        works[t] = (Work){t, nthreads, NT, ics, err, spo, stalled};
        pthread_create(&th[t], NULL, worker, &works[t]);
    }
    for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);

    snprintf(header, sizeof(header), "# commit=%s seed=%llu", REB_GITHASH, seed);
    FILE* f = fopen(fn, "w");
    if (!f) { perror(fn); return 1; }
    fprintf(f, "%s\nidx,e_in,mode,eps,rel_err,steps_per_orb,stalled\n", header);
    for (int mi = 0; mi < 3; mi++) for (int ei = 0; ei < NEPS; ei++) for (int i = 0; i < NT; i++) {
        const int k = (ei*3 + mi)*NT + i;
        fprintf(f, "%d,%.4f,%s,%.0e,%.6e,%.3f,%d\n", i, ics[i].e_in, TMNAMES[mi], EPS[ei], stalled[k] ? NAN : err[k], spo[k], stalled[k]);
    }
    fclose(f);
    write_summary(gn, header, NT, err, spo, stalled);
    free(ics); free(err); free(spo); free(stalled);
    return 0;
}
