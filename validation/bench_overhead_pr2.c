#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "rebound.h"

/*
 * Clean vanilla wall-clock overhead benchmark (PRS23 vs PAIRWISE).
 *   - 1.0 s CPU warmup
 *   - 7 interleaved repetitions per config; reports median runtime
 *   - Hard heartbeat step/wall-clock cap + non-zero min_dt per AGENTS.md
 */

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static int cmp_double(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

static double median7(double v[7]) {
    double tmp[7];
    memcpy(tmp, v, sizeof(tmp));
    qsort(tmp, 7, sizeof(double), cmp_double);
    return tmp[3];
}

static unsigned long long rng_s = 12345ULL;
static double randu(void) {
    rng_s = rng_s * 6364136223846793005ULL + 1442695040888963407ULL;
    return (rng_s >> 11) * (1.0 / 9007199254740992.0);
}

static int g_steps = 0, g_step_lim = 500000, g_stalled = 0;
static double g_tstart = 0.0, g_wall_lim = 30.0;
static void hb_cap(struct reb_simulation* r) {
    if (++g_steps >= g_step_lim || (now_sec() - g_tstart) > g_wall_lim) {
        g_stalled = 1;
        r->status = REB_STATUS_USER;
    }
}

static struct reb_simulation* make_sim(const char* kind, int N, int mode, double eps, double softening) {
    struct reb_simulation* r = reb_simulation_create();
    reb_simulation_set_integrator(r, "ias15");
    struct reb_integrator_ias15_state* st = r->integrator.state;
    st->adaptive_mode = mode;
    st->epsilon = eps;
    st->min_dt = 1e-13;
    g_steps = 0;
    g_stalled = 0;
    g_tstart = now_sec();
    r->heartbeat = hb_cap;
    r->gravity = REB_GRAVITY_BASIC;
    r->softening = softening;

    if (strcmp(kind, "smooth_disk") == 0) {
        struct reb_particle star = {0}; star.m = 1.0;
        reb_simulation_add(r, star);
        double m_p = (N > 20) ? 1e-7 : 1e-5;
        for (int i = 1; i < N; i++) {
            double a = (N <= 10) ? (1.0 + 1.5 * (i - 1)) : (1.0 + 0.08 * (i - 1));
            double e = 0.01;
            double rad = a * (1.0 - e), v = sqrt((1.0 + e) / rad);
            double ang = 2.399963229728653 * i;
            struct reb_particle p = {0};
            p.m = m_p;
            p.x = rad * cos(ang); p.y = rad * sin(ang); p.z = 0.005 * sin(3.0 * ang);
            p.vx = -v * sin(ang); p.vy = v * cos(ang); p.vz = 0.002 * cos(3.0 * ang);
            reb_simulation_add(r, p);
        }
        r->dt = 0.05;
    } else if (strcmp(kind, "plummer") == 0) {
        rng_s = 77777ULL + N;
        for (int i = 0; i < N; i++) {
            double u = 0.05 + 0.9 * randu();
            double rad = 1.0 / sqrt(pow(u, -2.0/3.0) - 1.0);
            double ct = 2.0*randu() - 1.0, st_a = sqrt(1.0 - ct*ct), ph = 2.0*M_PI*randu();
            double vmag = 0.3 / sqrt(1.0 + rad*rad);
            struct reb_particle p = {0};
            p.m = 1.0 / N;
            p.x = rad*st_a*cos(ph); p.y = rad*st_a*sin(ph); p.z = rad*ct;
            p.vx = -vmag*sin(ph); p.vy = vmag*cos(ph); p.vz = 0.0;
            reb_simulation_add(r, p);
        }
        r->dt = 0.02;
    } else if (strcmp(kind, "4p_2000tp") == 0) {
        struct reb_particle star = {0}; star.m = 1.0;
        reb_simulation_add(r, star);
        double pm[4] = {1e-3, 3e-4, 5e-5, 5e-5};
        double pa[4] = {5.2, 9.5, 19.2, 30.1};
        for (int i = 0; i < 4; i++) {
            double v = sqrt(1.0 / pa[i]);
            double ang = 1.3 * i;
            struct reb_particle p = {0};
            p.m = pm[i]; p.x = pa[i]*cos(ang); p.y = pa[i]*sin(ang);
            p.vx = -v*sin(ang); p.vy = v*cos(ang);
            reb_simulation_add(r, p);
        }
        r->N_active = 5;
        r->testparticle_type = 0;
        rng_s = 99999ULL;
        for (int i = 0; i < 2000; i++) {
            double a = 1.5 + 35.0 * randu();
            double v = sqrt(1.0 / a);
            double ang = 2.0 * M_PI * randu();
            struct reb_particle p = {0};
            p.m = 0.0; p.x = a*cos(ang); p.y = a*sin(ang); p.z = 0.05 * (randu() - 0.5);
            p.vx = -v*sin(ang); p.vy = v*cos(ang);
            reb_simulation_add(r, p);
        }
        r->dt = 0.2;
    }
    return r;
}

static double compute_softened_energy(const struct reb_simulation* r) {
    const size_t N = r->N;
    const size_t N_active = (r->N_active == SIZE_MAX) ? N : r->N_active;
    const size_t N_interact = (r->testparticle_type == 0) ? N_active : N;
    const double eps2 = r->softening * r->softening;
    double e_kin = 0.0, e_pot = 0.0;
    for (size_t i = 0; i < N_interact; i++) {
        const struct reb_particle p = r->particles[i];
        e_kin += 0.5 * p.m * (p.vx*p.vx + p.vy*p.vy + p.vz*p.vz);
    }
    for (size_t i = 0; i < N_active; i++) {
        const struct reb_particle pi = r->particles[i];
        for (size_t j = i + 1; j < N_interact; j++) {
            const struct reb_particle pj = r->particles[j];
            const double dx = pi.x - pj.x, dy = pi.y - pj.y, dz = pi.z - pj.z;
            e_pot -= r->G * pi.m * pj.m / sqrt(dx*dx + dy*dy + dz*dz + eps2);
        }
    }
    return e_kin + e_pot;
}

int main(int argc, char** argv) {
    int quick = (argc > 1 && strcmp(argv[1], "--quick") == 0);
    const char* out_csv = (argc > 2) ? argv[2] : "vanilla_overhead_pr2_rerun.csv";

    /* 1.0 s CPU clock warmup */
    {
        double t0 = now_sec();
        while (now_sec() - t0 < 1.0) {
            struct reb_simulation* sw = make_sim("plummer", 100, REB_IAS15_ADAPTIVEMODE_PRS23, 1e-9, 0.05);
            reb_simulation_integrate(sw, 1.0);
            reb_simulation_free(sw);
        }
    }

    const int modes[2] = {REB_IAS15_ADAPTIVEMODE_PRS23, REB_IAS15_ADAPTIVEMODE_PAIRWISE};
    const char* mnames[2] = {"PRS23", "PAIRWISE"};

    struct { const char* kind; int N; double T; double eps; double soft; const char* tag; int in_quick; } cfgs[] = {
        {"smooth_disk", 5,    8000.0, 1e-9,  0.0,  "disk_N5_e9",       1},
        {"smooth_disk", 10,   4000.0, 1e-9,  0.0,  "disk_N10_e9",      0},
        {"smooth_disk", 50,    400.0, 1e-9,  0.0,  "disk_N50_e9",      1},
        {"smooth_disk", 200,    40.0, 1e-9,  0.0,  "disk_N200_e9",     1},
        {"smooth_disk", 500,    10.0, 1e-9,  0.0,  "disk_N500_e9",     1},
        {"smooth_disk", 50,    200.0, 1e-11, 0.0,  "disk_N50_e11",     0},
        {"smooth_disk", 200,    20.0, 1e-11, 0.0,  "disk_N200_e11",    0},
        {"smooth_disk", 500,     5.0, 1e-11, 0.0,  "disk_N500_e11",    0},
        {"plummer",     50,      2.0, 1e-9,  0.0,  "plum_unsoft_N50",  0},
        {"plummer",     200,     0.5, 1e-9,  0.0,  "plum_unsoft_N200", 1},
        {"plummer",     500,     0.2, 1e-9,  0.0,  "plum_unsoft_N500", 1},
        {"plummer",     50,      8.0, 1e-9,  0.05, "plum_soft_N50",    0},
        {"plummer",     200,     2.0, 1e-9,  0.05, "plum_soft_N200",   0},
        {"plummer",     500,     0.8, 1e-9,  0.05, "plum_soft_N500",   1},
        {"4p_2000tp",   2005,   30.0, 1e-9,  0.0,  "4p_2000tp",        1},
    };
    const int NC = (int)(sizeof(cfgs) / sizeof(cfgs[0]));

    FILE* fc = quick ? NULL : fopen(out_csv, "w");
    if (fc) {
        fprintf(fc, "# commit=%s\n", REB_GITHASH);
        fprintf(fc, "tag,system,N,eps,softening,mode,median_ms,overhead_pct,us_per_step,steps,rel_E_err,stalled\n");
    }

    /* Every repetition is kept, so the spread can be checked. */
    char rep_csv[512]; snprintf(rep_csv, sizeof(rep_csv), "%s.reps.csv", out_csv);
    FILE* fr = quick ? NULL : fopen(rep_csv, "w");
    if (fr) fprintf(fr, "# commit=%s\ntag,mode,rep,ms\n", REB_GITHASH);

    printf("=== Vanilla Wall-Clock Overhead (PRS23 vs PAIRWISE, median of 7 interleaved reps) ===\n");
    for (int ci = 0; ci < NC; ci++) {
        if (quick && !cfgs[ci].in_quick) continue;
        double times[2][7];
        uint64_t steps[2] = {0};
        double dE[2] = {0};
        int stalled[2] = {0};
        for (int rep = 0; rep < 7; rep++) {
            for (int mi = 0; mi < 2; mi++) {
                struct reb_simulation* r = make_sim(cfgs[ci].kind, cfgs[ci].N, modes[mi], cfgs[ci].eps, cfgs[ci].soft);
                r->exact_finish_time = 0;
                double E0 = (r->softening > 0.0) ? compute_softened_energy(r) : reb_simulation_energy(r);
                double t0 = now_sec();
                reb_simulation_integrate(r, cfgs[ci].T);
                times[mi][rep] = (now_sec() - t0) * 1e3;
                if (g_stalled || r->status != REB_STATUS_SUCCESS || !(r->t >= cfgs[ci].T)) {
                    fprintf(stderr, "FATAL: %s %s rep %d stopped at t=%.6e of %.6e\n", cfgs[ci].tag, mnames[mi], rep, r->t, cfgs[ci].T);
                    exit(1);
                }
                if (rep > 0 && r->steps_done != steps[mi]) {
                    fprintf(stderr, "FATAL: %s %s rep %d took a different number of steps\n", cfgs[ci].tag, mnames[mi], rep);
                    exit(1);
                }
                if (fr) fprintf(fr, "%s,%s,%d,%.4f\n", cfgs[ci].tag, mnames[mi], rep, times[mi][rep]);
                if (rep == 0) {
                    steps[mi] = r->steps_done;
                    stalled[mi] = g_stalled;
                    double E1 = (r->softening > 0.0) ? compute_softened_energy(r) : reb_simulation_energy(r);
                    dE[mi] = fabs((E1 - E0) / (fabs(E0) + 1e-30));
                }
                reb_simulation_free(r);
            }
        }
        double base_ms = median7(times[0]);
        printf("\n-- %s (%s, N=%d, eps=%.0e, soft=%.2f, T=%.1f) --\n",
               cfgs[ci].tag, cfgs[ci].kind, cfgs[ci].N, cfgs[ci].eps, cfgs[ci].soft, cfgs[ci].T);
        for (int mi = 0; mi < 2; mi++) {
            double med = median7(times[mi]);
            double ov = 100.0 * (med - base_ms) / base_ms;
            double us_per_step = (steps[mi] > 0) ? (med * 1e3 / (double)steps[mi]) : 0.0;
            printf("  %-10s | %7.2f ms (%+6.2f%%) | %8.2f us/step | steps=%6llu | dE=%.2e%s\n",
                   mnames[mi], med, ov, us_per_step, (unsigned long long)steps[mi], dE[mi],
                   stalled[mi] ? " [STALLED]" : "");
            if (fc) {
                fprintf(fc, "%s,%s,%d,%.1e,%.2f,%s,%.4f,%.3f,%.4f,%llu,%.6e,%d\n",
                        cfgs[ci].tag, cfgs[ci].kind, cfgs[ci].N, cfgs[ci].eps, cfgs[ci].soft,
                        mnames[mi], med, ov, us_per_step, (unsigned long long)steps[mi], dE[mi], stalled[mi]);
            }
        }
    }
    if (fc) fclose(fc);
    return 0;
}
