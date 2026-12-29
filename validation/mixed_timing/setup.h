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

static unsigned long long rng_s = 12345ULL;
static double randu(void) {
    rng_s = rng_s * 6364136223846793005ULL + 1442695040888963407ULL;
    return (rng_s >> 11) * (1.0 / 9007199254740992.0);
}

static struct reb_simulation* make_sim(const char* kind, int N, int mode, double eps, double softening) {
    struct reb_simulation* r = reb_simulation_create();
    reb_simulation_set_integrator(r, "ias15");
    struct reb_integrator_ias15_state* st = r->integrator.state;
    st->adaptive_mode = mode;
    st->epsilon = eps;
    r->gravity = REB_GRAVITY_BASIC;
    r->softening = softening;

    if (strcmp(kind, "smooth_disk") == 0) {
        struct reb_particle star = {0}; star.m = 1.0;
        reb_simulation_add(r, star);
        double m_p = (N > 20) ? 1e-7 : 1e-5;
        for (int i = 1; i < N; i++) {
            double a = (N <= 10) ? (1.0 + 1.5 * (i - 1)) : (1.0 + 0.08 * (i - 1));
            if(mixed) a=1.+14.*(i-1)/(N-2);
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
        if(mixed) addbin(r);
        r->N_active = mixed ? 7 : 5;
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
