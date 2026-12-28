#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <pthread.h>
#include "run_guard.h"

/*
 * Step 4.6: PhamReinSpiegel2024 Plot 5 Brouwer's law (32 realizations to t = 1e7 rad)
 * Modes: GLOBAL, PRS23, PAIRWISE.
 * Slope window: exact two-point log-log slope over t in [g_times[15], g_times[59]] = [1.04e4, 1.00e7] rad.
 */

#define NREAL 32
#define NSAMP 60
#define NMODES 3

static const int MODES[NMODES] = {
    REB_IAS15_ADAPTIVEMODE_GLOBAL,
    REB_IAS15_ADAPTIVEMODE_PRS23,
    REB_IAS15_ADAPTIVEMODE_PAIRWISE
};
static const char* MNAMES[NMODES] = {"GLOBAL", "PRS23", "PAIRWISE"};

static double g_times[NSAMP];
static double g_errs[NMODES][NREAL][NSAMP];
static double g_signed[NMODES][NREAL][NSAMP];
static uint64_t g_steps[NMODES][NREAL];
static int g_stalled[NMODES][NREAL];  /* stays 0: an incomplete run aborts */
static uint64_t g_floor[NMODES][NREAL];

static void* run_one(void* arg) {
    int tid = *(int*)arg;
    int mi = tid / NREAL;
    int ri = tid % NREAL;
    struct reb_simulation* r = reb_simulation_create();
    reb_simulation_set_integrator(r, "ias15");
    struct reb_integrator_ias15_state* st = r->integrator.state;
    st->adaptive_mode = MODES[mi];
    st->epsilon = 1e-9;
    st->min_dt = 1e-13;

    struct reb_particle sun = {0}; sun.m = 1.0; reb_simulation_add(r, sun);
    double pm[4] = {9.547919384243266e-4, 2.858859806661308e-4, 4.366244043351563e-5, 5.151389020466115e-5};
    double pa[4] = {5.20336301, 9.53707032, 19.19126393, 30.06896348};
    double pe[4] = {0.04839266, 0.05415060, 0.04716771, 0.00858587};
    for (int i = 0; i < 4; i++) {
        double M0 = 0.7 * i + 1.0e-7 * (ri + 1) * (i + 1);
        struct reb_particle p = reb_particle_from_orbit(1.0, r->particles[0], pm[i], pa[i], pe[i], 0.02*(i+1), 0.5*i, 0.8*i, M0);
        reb_simulation_add(r, p);
    }
    reb_simulation_move_to_com(r);
    r->dt = 1.0;
    double E0 = reb_simulation_energy(r);
    for (int si = 0; si < NSAMP; si++) {
        /* 20M steps per leg and 2 h of wall time; once a leg fails, no later epoch is trusted. */
        if (!guard_run(r, g_times[si], 20000001ULL, 7200.0, st->min_dt)) {
            fprintf(stderr, "FATAL: %s realization %d stopped before t=%.3e\n", MNAMES[mi], ri, g_times[si]);
            exit(1);
        }
        g_floor[mi][ri] += g_guard.floor_hits;
        double E = reb_simulation_energy(r);
        double se = (E - E0) / E0;
        g_signed[mi][ri][si] = se;
        g_errs[mi][ri][si] = fabs(se);
    }
    g_steps[mi][ri] = r->steps_done;
    reb_simulation_free(r);
    return NULL;
}

static int cmp_d(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

int main(void) {
    for (int si = 0; si < NSAMP; si++) {
        g_times[si] = pow(10.0, 3.0 + 4.0 * si / (NSAMP - 1.0));
    }
    int total = NMODES * NREAL;
    for (int base = 0; base < total; base += 8) {
        int n = (total - base < 8) ? (total - base) : 8;
        pthread_t th[8]; int ids[8];
        for (int k = 0; k < n; k++) {
            ids[k] = base + k;
            pthread_create(&th[k], NULL, run_one, &ids[k]);
        }
        for (int k = 0; k < n; k++) pthread_join(th[k], NULL);
    }
    FILE* f = fopen("prs24_pr2_plot5_rerun.csv", "w");
    fprintf(f, "# commit=%s nreal=%d slope_window=[%.4e,%.4e] rad\n", REB_GITHASH, NREAL, g_times[15], g_times[NSAMP-1]);
    fprintf(f, "t_rad,years,mode,median_dE,p25_dE,p75_dE,max_dE,mean_signed_dE,std_signed_dE,mean_steps,std_steps,stalls\n");
    printf("=== Plot 5 Brouwer's Law (32 realizations, t in [%.3e, %.3e] rad slope window) ===\n", g_times[15], g_times[NSAMP-1]);
    for (int mi = 0; mi < NMODES; mi++) {
        double mean_steps = 0.0, var_steps = 0.0;
        int stalls = 0;
        for (int ri = 0; ri < NREAL; ri++) { mean_steps += (double)g_steps[mi][ri]; stalls += g_stalled[mi][ri]; }
        mean_steps /= NREAL;
        uint64_t floor_hits = 0;
        for (int ri = 0; ri < NREAL; ri++) floor_hits += g_floor[mi][ri];
        printf("  %-10s | min_dt floor hits=%llu\n", MNAMES[mi], (unsigned long long)floor_hits);
        for (int ri = 0; ri < NREAL; ri++) { double ds = (double)g_steps[mi][ri] - mean_steps; var_steps += ds * ds; }
        double std_steps = sqrt(var_steps / NREAL);
        for (int si = 0; si < NSAMP; si++) {
            double vals[NREAL], sum_s = 0.0, var_s = 0.0;
            for (int ri = 0; ri < NREAL; ri++) { vals[ri] = g_errs[mi][ri][si]; sum_s += g_signed[mi][ri][si]; }
            double mean_s = sum_s / NREAL;
            for (int ri = 0; ri < NREAL; ri++) { double ds = g_signed[mi][ri][si] - mean_s; var_s += ds * ds; }
            double std_s = sqrt(var_s / NREAL);
            qsort(vals, NREAL, sizeof(double), cmp_d);
            double med = 0.5 * (vals[NREAL/2 - 1] + vals[NREAL/2]);
            fprintf(f, "%.6e,%.6e,%s,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.1f,%.1f,%d\n",
                    g_times[si], g_times[si] / (2.0 * M_PI), MNAMES[mi],
                    med, vals[NREAL/4], vals[(3*NREAL)/4], vals[NREAL-1],
                    mean_s, std_s, mean_steps, std_steps, stalls);
        }
        double v0[NREAL], v1[NREAL], s1_sum = 0.0, s1_var = 0.0;
        for (int ri = 0; ri < NREAL; ri++) { v0[ri] = g_errs[mi][ri][15]; v1[ri] = g_errs[mi][ri][NSAMP-1]; s1_sum += g_signed[mi][ri][NSAMP-1]; }
        double s1_mean = s1_sum / NREAL;
        for (int ri = 0; ri < NREAL; ri++) { double ds = g_signed[mi][ri][NSAMP-1] - s1_mean; s1_var += ds * ds; }
        qsort(v0, NREAL, sizeof(double), cmp_d); qsort(v1, NREAL, sizeof(double), cmp_d);
        double m0 = 0.5*(v0[NREAL/2-1]+v0[NREAL/2]), m1 = 0.5*(v1[NREAL/2-1]+v1[NREAL/2]);
        double slope = (log10(m1) - log10(m0)) / (log10(g_times[NSAMP-1]) - log10(g_times[15]));
        printf("  %-10s | steps=%.0f (std=%.1f) | med|dE|(1e7)=%.2e | signed=%.2e (std=%.2e) | slope=%.3f | stalls=%d\n",
               MNAMES[mi], mean_steps, std_steps, m1, s1_mean, sqrt(s1_var/NREAL), slope, stalls);
    }
    fclose(f);
    return 0;
}
