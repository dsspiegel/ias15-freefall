#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "rebound.h"

/*
 * Step 4.3: Exact webpage uniform-a_ext sweep (aext_sweep_pr2.csv).
 * Matches ias15-freefall/index.html REBOUND_SWEEP parameters:
 *   G=1, m1=m2=0.5, a=1, T=10P (20*pi), eps=1e-9, e in {0.0, 0.7}.
 *   GLOBAL / PRS23 / PAIRWISE: 42 points = {0} U logspace(-2, 8, 41)
 *   FIXED_DT_INV_PC:           52 points = {0} U logspace(-2, 8, 51) (dt = 2*pi/200, eps = 0)
 */

static double g_aext = 0.0;
static int g_steps = 0, g_step_lim = 50000, g_stalled = 0;

static void af_const_x(struct reb_simulation* r) {
    for (size_t i = 0; i < r->N; i++) r->particles[i].ax += g_aext;
}

static void hb_cap(struct reb_simulation* r) {
    if (++g_steps >= g_step_lim) {
        g_stalled = 1;
        r->status = REB_STATUS_USER;
    }
}

static void run_one(FILE* f, double ecc, const char* mname, int mode, int fixed_dt, double aext) {
    const double P = 2.0 * M_PI;
    const double T = 10.0 * P;
    const double r0 = 1.0 - ecc;
    const double v0 = sqrt((1.0 + ecc) / (1.0 - ecc));
    g_aext = aext;
    g_steps = 0;
    g_stalled = 0;
    g_step_lim = 50000;

    struct reb_simulation* r = reb_simulation_create();
    reb_simulation_set_integrator(r, "ias15");
    struct reb_integrator_ias15_state* st = r->integrator.state;
    st->adaptive_mode = mode;
    st->epsilon = fixed_dt ? 0.0 : 1e-9;
    st->min_dt = 1e-13;
    struct reb_particle p0 = {0}; p0.m = 0.5; p0.x = -0.5 * r0; p0.vy = -0.5 * v0;
    struct reb_particle p1 = {0}; p1.m = 0.5; p1.x =  0.5 * r0; p1.vy =  0.5 * v0;
    reb_simulation_add(r, p0);
    reb_simulation_add(r, p1);
    r->additional_forces = af_const_x;
    r->heartbeat = hb_cap;
    r->dt = fixed_dt ? (P / 200.0) : (0.05 * pow(1.0 - ecc, 1.5));

    reb_simulation_integrate(r, T);
    int stalled = g_stalled || (r->t < T * (1.0 - 1e-10));
    double dx = (r->particles[1].x - r->particles[0].x) - r0;
    double dy = (r->particles[1].y - r->particles[0].y);
    double dz = (r->particles[1].z - r->particles[0].z);
    double rel_err = sqrt(dx*dx + dy*dy + dz*dz) / r0;
    double mean_dt = (r->steps_done > 0) ? (r->t / (double)r->steps_done) : 0.0;
    fprintf(f, "%.1f,%s,%.6g,%.6e,%.6e,%llu,%d\n",
            ecc, mname, aext, rel_err, mean_dt, (unsigned long long)r->steps_done, stalled);
    reb_simulation_free(r);
}

int main(void) {
    FILE* f = fopen("aext_sweep_pr2.csv", "w");
    fprintf(f, "# commit=%s\n", REB_GITHASH);
    fprintf(f, "ecc,mode,a_ext,rel_pos_err,mean_dt_rad,steps,stalled\n");

    const double eccs[2] = {0.0, 0.7};
    const int modes[3] = {REB_IAS15_ADAPTIVEMODE_GLOBAL, REB_IAS15_ADAPTIVEMODE_PRS23, REB_IAS15_ADAPTIVEMODE_PAIRWISE};
    const char* mnames[3] = {"GLOBAL", "PRS23", "PAIRWISE"};

    for (int ei = 0; ei < 2; ei++) {
        double ecc = eccs[ei];
        for (int mi = 0; mi < 3; mi++) {
            run_one(f, ecc, mnames[mi], modes[mi], 0, 0.0);
            for (int k = 0; k <= 40; k++) {
                double aext = pow(10.0, -2.0 + 10.0 * k / 40.0);
                run_one(f, ecc, mnames[mi], modes[mi], 0, aext);
            }
            printf("aext_sweep done: e=%.1f %s\n", ecc, mnames[mi]);
        }
        run_one(f, ecc, "FIXED_DT_INV_PC", REB_IAS15_ADAPTIVEMODE_PRS23, 1, 0.0);
        for (int k = 0; k <= 50; k++) {
            double aext = pow(10.0, -2.0 + 10.0 * k / 50.0);
            run_one(f, ecc, "FIXED_DT_INV_PC", REB_IAS15_ADAPTIVEMODE_PRS23, 1, aext);
        }
        printf("aext_sweep done: e=%.1f FIXED_DT_INV_PC\n", ecc);
    }
    fclose(f);
    return 0;
}
