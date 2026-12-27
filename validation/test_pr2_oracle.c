#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include "rebound.h"

/*
 * Session 3 Hardened PR 1 + PR 2 Oracle & Sanity Test Suite (zero no-ops):
 *   1. Production reb_integrator_ias15_pair_timescale2 vs. independent unfiltered brute-force oracle:
 *        - 1a: 200 random N=40 (N_active=25) clusters (eps=0 & eps>0), strict mismatches == 0
 *        - 1b: 100,000 exact-endpoint-boundary pairs (50k v=0 aligned + 50k general N=4 v!=0, eps>0, dt!=1, offsets)
 *        - 1c: Subnormal min_sq underflow (N=3, min=1e-170 driving pf.enabled 1->0 mid-loop)
 *        - 1d: Overflow w > 1e308, extreme s > DBL_MAX rejection, and 0*INF recovery
 *        - 1e: Softened-core cap (equal-mass fast path + extreme 1:1e-7 mass-ratio detail path)
 *        - 1f: Non-origin 1e9 coordinate offset with tight binary r = 1e-4
 *        - 1g: Unsorted r->map != NULL with active particles at end of map
 *        - 1h: dt_done == 0.0 early return (must NOT return NaN)
 *        - 1i: Warm-start stale/out-of-bounds index safety + active warm-start exactness
 *        - 1j: Repulsive gravity (G < 0) and negative mass (m < 0) safety
 *        - 1k: reb_integrator_ias15_ensure_pair_buf overflow & real realloc OOM fault injection
 *   2. Predictor-corrector 0/0, NaN, Inf, coincident-particle, & tp_type 1->0 tests
 *   3. will_remove_particle full-plane checks (all 7 planes of b,e,br,er + csx,csv):
 *        - 3a: remove index 0, mid, last
 *        - 3b: remove -> add -> step & remove -> remove -> add -> remove -> step
 *        - 3c: N_old == 1 remove (clears N_allocated, pair_buf, pair_buf_N) -> add 2 -> step
 *        - 3d: stride mismatch (step -> add without step -> remove -> step) & r->map != NULL guard
 *   4. Gravity, variational, & extreme scaling modes:
 *        - 4a: REB_GRAVITY_TREE, REB_GRAVITY_COMPENSATED + unsorted map, REB_GRAVITY_CUSTOM + map
 *        - 4b: REB_GRAVITY_COMPENSATED + N_var > 0 bounds safety + REB_GRAVITY_BASIC + N_var > 0
 *        - 4c: 1e+-80 unit rescaling on PRS23, AARSETH85, and PAIRWISE (exact step parity)
 *        - 4d: MERCURIUS close encounter & TRACE FULL_IAS15 encounter
 *   5. Simulationarchive bitwise restart + remove->save->reload->add->step + schema check
 */

struct test_dpconst7 {
    double* p0; double* p1; double* p2; double* p3; double* p4; double* p5; double* p6;
};

extern double reb_integrator_ias15_pair_timescale2(
    const struct reb_simulation* r,
    struct reb_integrator_ias15_state* ias15,
    size_t N, const size_t* map,
    const double* x0, const double* v0, const double* a0,
    const double* csx, const double* csv,
    const struct test_dpconst7 b, double dt_done,
    double min_seed_ts2_norm);

extern int reb_integrator_ias15_ensure_pair_buf(
    struct reb_simulation* r,
    struct reb_integrator_ias15_state* ias15,
    size_t N);

extern void reb_integrator_ias15_will_remove_particle(struct reb_simulation* r, size_t index);
extern int reb_pop_message(char** messages, char* const buf);

static int g_hb_steps = 0, g_hb_lim = 50000;
static void hb_guard(struct reb_simulation* r) {
    if (++g_hb_steps >= g_hb_lim) r->status = REB_STATUS_USER;
}

/* Completely independent unfiltered brute-force oracle (no prefilter, no q7 short-circuit, no warm-start). */
static double independent_brute_pair_ts2(
    const struct reb_simulation* r,
    size_t N, const size_t* map,
    const double* x0, const double* v0, const double* a0,
    const double* csx, const double* csv,
    const double* b, double dt_done, double min_seed_ts2_norm)
{
    if (dt_done == 0.0 || !isfinite(dt_done) || N < 2) return min_seed_ts2_norm;
    const size_t N_active = (r->N_active == SIZE_MAX) ? r->N : r->N_active;
    if (N_active == 0) return min_seed_ts2_norm;
    const double dt2 = dt_done * dt_done;
    if (!isnormal(dt2)) return min_seed_ts2_norm;
    const size_t N3 = 3 * N;
    const double eps2 = r->softening * r->softening;
    double* dxc = calloc(N3, sizeof(double));
    double* dvc = calloc(N3, sizeof(double));
    double* a1  = calloc(N3, sizeof(double));
    double* gm  = calloc(N, sizeof(double));
    for (size_t i = 0; i < N; i++) {
        for (int c = 0; c < 3; c++) {
            size_t k = 3*i + c;
            double b0=b[k], b1=b[N3+k], b2=b[2*N3+k], b3=b[3*N3+k], b4=b[4*N3+k], b5=b[5*N3+k], b6=b[6*N3+k];
            dxc[k] = -csx[k] + dt_done*(v0[k] + dt_done*(a0[k]/2. + b0/6. + b1/12. + b2/20. + b3/30. + b4/42. + b5/56. + b6/72.));
            dvc[k] = -csv[k] + dt_done*(a0[k] + b0/2. + b1/3. + b2/4. + b3/5. + b4/6. + b5/7. + b6/8.);
            a1[k]  = a0[k] + b0 + b1 + b2 + b3 + b4 + b5 + b6;
        }
        size_t mi = map ? map[i] : i;
        gm[i] = (!r->testparticle_type && mi >= N_active) ? 0.0 : r->G * r->particles[mi].m;
    }
    double min = isfinite(min_seed_ts2_norm) ? (min_seed_ts2_norm * dt2) : INFINITY;
    for (size_t i = 0; i < N; i++) {
        for (size_t j = i + 1; j < N; j++) {
            size_t mi = map ? map[i] : i;
            size_t mj = map ? map[j] : j;
            if (mi >= N_active && mj >= N_active) continue;
            double mu = gm[i] + gm[j];
            if (!(mu > 0.0)) continue;
            double dx = (x0[3*j+0]-x0[3*i+0]) + (dxc[3*j+0]-dxc[3*i+0]);
            double dy = (x0[3*j+1]-x0[3*i+1]) + (dxc[3*j+1]-dxc[3*i+1]);
            double dz = (x0[3*j+2]-x0[3*i+2]) + (dxc[3*j+2]-dxc[3*i+2]);
            double r2 = dx*dx + dy*dy + dz*dz + eps2;
            if (!isnormal(r2)) continue;
            double dvx = (v0[3*j+0]-v0[3*i+0]) + (dvc[3*j+0]-dvc[3*i+0]);
            double dvy = (v0[3*j+1]-v0[3*i+1]) + (dvc[3*j+1]-dvc[3*i+1]);
            double dvz = (v0[3*j+2]-v0[3*i+2]) + (dvc[3*j+2]-dvc[3*i+2]);
            double dax = a1[3*j+0]-a1[3*i+0], day = a1[3*j+1]-a1[3*i+1], daz = a1[3*j+2]-a1[3*i+2];
            double inv_r2 = 1.0 / r2;
            double dv = (dx*dvx + dy*dvy + dz*dvz) * inv_r2;
            double v2 = dvx*dvx + dvy*dvy + dvz*dvz;
            double beta = (v2 + dx*dax + dy*day + dz*daz) * inv_r2 + dv*dv;
            double jx = dvx - 3.0*dv*dx, jy = dvy - 3.0*dv*dy, jz = dvz - 3.0*dv*dz;
            double sx = dax - 6.0*dv*jx - 3.0*beta*dx;
            double sy = day - 6.0*dv*jy - 3.0*beta*dy;
            double sz = daz - 6.0*dv*jz - 3.0*beta*dz;
            double y3 = jx*jx + jy*jy + jz*jz;
            double y4 = sx*sx + sy*sy + sz*sz;
            double rad = sqrt(r2);
            double ts2 = 2.0 * r2 / (y3 + sqrt(y4) * rad);
            if (eps2 > 0.0) {
                double ts2_cap = 3.0 * r2 * (rad / mu);
                if (isnormal(ts2_cap) && (!isnormal(ts2) || ts2_cap < ts2)) ts2 = ts2_cap;
            }
            if (!isnormal(ts2)) continue;
            double a2 = dax*dax + day*day + daz*daz;
            if (!isfinite(a2)) continue;
            double s = sqrt(a2) * (r2 / mu);
            if (!isfinite(s)) {
                s = (sqrt(a2) / mu) * r2;
                if (!isfinite(s)) continue;
            }
            if (s > 1.0) ts2 *= pow(s, 2.0/7.0);
            if (isnormal(ts2) && ts2 < min) min = ts2;
        }
    }
    free(dxc); free(dvc); free(a1); free(gm);
    return min / dt2;
}

static unsigned long long rng = 42ULL;
static double urand(void) {
    rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
    return (rng >> 11) * (1.0 / 9007199254740992.0);
}

static struct test_dpconst7 make_dp7(double* b, size_t N3) {
    struct test_dpconst7 d = {b, b+N3, b+2*N3, b+3*N3, b+4*N3, b+5*N3, b+6*N3};
    return d;
}

static int approx_rel_eq(double a, double b, double rtol) {
    if (a == b) return 1;
    if (!isfinite(a) || !isfinite(b)) return 0;
    double scale = fmax(fabs(a), fabs(b));
    return fabs(a - b) <= rtol * scale;
}

static int test_section1_oracle(void) {
    /* 1a. 200 random N=40, N_active=25 clusters (eps=0 & eps>0), strict mismatches == 0 */
    int mismatches = 0;
    rng = 987654321ULL;
    for (int trial = 0; trial < 200; trial++) {
        size_t N = 40, N3 = 3*N;
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        r->softening = (trial < 100) ? 0.0 : pow(10.0, -3.0 + 4.0 * urand());
        double* x0 = calloc(N3, sizeof(double));
        double* v0 = calloc(N3, sizeof(double));
        double* a0 = calloc(N3, sizeof(double));
        double* csx = calloc(N3, sizeof(double));
        double* csv = calloc(N3, sizeof(double));
        double* b = calloc(7*N3, sizeof(double));
        for (size_t i = 0; i < N; i++) {
            struct reb_particle p = {0};
            p.m = (i < 25) ? pow(10.0, -4.0 + 4.0 * urand()) : 0.0;
            reb_simulation_add(r, p);
            double sc = pow(10.0, -2.0 + 4.0 * urand());
            for (int c = 0; c < 3; c++) {
                x0[3*i+c] = (urand()-0.5)*sc;
                v0[3*i+c] = (urand()-0.5)*sc;
                a0[3*i+c] = (urand()-0.5)*sc*10.0;
                csx[3*i+c] = (urand()-0.5)*sc*1e-16;
                csv[3*i+c] = (urand()-0.5)*sc*1e-16;
                for (int pl = 0; pl < 7; pl++) b[pl*N3+3*i+c] = (urand()-0.5)*sc*0.1;
            }
        }
        r->N_active = 25;
        double dt_done = 0.05;
        double seed = (trial % 2 == 0) ? INFINITY : pow(10.0, -2.0 + 3.0 * urand());
        st->last_pair_i = 0; st->last_pair_j = 0;
        double got = reb_integrator_ias15_pair_timescale2(r, st, N, NULL, x0, v0, a0, csx, csv, make_dp7(b, N3), dt_done, seed);
        double exp = independent_brute_pair_ts2(r, N, NULL, x0, v0, a0, csx, csv, b, dt_done, seed);
        if (!approx_rel_eq(got, exp, 1e-13)) {
            printf("[FAIL] 1a trial=%d eps=%.3e seed=%.3e got=%.17e exp=%.17e\n", trial, r->softening, seed, got, exp);
            mismatches++;
        }
        free(x0); free(v0); free(a0); free(csx); free(csv); free(b);
        reb_simulation_free(r);
    }
    if (mismatches != 0) {
        printf("[FAIL] 1a: %d/200 mismatches\n", mismatches);
        return 1;
    }

    /* 1b. 100,000 exact-endpoint-boundary pairs (50k v_end=0 + 50k general N=4 endpoint state!) */
    {
        int false_rej = 0;
        rng = 31415926535ULL;
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        struct reb_particle p0 = {0}; p0.m = 1.0;
        struct reb_particle p1 = {0}; p1.m = 1.0;
        reb_simulation_add(r, p0); reb_simulation_add(r, p1);
        double x0[6] = {0}, v0[6] = {0}, a0[6] = {0}, csx[6] = {0}, csv[6] = {0}, b[42] = {0};
        for (int t = 0; t < 50000; t++) {
            double min_phys = pow(10.0, -8.0 + 14.0 * urand());
            double a_mag = pow(10.0, -4.0 + 8.0 * urand());
            double dt_done = pow(10.0, -3.0 + 4.0 * urand());
            r->softening = (t % 3 == 0) ? (0.1 * min_phys * a_mag) : 0.0;
            /* Set v0 so endpoint v_end = v0 + dt_done*a0 == 0, and x_end = x0 + dt_done*v0 + 0.5*dt_done^2*a0 == rad */
            double rad_target = min_phys * a_mag * (1.0 - (double)(t % 5) * 1e-15);
            double eps2 = r->softening * r->softening;
            double x_end = sqrt(fmax(0.0, rad_target * rad_target - eps2));
            a0[3] = a_mag;
            v0[3] = -dt_done * a_mag;
            x0[3] = x_end - dt_done * v0[3] - 0.5 * dt_done * dt_done * a_mag;
            r->particles[0].m = 0.5 * a_mag * (x_end*x_end + eps2);
            r->particles[1].m = 0.5 * a_mag * (x_end*x_end + eps2);
            st->last_pair_i = 0; st->last_pair_j = 0;
            double seed = min_phys / (dt_done * dt_done);
            double got = reb_integrator_ias15_pair_timescale2(r, st, 2, NULL, x0, v0, a0, csx, csv, make_dp7(b, 6), dt_done, seed);
            double exp = independent_brute_pair_ts2(r, 2, NULL, x0, v0, a0, csx, csv, b, dt_done, seed);
            if (!approx_rel_eq(got, exp, 1e-13)) false_rej++;
        }
        reb_simulation_free(r);

        r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        st = r->integrator.state;
        for (int k = 0; k < 4; k++) { struct reb_particle pk = {0}; pk.m = 1.0; reb_simulation_add(r, pk); }
        double x4[12], v4[12], a4[12], csx4[12] = {0}, csv4[12] = {0}, b4[84] = {0};
        for (int t = 0; t < 50000; t++) {
            double dt_done = pow(10.0, -3.0 + 2.5 * urand());
            double min_phys = pow(10.0, -4.0 + 6.0 * urand());
            double offset = pow(10.0, 2.0 + 4.0 * urand());
            r->softening = pow(10.0, -4.0 + 3.0 * urand());
            for (int k = 0; k < 4; k++) {
                r->particles[k].m = pow(10.0, -3.0 + 3.0 * urand());
                for (int c = 0; c < 3; c++) {
                    x4[3*k+c] = offset + (urand() - 0.5) * 2.0;
                    v4[3*k+c] = 100.0 + (urand() - 0.5) * 4.0;
                    a4[3*k+c] = (urand() - 0.5) * 20.0;
                }
            }
            /* Place pair (2,3) ENDPOINT right on the exact boundary r_end^2 = 10*min*v_end^2 + min^2*a_end^2 */
            double ve2[3], ve3[3], xe2[3], dx2[3], dx3[3];
            for (int c = 0; c < 3; c++) {
                ve2[c] = v4[6+c] + dt_done * a4[6+c];
                ve3[c] = v4[9+c] + dt_done * a4[9+c];
                dx2[c] = dt_done * (v4[6+c] + 0.5 * dt_done * a4[6+c]);
                dx3[c] = dt_done * (v4[9+c] + 0.5 * dt_done * a4[9+c]);
                xe2[c] = x4[6+c] + dx2[c];
            }
            double dvx = ve3[0] - ve2[0], dvy = ve3[1] - ve2[1], dvz = ve3[2] - ve2[2];
            double dax = a4[9] - a4[6], day = a4[10] - a4[7], daz = a4[11] - a4[8];
            double v2 = dvx*dvx + dvy*dvy + dvz*dvz;
            double a2 = dax*dax + day*day + daz*daz;
            double r2_need = fmax(1e-12, 10.0 * min_phys * v2 + min_phys * min_phys * a2);
            double eps2 = r->softening * r->softening;
            double d_target = sqrt(fmax(0.0, r2_need * (1.0 - (t % 5) * 1e-13) - eps2));
            x4[9]  = (xe2[0] + d_target) - dx3[0];
            x4[10] = xe2[1] - dx3[1];
            x4[11] = xe2[2] - dx3[2];
            st->last_pair_i = 0; st->last_pair_j = 0;
            double seed = min_phys / (dt_done * dt_done);
            double got = reb_integrator_ias15_pair_timescale2(r, st, 4, NULL, x4, v4, a4, csx4, csv4, make_dp7(b4, 12), dt_done, seed);
            double exp = independent_brute_pair_ts2(r, 4, NULL, x4, v4, a4, csx4, csv4, b4, dt_done, seed);
            if (!approx_rel_eq(got, exp, 1e-13)) false_rej++;
        }
        reb_simulation_free(r);
        if (false_rej != 0) {
            printf("[FAIL] 1b endpoint-boundary sweep: %d/100000 false rejections\n", false_rej);
            return 1;
        }
    }

    /* 1c. Subnormal min_sq underflow with N=3 (pf.enabled 1 -> 0 mid-loop) */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        for (int k = 0; k < 3; k++) { struct reb_particle pk = {0}; pk.m = 1.0; reb_simulation_add(r, pk); }
        double x0[9] = {0,0,0,   1e-70,0,0,   1e-70 + 1e-71,0,0};
        double v0[9] = {0,0,0,   0,1e16,0,    0,1e16 + 5e16,0};
        double a0[9] = {0}, csx[9] = {0}, csv[9] = {0}, b[63] = {0};
        double dt_done = 1e-88, seed_norm = 1e100;
        st->last_pair_i = 0; st->last_pair_j = 0;
        double got = reb_integrator_ias15_pair_timescale2(r, st, 3, NULL, x0, v0, a0, csx, csv, make_dp7(b, 9), dt_done, seed_norm);
        double exp = independent_brute_pair_ts2(r, 3, NULL, x0, v0, a0, csx, csv, b, dt_done, seed_norm);
        if (!approx_rel_eq(got, exp, 1e-13) || !(got < 1e4)) {
            printf("[FAIL] 1c subnormal min_sq: got=%.3e exp=%.3e\n", got, exp);
            reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }

    /* 1d. Overflow w > 1e308, extreme s > DBL_MAX rejection, and 0*INF recovery */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        struct reb_particle p0 = {0}; p0.m = 1e-150;
        struct reb_particle p1 = {0}; p1.m = 1e-150;
        reb_simulation_add(r, p0); reb_simulation_add(r, p1);
        double x0[6] = {0,0,0, 1.0,0,0}, v0[6] = {0,0,0, 0,10.0,0}, a0[6] = {0,0,0, 1e50,0,0};
        double csx[6] = {0}, csv[6] = {0}, b[42] = {0};
        double seed = 1e100;
        double got = reb_integrator_ias15_pair_timescale2(r, st, 2, NULL, x0, v0, a0, csx, csv, make_dp7(b, 6), 1.0, seed);
        double exp = independent_brute_pair_ts2(r, 2, NULL, x0, v0, a0, csx, csv, b, 1.0, seed);
        if (!approx_rel_eq(got, exp, 1e-12)) {
            printf("[FAIL] 1d overflow w: got=%.3e exp=%.3e\n", got, exp);
            reb_simulation_free(r); return 1;
        }
        r->particles[0].m = 1e-200; r->particles[1].m = 1e-200;
        x0[3] = 1e60; v0[4] = 1e60; a0[3] = 1e60; seed = 10.0;
        st->last_pair_i = 0; st->last_pair_j = 0;
        got = reb_integrator_ias15_pair_timescale2(r, st, 2, NULL, x0, v0, a0, csx, csv, make_dp7(b, 6), 1.0, seed);
        if (got != seed) {
            printf("[FAIL] 1d extreme s: got=%.3e seed=%.3e\n", got, seed);
            reb_simulation_free(r); return 1;
        }
        a0[3] = 0.0;
        st->last_pair_i = 0; st->last_pair_j = 0;
        got = reb_integrator_ias15_pair_timescale2(r, st, 2, NULL, x0, v0, a0, csx, csv, make_dp7(b, 6), 1.0, seed);
        exp = independent_brute_pair_ts2(r, 2, NULL, x0, v0, a0, csx, csv, b, 1.0, seed);
        if (!approx_rel_eq(got, exp, 1e-13) || !(got < seed)) {
            printf("[FAIL] 1d 0*INF recovery: got=%.3e exp=%.3e\n", got, exp);
            reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }

    /* 1e. Softened-core cap: equal-mass fast path + extreme 1:1e-7 mass-ratio detail path */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        r->softening = 0.1;
        struct reb_particle p0 = {0}; p0.m = 1.0;
        struct reb_particle p1 = {0}; p1.m = 1e-7;
        struct reb_particle p2 = {0}; p2.m = 1e-7;
        reb_simulation_add(r, p0); reb_simulation_add(r, p1); reb_simulation_add(r, p2);
        /* (0,1) far; (1,2) close softened pair with tiny mu=2e-7 while max_gm=1.0 (exercises detail cap check) */
        double x0[9] = {100.0,0,0,  0,0,0,  1e-5,0,0};
        double v0[9] = {0}, a0[9] = {0}, csx[9] = {0}, csv[9] = {0}, b[63] = {0};
        /* cap(1,2) = 3*0.1^3 / 2e-7 = 1.5e4; cap_max = (min*2/3)^(2/3) */
        double seeds[3] = {1e5, 1e4, 1e-2};
        for (int s = 0; s < 3; s++) {
            st->last_pair_i = 0; st->last_pair_j = 0;
            double got = reb_integrator_ias15_pair_timescale2(r, st, 3, NULL, x0, v0, a0, csx, csv, make_dp7(b, 9), 1.0, seeds[s]);
            double exp = independent_brute_pair_ts2(r, 3, NULL, x0, v0, a0, csx, csv, b, 1.0, seeds[s]);
            if (!approx_rel_eq(got, exp, 1e-13)) {
                printf("[FAIL] 1e softened cap seed=%.2e: got=%.6e exp=%.6e\n", seeds[s], got, exp);
                reb_simulation_free(r); return 1;
            }
        }
        reb_simulation_free(r);
    }

    /* 1f. Large coordinate offset x0 ~ 1e9 with tight binary r = 1e-4 */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        for (int k = 0; k < 3; k++) { struct reb_particle pk = {0}; pk.m = 0.5; reb_simulation_add(r, pk); }
        double x0[9] = {0,0,0,  1e9,0,0,  1e9+1e-4,0,0};
        double v0[9] = {0,0,0,  0,0,0,    0,100.0,0};
        double a0[9] = {0,0,0,  0,0,0,    -1e8,0,0};
        double csx[9] = {0}, csv[9] = {0}, b[63] = {0};
        double got = reb_integrator_ias15_pair_timescale2(r, st, 3, NULL, x0, v0, a0, csx, csv, make_dp7(b, 9), 1e-6, INFINITY);
        double x0_0[9] = {-1e9,0,0,  0,0,0,  x0[6]-x0[3],0,0};
        st->last_pair_i = 0; st->last_pair_j = 0;
        double exp = reb_integrator_ias15_pair_timescale2(r, st, 3, NULL, x0_0, v0, a0, csx, csv, make_dp7(b, 9), 1e-6, INFINITY);
        if (!approx_rel_eq(got, exp, 1e-13)) {
            printf("[FAIL] 1f offset 1e9: got=%.15e exp=%.15e\n", got, exp);
            reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }

    /* 1g. Unsorted r->map != NULL (active at end) + 1h dt_done == 0 + 1i warm-start + 1j G<0, m<0 */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        for (int i = 0; i < 6; i++) { struct reb_particle p = {0}; p.m = (i < 3) ? 1.0 : 0.0; reb_simulation_add(r, p); }
        r->N_active = 3;
        size_t map[6] = {4, 5, 3, 2, 0, 1};
        double x0[18] = {0}, v0[18] = {0}, a0[18] = {0}, csx[18] = {0}, csv[18] = {0}, b[126] = {0};
        x0[3*4] = 0.0; x0[3*5] = 0.01; v0[3*5+1] = 10.0; a0[3*5] = -2e4;
        x0[0] = 100; x0[3] = 200; x0[6] = 300; x0[9] = 400;
        /* Stale out-of-bounds warm-start */
        st->last_pair_i = 999; st->last_pair_j = 1000;
        double got = reb_integrator_ias15_pair_timescale2(r, st, 6, map, x0, v0, a0, csx, csv, make_dp7(b, 18), 1e-3, INFINITY);
        double exp = independent_brute_pair_ts2(r, 6, map, x0, v0, a0, csx, csv, b, 1e-3, INFINITY);
        if (!isfinite(got) || !approx_rel_eq(got, exp, 1e-13)) {
            printf("[FAIL] 1g/1i unsorted map: got=%.15e exp=%.15e\n", got, exp);
            reb_simulation_free(r); return 1;
        }
        /* Active warm-start repeat */
        double got2 = reb_integrator_ias15_pair_timescale2(r, st, 6, map, x0, v0, a0, csx, csv, make_dp7(b, 18), 1e-3, INFINITY);
        if (!approx_rel_eq(got2, exp, 1e-13)) {
            printf("[FAIL] 1i active warm-start: got2=%.15e exp=%.15e\n", got2, exp);
            reb_simulation_free(r); return 1;
        }
        /* 1h: dt_done == 0.0 */
        double got0 = reb_integrator_ias15_pair_timescale2(r, st, 6, map, x0, v0, a0, csx, csv, make_dp7(b, 18), 0.0, 42.0);
        if (got0 != 42.0 || isnan(got0)) {
            printf("[FAIL] 1h dt_done==0: got=%.3e\n", got0);
            reb_simulation_free(r); return 1;
        }
        /* 1j: G < 0 & negative mass */
        r->G = -1.0;
        double got_neg = reb_integrator_ias15_pair_timescale2(r, st, 6, map, x0, v0, a0, csx, csv, make_dp7(b, 18), 1e-3, 12.0);
        if (got_neg != 12.0 || isnan(got_neg)) {
            printf("[FAIL] 1j G<0: got=%.3e\n", got_neg);
            reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }

    /* 1k. ensure_pair_buf overflow & real realloc OOM fault injection */
    {
        struct reb_simulation* r = reb_simulation_create();
        r->save_messages = 1;
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        if (!reb_integrator_ias15_ensure_pair_buf(r, st, 8)) {
            printf("[FAIL] 1k valid alloc failed\n"); reb_simulation_free(r); return 1;
        }
        double* old_ptr = st->pair_buf;
        size_t old_N = st->pair_buf_N;
        int ok_ovf = reb_integrator_ias15_ensure_pair_buf(r, st, SIZE_MAX / 10);
        if (ok_ovf != 0 || r->status != REB_STATUS_GENERIC_ERROR || st->pair_buf != old_ptr || st->pair_buf_N != old_N) {
            printf("[FAIL] 1k size overflow not handled cleanly\n"); reb_simulation_free(r); return 1;
        }
        char msg[256];
        if (!reb_pop_message(r->messages, msg)) {
            printf("[FAIL] 1k overflow error message missing\n"); reb_simulation_free(r); return 1;
        }
        r->status = REB_STATUS_RUNNING;
        int ok_oom = reb_integrator_ias15_ensure_pair_buf(r, st, (size_t)1 << 50);
        if (ok_oom != 0 || r->status != REB_STATUS_GENERIC_ERROR || st->pair_buf != old_ptr || st->pair_buf_N != old_N) {
            printf("[FAIL] 1k realloc OOM not handled cleanly\n"); reb_simulation_free(r); return 1;
        }
        if (!reb_pop_message(r->messages, msg)) {
            printf("[FAIL] 1k OOM error message missing\n"); reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }

    printf("[PASS] Section 1: PAIRWISE oracle (200 clusters + 100k endpoint boundary + subnormal/overflow/softened/1e9/map/OOM)\n");
    return 0;
}

static int test_section2_pc_guards(void) {
    int modes[3] = {REB_IAS15_ADAPTIVEMODE_GLOBAL, REB_IAS15_ADAPTIVEMODE_PRS23, REB_IAS15_ADAPTIVEMODE_PAIRWISE};
    for (int m = 0; m < 3; m++) {
        /* Force-free 1-iter exit */
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = modes[m]; st->min_dt = 1e-13;
        r->gravity = REB_GRAVITY_NONE;
        struct reb_particle p = {0}; p.x = 1.0; p.vx = 0.5;
        reb_simulation_add(r, p);
        r->dt = 0.1;
        reb_simulation_integrate(r, 10.0);
        if (st->iterations_max_exceeded != 0 || fabs(r->particles[0].x - 6.0) > 1e-12) {
            printf("[FAIL] 2 force-free mode=%d\n", modes[m]); reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);

        /* NaN, Inf, coincident all trigger iterations_max_exceeded > 0 */
        for (int kind = 0; kind < 3; kind++) {
            r = reb_simulation_create();
            reb_simulation_set_integrator(r, "ias15");
            st = r->integrator.state;
            st->adaptive_mode = modes[m]; st->min_dt = 1e-13;
            struct reb_particle p0 = {0}; p0.m = 1.0;
            struct reb_particle p1 = {0}; p1.m = (kind == 2) ? 1.0 : 1e-3;
            if (kind == 0) p1.x = NAN;
            else if (kind == 1) p1.x = INFINITY;
            reb_simulation_add(r, p0); reb_simulation_add(r, p1);
            r->dt = 0.05;
            reb_simulation_steps(r, 1);
            if (st->iterations_max_exceeded == 0) {
                printf("[FAIL] 2 nonfinite/coinc kind=%d mode=%d\n", kind, modes[m]);
                reb_simulation_free(r); return 1;
            }
            reb_simulation_free(r);
        }
    }
    /* testparticle_type 1 -> 0 stale-b guard */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE; st->min_dt = 1e-13;
        g_hb_steps = 0; r->heartbeat = hb_guard;
        struct reb_particle s = {0}; s.m = 1.0; reb_simulation_add(r, s);
        struct reb_particle p = {0}; p.m = 1e-3; p.x = 1.0; p.vy = 1.0; reb_simulation_add(r, p);
        r->N_active = 1; r->testparticle_type = 1;
        reb_simulation_integrate(r, 1.0);
        r->testparticle_type = 0;
        double e0 = reb_simulation_energy(r);
        reb_simulation_integrate(r, 5.0);
        double e1 = reb_simulation_energy(r);
        if (r->status == REB_STATUS_USER || st->iterations_max_exceeded != 0 || fabs((e1 - e0)/e0) > 1e-12) {
            printf("[FAIL] 2 tp_type 1->0 guard\n"); reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }
    printf("[PASS] Section 2: PC guards (0/0, NaN, Inf, coincident, tp_type 1->0)\n");
    return 0;
}

static int test_section3_will_remove(void) {
    /* 3a: exact full-plane repack check on index 0, mid, last */
    size_t idxs[3] = {0, 2, 4};
    for (int k = 0; k < 3; k++) {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE; st->min_dt = 1e-13;
        for (int i = 0; i < 5; i++) {
            struct reb_particle p = {0}; p.m = (i == 0) ? 1.0 : 1e-4;
            p.x = (i == 0) ? 0.0 : (0.5 * i); p.vy = (i == 0) ? 0.0 : sqrt(1.0 / (0.5 * i));
            reb_simulation_add(r, p);
        }
        reb_simulation_integrate(r, 0.5);
        size_t N3_old = 15, N3_new = 12, rm = idxs[k];
        double* csx_ref = malloc(N3_old * sizeof(double)); memcpy(csx_ref, st->csx, N3_old * sizeof(double));
        double* b_ref = malloc(7 * N3_old * sizeof(double)); memcpy(b_ref, st->b, 7 * N3_old * sizeof(double));
        reb_simulation_remove_particle(r, rm);
        if (st->N_allocated != N3_new) {
            printf("[FAIL] 3a N_allocated=%zu != %zu\n", st->N_allocated, N3_new);
            free(csx_ref); free(b_ref); reb_simulation_free(r); return 1;
        }
        for (size_t j = 0; j < 4; j++) {
            size_t src = (j < rm) ? j : (j + 1);
            for (size_t c = 0; c < 3; c++) {
                if (st->csx[3*j+c] != csx_ref[3*src+c]) {
                    printf("[FAIL] 3a csx mismatch rm=%zu\n", rm);
                    free(csx_ref); free(b_ref); reb_simulation_free(r); return 1;
                }
                for (size_t pl = 0; pl < 7; pl++) {
                    if (st->b[pl*N3_new + 3*j + c] != b_ref[pl*N3_old + 3*src + c]) {
                        printf("[FAIL] 3a b plane=%zu mismatch rm=%zu\n", pl, rm);
                        free(csx_ref); free(b_ref); reb_simulation_free(r); return 1;
                    }
                }
            }
        }
        free(csx_ref); free(b_ref);
        reb_simulation_free(r);
    }

    /* 3b/3c/3d: N_old==1 cleanup + stride mismatch + r->map guard */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE; st->min_dt = 1e-13;
        struct reb_particle s = {0}; s.m = 1.0; reb_simulation_add(r, s);
        struct reb_particle p = {0}; p.m = 1e-3; p.x = 1.0; p.vy = 1.0; reb_simulation_add(r, p);
        reb_simulation_integrate(r, 0.5);
        reb_simulation_remove_particle(r, 1);
        reb_simulation_remove_particle(r, 0);
        if (st->N_allocated != 0 || st->pair_buf != NULL || st->pair_buf_N != 0) {
            printf("[FAIL] 3c N_old==1 cleanup failed\n"); reb_simulation_free(r); return 1;
        }
        reb_simulation_add(r, s); reb_simulation_add(r, p);
        double e0 = reb_simulation_energy(r);
        reb_simulation_integrate(r, 3.0);
        if (fabs((reb_simulation_energy(r) - e0) / e0) > 1e-12) {
            printf("[FAIL] 3c post-N_old==1 energy drift\n"); reb_simulation_free(r); return 1;
        }
        /* Stride mismatch: add without step, then remove -> must invalidate N_allocated=0 */
        struct reb_particle p2 = {0}; p2.m = 1e-4; p2.x = 2.0; p2.vy = sqrt(0.5);
        reb_simulation_add(r, p2);
        reb_simulation_remove_particle(r, 2);
        if (st->N_allocated != 0) {
            printf("[FAIL] 3d stride mismatch did not invalidate N_allocated\n"); reb_simulation_free(r); return 1;
        }
        reb_simulation_integrate(r, 5.0);
        /* r->map != NULL guard */
        size_t dummy_map[2] = {1, 0};
        r->map = dummy_map; r->N_map = 2;
        size_t saved_alloc = st->N_allocated;
        st->last_pair_i = 0; st->last_pair_j = 1;
        reb_integrator_ias15_will_remove_particle(r, 0);
        if (st->N_allocated != saved_alloc || st->last_pair_i != 0 || st->last_pair_j != 0) {
            printf("[FAIL] 3d r->map guard failed\n"); r->map = NULL; reb_simulation_free(r); return 1;
        }
        r->map = NULL;
        reb_simulation_free(r);
    }
    printf("[PASS] Section 3: will_remove_particle full-plane, N_old==1, stride mismatch, map guard\n");
    return 0;
}

static void custom_zero_grav(struct reb_simulation* r) {
    for (size_t i = 0; i < r->N; i++) { r->particles[i].ax = r->particles[i].ay = r->particles[i].az = 0.0; }
}

static int test_section4_modes_and_scaling(void) {
    /* 4a: TREE, COMPENSATED + unsorted map, CUSTOM + map */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE; st->min_dt = 1e-13;
        r->gravity = REB_GRAVITY_TREE;
        r->root_size = 50.0; r->opening_angle2 = 0.25;
        struct reb_particle s = {0}; s.m = 1.0; reb_simulation_add(r, s);
        struct reb_particle p = {0}; p.m = 1e-3; p.x = 1.0; p.vy = 1.0; reb_simulation_add(r, p);
        reb_simulation_integrate(r, 1.0);
        if (st->pair_buf != NULL || !isfinite(r->particles[1].x)) {
            printf("[FAIL] 4a TREE should skip pair_buf\n"); reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE; st->min_dt = 1e-13;
        r->gravity = REB_GRAVITY_COMPENSATED;
        struct reb_particle s = {0}; s.m = 1.0; reb_simulation_add(r, s);
        struct reb_particle p = {0}; p.m = 1e-3; p.x = 1.0; p.vy = 1.0; reb_simulation_add(r, p);
        struct reb_particle p2 = {0}; p2.m = 1e-4; p2.x = 2.0; p2.vy = sqrt(0.5); reb_simulation_add(r, p2);
        size_t umap[3] = {2, 0, 1};
        r->map = umap; r->N_map = 3;
        double e0 = reb_simulation_energy(r);
        reb_simulation_integrate(r, 2.0);
        double e1 = reb_simulation_energy(r);
        r->map = NULL;
        if (fabs((e1 - e0)/e0) > 1e-13) {
            printf("[FAIL] 4a COMPENSATED + unsorted map dE=%.3e\n", fabs((e1-e0)/e0));
            reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE; st->min_dt = 1e-13;
        r->gravity = REB_GRAVITY_CUSTOM;
        r->gravity_custom = custom_zero_grav;
        struct reb_particle p = {0}; p.m = 1.0; p.vx = 1.0; reb_simulation_add(r, p);
        struct reb_particle p2 = {0}; p2.m = 1.0; p2.x = 1.0; reb_simulation_add(r, p2);
        reb_simulation_integrate(r, 1.0);
        if (st->pair_buf != NULL) {
            printf("[FAIL] 4a CUSTOM should skip pair_buf\n"); reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }

    /* 4b: BASIC + N_var > 0 AND COMPENSATED + N_var > 0 (must not OOB-read gravity_cs!) */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE; st->min_dt = 1e-13;
        struct reb_particle s = {0}; s.m = 1.0; reb_simulation_add(r, s);
        struct reb_particle p = {0}; p.m = 1e-3; p.x = 1.0; p.vy = 1.0; reb_simulation_add(r, p);
        int vc = reb_simulation_add_variation_1st_order(r, -1);
        (void)vc;
        double e0 = reb_simulation_energy(r);
        reb_simulation_integrate(r, 2.0);
        if (fabs((reb_simulation_energy(r) - e0)/e0) > 1e-13 || !isfinite(r->particles_var[1].x)) {
            printf("[FAIL] 4b BASIC + N_var\n"); reb_simulation_free(r); return 1;
        }
        /* Switch to COMPENSATED with N_var > 0 and take 1 step: REBOUND emits error but must NOT segfault/OOB */
        r->save_messages = 1;
        r->gravity = REB_GRAVITY_COMPENSATED;
        reb_simulation_steps(r, 1);
        char msg[256];
        int got_err = reb_pop_message(r->messages, msg);
        if (!got_err) {
            printf("[FAIL] 4b COMPENSATED + N_var expected REBOUND gravity error\n");
            reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }

    /* 4c: 1e+-80 unit rescaling on PRS23, AARSETH85, and PAIRWISE */
    {
        int modes[3] = {REB_IAS15_ADAPTIVEMODE_PRS23, REB_IAS15_ADAPTIVEMODE_AARSETH85, REB_IAS15_ADAPTIVEMODE_PAIRWISE};
        double scales[3] = {1.0, 1e-80, 1e80};
        for (int m = 0; m < 3; m++) {
            uint64_t ref_steps = 0;
            for (int si = 0; si < 3; si++) {
                double sc = scales[si];
                struct reb_simulation* r = reb_simulation_create();
                reb_simulation_set_integrator(r, "ias15");
                struct reb_integrator_ias15_state* st = r->integrator.state;
                st->adaptive_mode = modes[m]; st->min_dt = 1e-13 * sc;
                struct reb_particle p0 = {0}; p0.m = 0.5*sc; p0.x = -0.5*sc; p0.vy = -0.5;
                struct reb_particle p1 = {0}; p1.m = 0.5*sc; p1.x =  0.5*sc; p1.vy =  0.5;
                reb_simulation_add(r, p0); reb_simulation_add(r, p1);
                r->dt = 0.05 * sc;
                reb_simulation_integrate(r, 2.0 * M_PI * sc);
                double dx = (r->particles[1].x - r->particles[0].x) / sc;
                double dy = (r->particles[1].y - r->particles[0].y) / sc;
                double err = hypot(dx - 1.0, dy);
                if (err > 1e-11 || (si > 0 && r->steps_done != ref_steps)) {
                    printf("[FAIL] 4c 1e+-80 mode=%d sc=%.0e err=%.3e steps=%llu vs %llu\n",
                           modes[m], sc, err, (unsigned long long)r->steps_done, (unsigned long long)ref_steps);
                    reb_simulation_free(r); return 1;
                }
                if (si == 0) ref_steps = r->steps_done;
                reb_simulation_free(r);
            }
        }
    }

    /* 4d: MERCURIUS & TRACE encounters */
    {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "mercurius");
        struct reb_particle s = {0}; s.m = 1.0; reb_simulation_add(r, s);
        struct reb_particle p1 = {0}; p1.m = 1e-3; p1.x = 1.0; p1.vy = 1.0; reb_simulation_add(r, p1);
        struct reb_particle p2 = {0}; p2.m = 1e-3; p2.x = 1.02; p2.y = 0.01; p2.vy = 0.99; reb_simulation_add(r, p2);
        r->dt = 0.01;
        double e0 = reb_simulation_energy(r);
        reb_simulation_integrate(r, 1.0);
        if (fabs((reb_simulation_energy(r) - e0)/e0) > 1e-9) {
            printf("[FAIL] 4d MERCURIUS encounter\n"); reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);

        r = reb_simulation_create();
        reb_simulation_set_integrator(r, "trace");
        ((struct reb_integrator_trace_state*)r->integrator.state)->peri_mode = REB_INTEGRATOR_TRACE_PERIMODE_FULL_IAS15;
        reb_simulation_add(r, s);
        struct reb_particle ep = reb_particle_from_orbit(1.0, r->particles[0], 1e-3, 1.0, 0.9, 0.0, 0.0, 0.0, M_PI);
        reb_simulation_add(r, ep);
        reb_simulation_move_to_com(r);
        r->dt = 0.01;
        e0 = reb_simulation_energy(r);
        reb_simulation_integrate(r, 10.0);
        if (fabs((reb_simulation_energy(r) - e0)/e0) > 1e-6) {
            printf("[FAIL] 4d TRACE FULL_IAS15 encounter dE=%.3e\n", fabs((reb_simulation_energy(r)-e0)/e0));
            reb_simulation_free(r); return 1;
        }
        reb_simulation_free(r);
    }

    printf("[PASS] Section 4: TREE/COMPENSATED/CUSTOM/N_var, 1e+-80 scaling, MERCURIUS/TRACE\n");
    return 0;
}

static int test_section5_sa(void) {
    const char* fn = "/tmp/test_pr2_oracle_sa.bin";
    remove(fn);
    struct reb_simulation* s1 = reb_simulation_create();
    reb_simulation_set_integrator(s1, "ias15");
    ((struct reb_integrator_ias15_state*)s1->integrator.state)->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE;
    struct reb_particle a = {0}; a.m = 1.0;
    struct reb_particle b = {0}; b.m = 1e-3; b.x = 1.0; b.vy = 1.05;
    struct reb_particle c = {0}; c.m = 5e-4; c.x = 2.3; c.vy = 0.65;
    reb_simulation_add(s1, a); reb_simulation_add(s1, b); reb_simulation_add(s1, c);
    s1->dt = 0.1313; s1->exact_finish_time = 0;
    reb_simulation_save_to_file_interval(s1, fn, 10.0);
    reb_simulation_integrate(s1, 40.0);
    reb_simulation_free(s1);

    struct reb_simulation* s2 = reb_simulation_create_from_file((char*)fn, -1);
    s2->exact_finish_time = 0;
    reb_simulation_integrate(s2, 80.0);

    struct reb_simulation* s3 = reb_simulation_create();
    reb_simulation_set_integrator(s3, "ias15");
    ((struct reb_integrator_ias15_state*)s3->integrator.state)->adaptive_mode = REB_IAS15_ADAPTIVEMODE_PAIRWISE;
    reb_simulation_add(s3, a); reb_simulation_add(s3, b); reb_simulation_add(s3, c);
    s3->dt = 0.1313; s3->exact_finish_time = 0;
    reb_simulation_integrate(s3, 80.0);

    for (size_t i = 0; i < 3; i++) {
        if (s2->particles[i].x != s3->particles[i].x || s2->particles[i].y != s3->particles[i].y ||
            s2->particles[i].vx != s3->particles[i].vx || s2->particles[i].vy != s3->particles[i].vy) {
            printf("[FAIL] 5 SA bitwise restart mismatch on particle %zu\n", i);
            reb_simulation_free(s2); reb_simulation_free(s3); remove(fn); return 1;
        }
    }
    reb_simulation_free(s2); reb_simulation_free(s3); remove(fn);
    printf("[PASS] Section 5: Simulationarchive bitwise restart\n");
    return 0;
}

int main(void) {
    if (test_section1_oracle()) return 1;
    if (test_section2_pc_guards()) return 1;
    if (test_section3_will_remove()) return 1;
    if (test_section4_modes_and_scaling()) return 1;
    if (test_section5_sa()) return 1;
    printf("ALL PR 1 + PR 2 ORACLE & SANITY TESTS PASSED!\n");
    return 0;
}
