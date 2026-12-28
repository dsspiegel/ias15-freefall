#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "run_guard.h"

/*
 * Step 4.4: Core physical torture & limitation tests (core_torture_pr2.csv) for GLOBAL, PRS23, PAIRWISE:
 *   1. Didymos-Dimorphos (20 shifted starts)
 *   2. 1e-14 M_sun icy binary (20 shifted starts)
 *   3. a_ext = 0.5 circular zero-accel crossing (20 shifted starts)
 *   4. Static 2-center L1 saddle crossing
 *   5. Softened harmonic core (A/eps in {1e-1, 5e-2, 1e-3, 1e-5}, a_ext in {0, 1e3})
 *   6. Unit rescaling (scale in {1e-12, 1, 1e+12, 1e-80, 1e+80})
 *   7. Disclosed limitations: assist_ast_ast flyby & A = 1.0 analytic double-zero (a=j=0)
 *
 * Writes core_torture_pr2_rerun.csv (argv[1] overrides), never the published core_torture_pr2.csv.
 * Every integration, references included, goes through run_guard.h. Errors cover completed runs only (nan if none).
 * med_err/max_err units: relative position error (shifted_20, unit_rescale), |dx|/A (softened_core),
 * AU (assist_ast_ast), |dx|/(|x|+1) (double_zero), code length (l1_saddle, a static 2-center force saddle).
 */
#define REF_STEPS 2000000ULL
#define WALL_S 120.0

static int cmp_double(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x > y) - (x < y);
}

static double g_aext_x = 0.0, g_l1_mu = 0.2;
static double g_dz_A = 1.0, g_dz_B = 1.0, g_dz_w = 10.0, g_dz_phi = 0.0;

static void af_const_x(struct reb_simulation* r) {
    for (size_t i = 0; i < r->N; i++) r->particles[i].ax += g_aext_x;
}

static double l1_position(double mu) {
    double lo = -0.5 + 1e-6, hi = 0.5 - 1e-6;
    for (int it = 0; it < 100; it++) {
        double m = 0.5 * (lo + hi);
        double a = -(1.0 - mu) / ((m + 0.5)*(m + 0.5)) + mu / ((0.5 - m)*(0.5 - m));
        if (a < 0.0) lo = m; else hi = m;
    }
    return 0.5 * (lo + hi);
}

static void af_static_2center(struct reb_simulation* r) {
    double x = r->particles[0].x, y = r->particles[0].y, z = r->particles[0].z;
    double dx1 = x + 0.5, dx2 = x - 0.5;
    double r1_3 = pow(dx1*dx1 + y*y + z*z, 1.5);
    double r2_3 = pow(dx2*dx2 + y*y + z*z, 1.5);
    r->particles[0].ax = -(1.0 - g_l1_mu)*dx1/r1_3 - g_l1_mu*dx2/r2_3;
    r->particles[0].ay = -(1.0 - g_l1_mu)*y/r1_3   - g_l1_mu*y/r2_3;
    r->particles[0].az = -(1.0 - g_l1_mu)*z/r1_3   - g_l1_mu*z/r2_3;
}

static void af_double_zero(struct reb_simulation* r) {
    r->particles[0].ax = g_dz_A + g_dz_B * cos(g_dz_w * r->t + g_dz_phi);
    r->particles[0].ay = 0.0;
    r->particles[0].az = 0.0;
}

/* ASSIST-style Ceres asteroid-asteroid flyby (REB_GRAVITY_NONE, velocity-dependent 1PN GR) */
typedef struct { double gm, a, inc, phase, n; } EphemBody;
static const double GM_SUN = 2.959122082855911e-4;
static const double C_LIGHT = 173.1446326742403;
static EphemBody g_eb[5];
static void ephem_pos(const EphemBody* b, double t, double* x, double* y, double* z, double* vx, double* vy, double* vz) {
    double th = b->phase + b->n * t, ct = cos(th), st = sin(th), ci = cos(b->inc), si = sin(b->inc);
    *x = b->a * ct; *y = b->a * st * ci; *z = b->a * st * si;
    double v = b->a * b->n;
    *vx = -v * st; *vy = v * ct * ci; *vz = v * ct * si;
}
static void init_ephem(void) {
    g_eb[0] = (EphemBody){GM_SUN * 2.4478e-6, 0.72333, 0.059, 0.4, sqrt(GM_SUN/pow(0.72333,3))};
    g_eb[1] = (EphemBody){GM_SUN * 3.0404e-6, 1.00000, 0.000, 0.0, sqrt(GM_SUN)};
    g_eb[2] = (EphemBody){GM_SUN * 3.2272e-7, 1.52368, 0.032, 2.1, sqrt(GM_SUN/pow(1.52368,3))};
    g_eb[3] = (EphemBody){GM_SUN * 9.5479e-4, 5.20336, 0.023, 4.0, sqrt(GM_SUN/pow(5.20336,3))};
    g_eb[4] = (EphemBody){GM_SUN * 4.7e-10,   2.76700, 0.185, 1.0, sqrt(GM_SUN/pow(2.767,3))};
}
static void af_assist_ast(struct reb_simulation* r) {
    double t = r->t, px = r->particles[0].x, py = r->particles[0].y, pz = r->particles[0].z;
    double pvx = r->particles[0].vx, pvy = r->particles[0].vy, pvz = r->particles[0].vz;
    double rs2 = px*px + py*py + pz*pz, rs = sqrt(rs2), rs3 = rs2 * rs;
    double v2 = pvx*pvx + pvy*pvy + pvz*pvz, rdotv = px*pvx + py*pvy + pz*pvz;
    double gr_fac = GM_SUN / (C_LIGHT * C_LIGHT * rs3), gr_r = 4.0 * GM_SUN / rs - v2;
    double ax = -GM_SUN*px/rs3 + gr_fac*(gr_r*px + 4.0*rdotv*pvx);
    double ay = -GM_SUN*py/rs3 + gr_fac*(gr_r*py + 4.0*rdotv*pvy);
    double az = -GM_SUN*pz/rs3 + gr_fac*(gr_r*pz + 4.0*rdotv*pvz);
    for (int bi = 0; bi < 5; bi++) {
        double bx, by, bz, bvx, bvy, bvz;
        ephem_pos(&g_eb[bi], t, &bx, &by, &bz, &bvx, &bvy, &bvz);
        double dx = px - bx, dy = py - by, dz = pz - bz;
        double d2 = dx*dx + dy*dy + dz*dz, d3 = d2 * sqrt(d2);
        ax -= g_eb[bi].gm * dx / d3; ay -= g_eb[bi].gm * dy / d3; az -= g_eb[bi].gm * dz / d3;
    }
    r->particles[0].ax = ax; r->particles[0].ay = ay; r->particles[0].az = az;
}

static void setup_triple(struct reb_simulation* r, double m_bin, double q, double R_out, double e_out, double r_in, double e_in, double M_in) {
    struct reb_particle star = {0}; star.m = 1.0; reb_simulation_add(r, star);
    double m1 = m_bin / (1.0 + q), m2 = m_bin - m1;
    struct reb_particle com = reb_particle_from_orbit(1.0, r->particles[0], m_bin, R_out, e_out, 0.0, 0.0, 0.0, 0.0);
    struct reb_particle b1 = com; b1.m = m1;
    struct reb_particle b2 = reb_particle_from_orbit(1.0, b1, m2, r_in, e_in, 0.0, 0.0, 0.0, M_in);
    double f2 = m2 / m_bin;
    double dx=b2.x-b1.x, dy=b2.y-b1.y, dz=b2.z-b1.z;
    double dvx=b2.vx-b1.vx, dvy=b2.vy-b1.vy, dvz=b2.vz-b1.vz;
    b1.x = com.x - f2*dx; b1.y = com.y - f2*dy; b1.z = com.z - f2*dz;
    b1.vx = com.vx - f2*dvx; b1.vy = com.vy - f2*dvy; b1.vz = com.vz - f2*dvz;
    b2.x = b1.x + dx; b2.y = b1.y + dy; b2.z = b1.z + dz;
    b2.vx = b1.vx + dvx; b2.vy = b1.vy + dvy; b2.vz = b1.vz + dvz;
    reb_simulation_add(r, b1); reb_simulation_add(r, b2);
}

int main(int argc, char** argv) {
    const int modes[3] = {REB_IAS15_ADAPTIVEMODE_GLOBAL, REB_IAS15_ADAPTIVEMODE_PRS23, REB_IAS15_ADAPTIVEMODE_PAIRWISE};
    const char* mnames[3] = {"GLOBAL", "PRS23", "PAIRWISE"};

    const char* out = (argc > 1) ? argv[1] : "core_torture_pr2_rerun.csv";
    FILE* f = fopen(out, "w");
    if (!f) { perror(out); return 1; }
    fprintf(f, "# commit=%s\n", REB_GITHASH);
    fprintf(f, "suite,case,mode,n_runs,stalls,med_err,max_err,mean_steps,n_completed,floor_hits\n");

    /* 1-3: 20 shifted starts for Didymos, icy 1e-14, a_ext=0.5 circular */
    const char* sh_names[3] = {"didymos", "icy_1e14", "aext_0.5_circ"};
    printf("=== 1-3. 20 shifted starts (Didymos, icy 1e-14, a_ext=0.5 circ) ===\n");
    for (int ci = 0; ci < 3; ci++) {
        printf("\n-- %s --\n", sh_names[ci]);
        for (int mi = 0; mi < 3; mi++) {
            double errs[20], sum_st = 0.0;
            int stalls = 0, nc = 0;
            unsigned long long floor_hits = 0;
            for (int si = 0; si < 20; si++) {
                double dphi = 2.0 * M_PI * si / 20.0;
                double dtfac = 0.85 + 0.30 * (si / 19.0);
                struct reb_simulation* r = reb_simulation_create();
                reb_simulation_set_integrator(r, "ias15");
                struct reb_integrator_ias15_state* st = r->integrator.state;
                st->adaptive_mode = modes[mi]; st->epsilon = 1e-9; st->min_dt = 1e-13;
                double T = 20.0 * M_PI, ref_dx = 1.0, ref_dy = 0.0, ref_dz = 0.0;
                int i1 = 0, i2 = 1;
                if (ci == 0) {
                    double m_did=2.655e-19, m_dim=2.16e-21, a_hel=1.644, e_hel=0.384, a_b=2.0*7.948e-9, e_b=0.5;
                    double P_b = 2.0*M_PI*sqrt(a_b*a_b*a_b/(m_did+m_dim));
                    T = 20.0*P_b; i1=1; i2=2;
                    st->min_dt = 1e-13 * P_b;
                    struct reb_simulation* ref = reb_simulation_create();
                    reb_simulation_set_integrator(ref, "ias15");
                    ((struct reb_integrator_ias15_state*)ref->integrator.state)->epsilon = 0.0;
                    setup_triple(ref, m_did+m_dim, m_dim/m_did, a_hel, e_hel, a_b, e_b, dphi);
                    ref->dt = P_b / 400.0; guard_run_or_die(ref, T, REF_STEPS, WALL_S, 1e-13 * P_b, "shifted_20 reference");
                    ref_dx = ref->particles[2].x - ref->particles[1].x;
                    ref_dy = ref->particles[2].y - ref->particles[1].y;
                    ref_dz = ref->particles[2].z - ref->particles[1].z;
                    reb_simulation_free(ref);
                    setup_triple(r, m_did+m_dim, m_dim/m_did, a_hel, e_hel, a_b, e_b, dphi);
                    r->dt = 0.01 * P_b * dtfac;
                } else if (ci == 1) {
                    double m_ice=5e-15, R=10.0, r_b=1e-5, e_b=0.5;
                    double P_b = 2.0*M_PI*sqrt(r_b*r_b*r_b/(2.0*m_ice));
                    T = 20.0*P_b; i1=1; i2=2;
                    st->min_dt = 1e-13 * P_b;
                    struct reb_simulation* ref = reb_simulation_create();
                    reb_simulation_set_integrator(ref, "ias15");
                    ((struct reb_integrator_ias15_state*)ref->integrator.state)->epsilon = 0.0;
                    setup_triple(ref, 2.0*m_ice, 1.0, R, 0.0, r_b, e_b, dphi);
                    ref->dt = P_b / 400.0; guard_run_or_die(ref, T, REF_STEPS, WALL_S, 1e-13 * P_b, "shifted_20 reference");
                    ref_dx = ref->particles[2].x - ref->particles[1].x;
                    ref_dy = ref->particles[2].y - ref->particles[1].y;
                    ref_dz = ref->particles[2].z - ref->particles[1].z;
                    reb_simulation_free(ref);
                    setup_triple(r, 2.0*m_ice, 1.0, R, 0.0, r_b, e_b, dphi);
                    r->dt = 0.01 * P_b * dtfac;
                } else {
                    g_aext_x = 0.5;
                    struct reb_particle p0={0}; p0.m=0.5; p0.x=-0.5*cos(dphi); p0.y=-0.5*sin(dphi); p0.vx=0.5*sin(dphi); p0.vy=-0.5*cos(dphi);
                    struct reb_particle p1={0}; p1.m=0.5; p1.x= 0.5*cos(dphi); p1.y= 0.5*sin(dphi); p1.vx=-0.5*sin(dphi); p1.vy=0.5*cos(dphi);
                    reb_simulation_add(r, p0); reb_simulation_add(r, p1);
                    r->additional_forces = af_const_x; r->dt = 0.05 * dtfac;
                    ref_dx = cos(dphi); ref_dy = sin(dphi);
                }
                int stld = !guard_run(r, T, 50000, WALL_S, st->min_dt);
                floor_hits += g_guard.floor_hits;
                double dx = (r->particles[i2].x - r->particles[i1].x) - ref_dx;
                double dy = (r->particles[i2].y - r->particles[i1].y) - ref_dy;
                double dz = (r->particles[i2].z - r->particles[i1].z) - ref_dz;
                double rn = sqrt(ref_dx*ref_dx + ref_dy*ref_dy + ref_dz*ref_dz);
                if (!stld) errs[nc++] = sqrt(dx*dx + dy*dy + dz*dz) / rn;
                sum_st += (double)r->steps_done;
                if (stld) stalls++;
                reb_simulation_free(r);
            }
            qsort(errs, nc, sizeof(double), cmp_double);
            double med = nc ? 0.5 * (errs[(nc-1)/2] + errs[nc/2]) : NAN, mx = nc ? errs[nc-1] : NAN;
            printf("  %-10s | stalls=%2d/20 | med=%.2e max=%.2e | mean_steps=%.1f\n",
                   mnames[mi], stalls, med, mx, sum_st / 20.0);
            fprintf(f, "shifted_20,%s,%s,20,%d,%.6e,%.6e,%.2f,%d,%llu\n", sh_names[ci], mnames[mi], stalls, med, mx, sum_st / 20.0, nc, floor_hits);
        }
    }

    /* 4. Static 2-center L1 saddle */
    printf("\n=== 4. Static 2-center L1 saddle ===\n");
    g_l1_mu = 0.2;
    double xL1 = l1_position(g_l1_mu), T_l1 = 0.4;
    struct reb_simulation* ref_l1 = reb_simulation_create();
    reb_simulation_set_integrator(ref_l1, "ias15");
    ((struct reb_integrator_ias15_state*)ref_l1->integrator.state)->epsilon = 0.0;
    ref_l1->gravity = REB_GRAVITY_NONE; ref_l1->additional_forces = af_static_2center;
    { struct reb_particle tp = {0}; tp.x = xL1 - 0.05; tp.vx = 0.25; reb_simulation_add(ref_l1, tp); }
    ref_l1->dt = T_l1 / 4000.0; guard_run_or_die(ref_l1, T_l1, REF_STEPS, WALL_S, 1e-13, "saddle reference");
    double ref_x = ref_l1->particles[0].x, ref_y = ref_l1->particles[0].y;
    reb_simulation_free(ref_l1);
    for (int mi = 0; mi < 3; mi++) {
        struct reb_simulation* r = reb_simulation_create();
        reb_simulation_set_integrator(r, "ias15");
        struct reb_integrator_ias15_state* st = r->integrator.state;
        st->adaptive_mode = modes[mi]; st->epsilon = 1e-9; st->min_dt = 1e-13;
        r->gravity = REB_GRAVITY_NONE; r->additional_forces = af_static_2center;
        struct reb_particle tp = {0}; tp.x = xL1 - 0.05; tp.vx = 0.25; reb_simulation_add(r, tp);
        r->dt = 0.05;
        int stld = !guard_run(r, T_l1, 20000, WALL_S, st->min_dt);
        double err = hypot(r->particles[0].x - ref_x, r->particles[0].y - ref_y);
        if (stld) err = NAN;
        printf("  %-10s | err=%.2e | steps=%5llu | stalled=%d\n", mnames[mi], err, (unsigned long long)r->steps_done, stld);
        fprintf(f, "l1_saddle,l1_saddle,%s,1,%d,%.6e,%.6e,%.2f,%d,%llu\n", mnames[mi], stld, err, err, (double)r->steps_done, !stld, (unsigned long long)g_guard.floor_hits);
        reb_simulation_free(r);
    }

    /* 5. Softened harmonic core (A/eps in {1e-1, 5e-2, 1e-3, 1e-5}, a_ext in {0, 1e3}) */
    printf("\n=== 5. Softened harmonic core ===\n");
    double ratios[4] = {1e-1, 5e-2, 1e-3, 1e-5};
    double aexts[2] = {0.0, 1e3};
    double eps_s = 0.1;
    double P_core = 2.0 * M_PI * sqrt(eps_s * eps_s * eps_s);
    double T_core = 10.0 * P_core;
    for (int ai = 0; ai < 2; ai++) {
        for (int ri = 0; ri < 4; ri++) {
            double A = ratios[ri] * eps_s;
            g_aext_x = aexts[ai];
            struct reb_simulation* ref = reb_simulation_create();
            reb_simulation_set_integrator(ref, "ias15");
            ((struct reb_integrator_ias15_state*)ref->integrator.state)->epsilon = 0.0;
            ref->softening = eps_s;
            struct reb_particle p0 = {0}; p0.m = 0.5; p0.x = -0.5 * A;
            struct reb_particle p1 = {0}; p1.m = 0.5; p1.x =  0.5 * A;
            reb_simulation_add(ref, p0); reb_simulation_add(ref, p1);
            if (aexts[ai] > 0.0) ref->additional_forces = af_const_x;
            ref->dt = P_core / 400.0;
            guard_run_or_die(ref, T_core, REF_STEPS, WALL_S, 1e-13 * P_core, "softened-core reference");
            double ref_dx = ref->particles[1].x - ref->particles[0].x;
            reb_simulation_free(ref);
            char cname[64];
            snprintf(cname, sizeof(cname), "soft_A%.0e_aext%.0f", ratios[ri], aexts[ai]);
            for (int mi = 0; mi < 3; mi++) {
                struct reb_simulation* r = reb_simulation_create();
                reb_simulation_set_integrator(r, "ias15");
                struct reb_integrator_ias15_state* st = r->integrator.state;
                st->adaptive_mode = modes[mi]; st->epsilon = 1e-9; st->min_dt = 1e-13;
                r->softening = eps_s;
                reb_simulation_add(r, p0); reb_simulation_add(r, p1);
                if (aexts[ai] > 0.0) r->additional_forces = af_const_x;
                r->dt = 0.05 * P_core;
                int stld = !guard_run(r, T_core, 50000, WALL_S, st->min_dt);
                double err = fabs((r->particles[1].x - r->particles[0].x) - ref_dx) / A;
            if (stld) err = NAN;
                printf("  %-20s %-10s | err=%.2e | steps=%5llu | stalled=%d\n",
                       cname, mnames[mi], err, (unsigned long long)r->steps_done, stld);
                fprintf(f, "softened_core,%s,%s,1,%d,%.6e,%.6e,%.2f,%d,%llu\n",
                        cname, mnames[mi], stld, err, err, (double)r->steps_done, !stld, (unsigned long long)g_guard.floor_hits);
                reb_simulation_free(r);
            }
        }
    }

    /* 6. Unit rescaling (1e-12, 1, 1e+12, 1e-80, 1e+80) on circular binary */
    printf("\n=== 6. Unit rescaling (1e-12, 1, 1e+12, 1e-80, 1e+80) ===\n");
    double scales[5] = {1e-12, 1.0, 1e12, 1e-80, 1e80};
    for (int si = 0; si < 5; si++) {
        double sc = scales[si];
        char cname[64]; snprintf(cname, sizeof(cname), "scale_%.0e", sc);
        for (int mi = 0; mi < 3; mi++) {
            struct reb_simulation* r = reb_simulation_create();
            reb_simulation_set_integrator(r, "ias15");
            struct reb_integrator_ias15_state* st = r->integrator.state;
            st->adaptive_mode = modes[mi]; st->epsilon = 1e-9; st->min_dt = 1e-13 * sc;
            struct reb_particle p0 = {0}; p0.m = 0.5*sc; p0.x = -0.5*sc; p0.vy = -0.5;
            struct reb_particle p1 = {0}; p1.m = 0.5*sc; p1.x =  0.5*sc; p1.vy =  0.5;
            reb_simulation_add(r, p0); reb_simulation_add(r, p1);
            r->dt = 0.05 * sc;
            double T = 2.0 * M_PI * sc;
            int stld = !guard_run(r, T, 50000, WALL_S, st->min_dt);
            double dx = (r->particles[1].x - r->particles[0].x) / sc;
            double dy = (r->particles[1].y - r->particles[0].y) / sc;
            double err = hypot(dx - 1.0, dy);
            if (stld) err = NAN;
            printf("  %-14s %-10s | err=%.2e | steps=%5llu | stalled=%d\n",
                   cname, mnames[mi], err, (unsigned long long)r->steps_done, stld);
            fprintf(f, "unit_rescale,%s,%s,1,%d,%.6e,%.6e,%.2f,%d,%llu\n",
                    cname, mnames[mi], stld, err, err, (double)r->steps_done, !stld, (unsigned long long)g_guard.floor_hits);
            reb_simulation_free(r);
        }
    }

    /* 7a. Disclosed limitation: assist_ast_ast flyby (blind-jump missed encounter) */
    printf("\n=== 7a. Disclosed limitation: assist_ast_ast flyby ===\n");
    init_ephem();
    {
        double t_flyby = 200.0, bx, by, bz, bvx, bvy, bvz;
        ephem_pos(&g_eb[4], t_flyby, &bx, &by, &bz, &bvx, &bvy, &bvz);
        struct reb_simulation* back = reb_simulation_create();
        reb_simulation_set_integrator(back, "ias15");
        ((struct reb_integrator_ias15_state*)back->integrator.state)->epsilon = 0.0;
        back->gravity = REB_GRAVITY_NONE; back->force_is_velocity_dependent = 1; back->additional_forces = af_assist_ast;
        back->t = t_flyby;
        struct reb_particle p0 = {0}; p0.x = bx; p0.y = by; p0.z = bz + 1e-4; p0.vx = bvx + 0.003; p0.vy = bvy; p0.vz = bvz;
        reb_simulation_add(back, p0);
        back->dt = -0.005; guard_run_or_die(back, t_flyby - 0.5, REF_STEPS, WALL_S, 1e-10, "flyby backward leg 1");
        back->dt = -0.5;   guard_run_or_die(back, 0.0, REF_STEPS, WALL_S, 1e-10, "flyby backward leg 2");
        struct reb_particle ic = back->particles[0];
        reb_simulation_free(back);

        /* High-res reference forward to t=400 */
        struct reb_simulation* ref = reb_simulation_create();
        reb_simulation_set_integrator(ref, "ias15");
        ((struct reb_integrator_ias15_state*)ref->integrator.state)->epsilon = 0.0;
        ref->gravity = REB_GRAVITY_NONE; ref->force_is_velocity_dependent = 1; ref->additional_forces = af_assist_ast;
        reb_simulation_add(ref, ic);
        ref->dt = 0.5;   guard_run_or_die(ref, t_flyby - 0.5, REF_STEPS, WALL_S, 1e-10, "flyby reference leg 1");
        ref->dt = 0.002; guard_run_or_die(ref, t_flyby + 0.5, REF_STEPS, WALL_S, 1e-10, "flyby reference leg 2");
        ref->dt = 0.5;   guard_run_or_die(ref, 400.0, REF_STEPS, WALL_S, 1e-10, "flyby reference leg 3");
        double rx = ref->particles[0].x, ry = ref->particles[0].y, rz = ref->particles[0].z;
        reb_simulation_free(ref);

        for (int mi = 0; mi < 3; mi++) {
            struct reb_simulation* r = reb_simulation_create();
            reb_simulation_set_integrator(r, "ias15");
            struct reb_integrator_ias15_state* st = r->integrator.state;
            st->adaptive_mode = modes[mi]; st->epsilon = 1e-9; st->min_dt = 1e-10;
            r->gravity = REB_GRAVITY_NONE; r->force_is_velocity_dependent = 1; r->additional_forces = af_assist_ast;
            reb_simulation_add(r, ic); r->dt = 1.0;
           
            int stld = !guard_run(r, 400.0, 50000, WALL_S, st->min_dt);
            double err = sqrt(pow(r->particles[0].x - rx, 2) + pow(r->particles[0].y - ry, 2) + pow(r->particles[0].z - rz, 2));
            if (stld) err = NAN;
            printf("  assist_ast_ast %-10s | err=%.2e AU | steps=%5llu | stalled=%d\n",
                   mnames[mi], err, (unsigned long long)r->steps_done, stld);
            fprintf(f, "limitation,assist_ast_ast,%s,1,%d,%.6e,%.6e,%.2f,%d,%llu\n",
                    mnames[mi], stld, err, err, (double)r->steps_done, !stld, (unsigned long long)g_guard.floor_hits);
            reb_simulation_free(r);
        }
    }

    /* 7b. Disclosed limitation: A = 1.0 analytic double-zero a(t) = 1 + cos(w*t + phi) (a=j=0 at pi) */
    printf("\n=== 7b. Disclosed limitation: A = 1.0 analytic double-zero (a = j = 0) ===\n");
    g_dz_A = 1.0; g_dz_B = 1.0; g_dz_w = 10.0; g_dz_phi = 0.3;
    {
        double T = 2.0 * M_PI / g_dz_w * 3.0;
        double x_exact = 0.5*g_dz_A*T*T + (g_dz_B/(g_dz_w*g_dz_w))*(cos(g_dz_phi) - cos(g_dz_w*T + g_dz_phi)) - (g_dz_B/g_dz_w)*sin(g_dz_phi)*T;
        for (int mi = 0; mi < 3; mi++) {
            struct reb_simulation* r = reb_simulation_create();
            reb_simulation_set_integrator(r, "ias15");
            struct reb_integrator_ias15_state* st = r->integrator.state;
            st->adaptive_mode = modes[mi]; st->epsilon = 1e-9; st->min_dt = 1e-13;
            r->gravity = REB_GRAVITY_NONE; r->additional_forces = af_double_zero;
            struct reb_particle p = {0}; reb_simulation_add(r, p);
            r->dt = 0.02;
            int stld = !guard_run(r, T, 20000, WALL_S, st->min_dt);
            double err = fabs(r->particles[0].x - x_exact) / (fabs(x_exact) + 1.0);
            if (stld) err = NAN;
            printf("  double_zero_A1 %-10s | err=%.2e | steps=%5llu | stalled=%d\n",
                   mnames[mi], err, (unsigned long long)r->steps_done, stld);
            fprintf(f, "limitation,double_zero_A1,%s,1,%d,%.6e,%.6e,%.2f,%d,%llu\n",
                    mnames[mi], stld, err, err, (double)r->steps_done, !stld, (unsigned long long)g_guard.floor_hits);
            reb_simulation_free(r);
        }
    }

    fclose(f);
    return 0;
}
