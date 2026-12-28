#include <pthread.h>
#include "run_guard.h"

/*
 * Pham, Rein & Spiegel (2024) Plot 7 setup, made reproducible: 50 equal-mass circular binaries (component mass 0.5)
 * placed on a Plummer cluster, N = 100, separations 1e-2 .. 1e-11, modes GLOBAL, PRS23, PAIRWISE, epsilon = 1e-9.
 *
 * Nothing here depends on the clock or on machine speed:
 *   - initial conditions come from a fixed seed: SEED + j for separation j (a different cluster at each separation;
 *     all modes start from the same bits). They are written to <prefix>_ics.csv as hexadecimal doubles.
 *   - every run goes to the same epoch, NORB inner orbits, so energy errors are compared at matched times.
 *   - the only limit that can end a run is a step cap. The wall-clock cap is an emergency stop: if it trips, the
 *     program aborts and writes no results.
 * Cost is reported as steps per orbit, not as a speed.
 *
 * Usage: bench_plot7_pr2 [out_prefix] [dt0_over_P]     defaults: prs24_pr2_plot7_rerun 0.01
 */
#define NB 50
#define NSEP 40
#define NMODES 3
#ifndef NTHREADS
#define NTHREADS 7  /* results do not depend on this */
#endif
#define NORB 10.0
#define STEP_CAP 10000ULL
#define WALL_S 1800.0
#define SEED 20240700ULL

static const int MODES[NMODES] = {REB_IAS15_ADAPTIVEMODE_GLOBAL, REB_IAS15_ADAPTIVEMODE_PRS23, REB_IAS15_ADAPTIVEMODE_PAIRWISE};
static const char* MNAMES[NMODES] = {"GLOBAL", "PRS23", "PAIRWISE"};

typedef struct { int completed, status; uint64_t steps, floor_hits, pc_exceeded; double t_over_T, err; int unbound; } Result;
static struct reb_particle g_ic[NSEP][2*NB];
static double g_sep[NSEP], g_dt0 = 0.01;
static Result g_res[NSEP][NMODES];
static int g_next = 0;
static pthread_mutex_t g_mx = PTHREAD_MUTEX_INITIALIZER;

static double randu(unsigned long long* s) {
    *s = *s * 6364136223846793005ULL + 1442695040888963407ULL;
    return (*s >> 11) * (1.0 / 9007199254740992.0);
}

/* Same sampling and scaling as reb_simulation_add_plummer(r, 50, 100, 1), which cannot be used because it seeds from the clock. */
static void make_ics(int j) {
    unsigned long long s = SEED + (unsigned long long)j;
    for (int k = 0; k < 16; k++) randu(&s);
    const double M = 100.0, R = 1.0, E = 3./64.*M_PI*M*M/R, xs = 3.*M_PI/64.*M*M/E, vs = sqrt(E*64./3./M_PI/M);
    for (int b = 0; b < NB; b++) {
        double r = 1.0 / sqrt(pow(randu(&s), -2./3.) - 1.0);
        double z = (1. - 2.*randu(&s)) * r, ph = 2.*M_PI*randu(&s), rho = sqrt(r*r - z*z);
        double q, g, x5;
        do { x5 = randu(&s); q = randu(&s); g = q*q*pow(1. - q*q, 3.5); } while (0.1*x5 > g);
        double v = q * sqrt(2.) * pow(1. + r*r, -0.25);
        double vz = (1. - 2.*randu(&s)) * v, pv = 2.*M_PI*randu(&s), vr = sqrt(v*v - vz*vz);
        struct reb_particle c = {0};
        c.x = rho*cos(ph)*xs; c.y = rho*sin(ph)*xs; c.z = z*xs;
        c.vx = vr*cos(pv)*vs; c.vy = vr*sin(pv)*vs; c.vz = vz*vs;
        double inc = acos(2.*randu(&s) - 1.), Om = 2.*M_PI*randu(&s), om = 2.*M_PI*randu(&s), f = 2.*M_PI*randu(&s);
        struct reb_particle p1 = c; p1.m = 0.5;
        g_ic[j][2*b] = p1;
        g_ic[j][2*b+1] = reb_particle_from_orbit(1.0, p1, 0.5, g_sep[j], 0.0, inc, Om, om, f);
        g_ic[j][2*b+1].m = 0.5;
    }
}

static void run(int j, int mi) {
    const double P = 2.*M_PI*sqrt(g_sep[j]*g_sep[j]*g_sep[j]), T = NORB*P;
    struct reb_simulation* r = reb_simulation_create();
    reb_simulation_set_integrator(r, "ias15");
    struct reb_integrator_ias15_state* st = r->integrator.state;
    st->adaptive_mode = MODES[mi]; st->epsilon = 1e-9; st->min_dt = 1e-7 * P;
    for (int i = 0; i < 2*NB; i++) reb_simulation_add(r, g_ic[j][i]);
    reb_simulation_move_to_com(r);
    r->dt = g_dt0 * P;
    const double E0 = reb_simulation_energy(r);
    Result* o = &g_res[j][mi];
    o->completed = guard_run(r, T, STEP_CAP, WALL_S, st->min_dt);
    if (g_guard.wall_capped) { fprintf(stderr, "FATAL: wall cap at sep=%.3e %s; no results written\n", g_sep[j], MNAMES[mi]); exit(1); }
    o->status = r->status; o->steps = r->steps_done; o->floor_hits = g_guard.floor_hits; o->pc_exceeded = st->iterations_max_exceeded;
    o->t_over_T = r->t / T;
    o->err = o->completed ? fabs((reb_simulation_energy(r) - E0) / E0) : NAN;
    o->unbound = o->completed ? 0 : -1;
    if (o->completed) for (int b = 0; b < NB; b++) {
        const struct reb_particle p = r->particles[2*b], q = r->particles[2*b+1];
        double dx = q.x-p.x, dy = q.y-p.y, dz = q.z-p.z, ux = q.vx-p.vx, uy = q.vy-p.vy, uz = q.vz-p.vz;
        o->unbound += !(0.5*(ux*ux + uy*uy + uz*uz) - 1.0/sqrt(dx*dx + dy*dy + dz*dz) < 0.0);
    }
    reb_simulation_free(r);
}

static void* worker(void* a) {
    (void)a;
    for (;;) {
        pthread_mutex_lock(&g_mx); int k = g_next++; pthread_mutex_unlock(&g_mx);
        if (k >= NSEP*NMODES) return NULL;
        run(NSEP - 1 - k/NMODES, k%NMODES);
    }
}

int main(int argc, char** argv) {
    const char* prefix = (argc > 1) ? argv[1] : "prs24_pr2_plot7_rerun";
    if (argc > 2) g_dt0 = atof(argv[2]);
    if (!(g_dt0 > 0.0)) { fprintf(stderr, "dt0_over_P must be positive\n"); return 1; }
    for (int j = 0; j < NSEP; j++) { g_sep[j] = pow(10., -2. - 9.*j/(NSEP-1.)); make_ics(j); }
    pthread_t th[NTHREADS];
    for (int t = 0; t < NTHREADS; t++) pthread_create(&th[t], NULL, worker, NULL);
    for (int t = 0; t < NTHREADS; t++) pthread_join(th[t], NULL);

    char fn[512];
    snprintf(fn, sizeof(fn), "%s_ics.csv", prefix);
    FILE* f = fopen(fn, "w"); if (!f) { perror(fn); return 1; }
    fprintf(f, "# seed=%llu+j; states before reb_simulation_move_to_com; G=1; hexadecimal doubles\nj,i,m,x,y,z,vx,vy,vz\n", SEED);
    for (int j = 0; j < NSEP; j++) for (int i = 0; i < 2*NB; i++) {
        const struct reb_particle p = g_ic[j][i];
        fprintf(f, "%d,%d,%a,%a,%a,%a,%a,%a,%a\n", j, i, p.m, p.x, p.y, p.z, p.vx, p.vy, p.vz);
    }
    fclose(f);
    snprintf(fn, sizeof(fn), "%s.csv", prefix);
    f = fopen(fn, "w"); if (!f) { perror(fn); return 1; }
    fprintf(f, "# commit=%s seed=%llu+j T=%g inner orbits dt0=%gP epsilon=1e-9 min_dt=1e-7P step_cap=%llu; errors are nan for runs that did not reach T\n",
            REB_GITHASH, SEED, NORB, g_dt0, STEP_CAP);
    fprintf(f, "j,sep,mode,completed,status,t_over_T,steps,steps_per_orbit,rel_energy_err,n_unbound,min_dt_floor_hits,pc_loops_not_converged\n");
    for (int mi = 0; mi < NMODES; mi++) for (int j = 0; j < NSEP; j++) {
        const Result* o = &g_res[j][mi];
        fprintf(f, "%d,%.6e,%s,%d,%d,%.6e,%llu,%.2f,%.6e,%d,%llu,%llu\n", j, g_sep[j], MNAMES[mi], o->completed, o->status, o->t_over_T,
                (unsigned long long)o->steps, o->steps/(NORB*o->t_over_T), o->err, o->unbound, (unsigned long long)o->floor_hits, (unsigned long long)o->pc_exceeded);
    }
    fclose(f);
    return 0;
}
