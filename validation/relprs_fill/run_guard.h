/* Shared run guard for the validation drivers.
 *
 * guard_run() installs a heartbeat with a step cap and a wall-clock cap, makes sure IAS15 has a non-zero
 * min_dt, integrates, and then checks status, achieved time and finite coordinates.
 * It returns 1 only when the run reached the target epoch. Never use a state after it returns 0.
 *
 * floor_hits counts heartbeats at which the next proposed step sits at min_dt while epsilon > 0. It can miss a clamp
 * inside a rejected step, and it says nothing when epsilon = 0 (min_dt is inert for fixed steps).
 * Limits: the heartbeat runs between steps, so it cannot interrupt a single step. The IAS15 inside MERCURIUS or TRACE
 * is covered only by the outer step and wall caps.
 */
#ifndef RUN_GUARD_H
#define RUN_GUARD_H
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "rebound.h"

typedef struct { uint64_t calls, call_lim, floor_hits; double wall_end; int capped, wall_capped; } RunGuard;
static _Thread_local RunGuard g_guard;

static double guard_now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static struct reb_integrator_ias15_state* guard_ias15(struct reb_simulation* r) {
    if (!r->integrator.name || strcmp(r->integrator.name, "ias15") != 0) return NULL;
    return r->integrator.state;
}

/* Session 14 local instrumentation. Observe the accepted endpoint even if
 * this heartbeat will stop the job. No target errors at incomplete epochs. */
static void snapshot(const struct reb_simulation* r);
static void guard_heartbeat(struct reb_simulation* r) {
    snapshot(r);
    RunGuard* g = &g_guard;
    const struct reb_integrator_ias15_state* st = guard_ias15(r);
    if (st && st->epsilon > 0.0 && r->steps_done > 0 && fabs(r->dt) <= st->min_dt * (1.0 + 1e-9)) g->floor_hits++;
    if (++g->calls >= g->call_lim) { g->capped = 1; r->status = REB_STATUS_USER; }
    if (guard_now() > g->wall_end) { g->capped = 1; g->wall_capped = 1; r->status = REB_STATUS_USER; }
}

static int guard_run(struct reb_simulation* r, double T, uint64_t call_lim, double wall_s, double floor_dt) {
    const double t0 = r->t;
    struct reb_integrator_ias15_state* st = guard_ias15(r);
    if (st && !(st->min_dt > 0.0)) st->min_dt = floor_dt;
    g_guard = (RunGuard){.call_lim = call_lim, .wall_end = guard_now() + wall_s};
    r->heartbeat = guard_heartbeat;
    reb_simulation_integrate(r, T);
    if (g_guard.capped || r->status != REB_STATUS_SUCCESS || !isfinite(r->t)) return 0;
    const double dir = (T >= t0) ? 1.0 : -1.0;
    if (dir * (T - r->t) > 1e-10 * fabs(T - t0)) return 0;
    for (size_t i = 0; i < r->N; i++) {
        const struct reb_particle p = r->particles[i];
        if (!isfinite(p.x + p.y + p.z + p.vx + p.vy + p.vz)) return 0;
    }
    return 1;
}

/* For references and setup legs: a failure is fatal, so an unfinished state is never reused. */
static inline void guard_run_or_die(struct reb_simulation* r, double T, uint64_t call_lim, double wall_s, double floor_dt, const char* what) {
    if (guard_run(r, T, call_lim, wall_s, floor_dt)) return;
    fprintf(stderr, "FATAL: %s did not finish (t=%.6e of %.6e, steps=%llu, status=%d)\n",
            what, r->t, T, (unsigned long long)r->steps_done, (int)r->status);
    exit(1);
}
#endif
