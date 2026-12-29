"""Add passive integer counters only to a private git archive of REBOUND."""
from pathlib import Path
def instrument(filename, changes, definition='extern '):
    p=Path('build/src')/filename
    s=p.read_text()
    for anchor,extra in changes:
        if s.count(anchor)!=1: raise ValueError(anchor)
        s=s.replace(anchor,extra)
    p.write_text(definition+'unsigned long long force_calls, rejected, floor_clamps, pairwins;\n'+s)
f='void reb_simulation_update_acceleration(struct reb_simulation* r){'
instrument('simulation.c',[(f,f+'\n    force_calls++;')],'')
a='if (fabs(dt_new)<ias15->min_dt) dt_new'
b='return 0; // Step rejected.'
# The returned seed can round down after multiplication and division by dt².
# Match the archived pairwins definition by requiring an actual pair update.
c='min_timescale2 = pair_ts2;'
d='double pair_ts2 = reb_integrator_ias15_pair_timescale2('
e='*min_ptr = ts2;'
g='static double sqrt7(double a){'
instrument('integrator_ias15.c',[(a,'if (fabs(dt_new)<ias15->min_dt) floor_clamps++;\n        '+a),
                                 (b,'rejected++; '+b),(g,'static int pair_updated;\n'+g),
                                 (e,e+' pair_updated=1;'),(d,'pair_updated=0; '+d),
                                 (c,c+' if(pair_updated) pairwins++;')])
