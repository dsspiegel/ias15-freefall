from lock import *
s=read('summary.csv');raw=read('times.csv');cc=read('comparisons.csv');locks=read('lock.csv')
assert len(s)==95 and len(cc)==19
for p in ['pilot','locator','warmup','times']:
 for x in read(p+'.csv'):
  assert x['ok']=='1' and x['t']==x['T'] and all(int(x[k])==0 for k in ['clamps','hits','wall_tripped','stalled','status'])
  assert float(x['min_dt'])>0 and int(x['forces'])>int(x['steps'])
  ic=read('ic/'+x['tag']+'_'+x['variant']+'.csv')
  assert len(ic)==int(x['N'])
  if int(x['c'])<4:
   k=[50,200,200,5][int(x['c'])]
   assert float.fromhex(ic[k]['m'])==float.fromhex(ic[k+1]['m'])>0
for j,r in enumerate(s):
 block=raw[j//5*35:j//5*35+35]
 v=[x for x in block if x['method']==r['method']]
 assert len(v)==7 and sorted(float(x['ms']) for x in v)[3]==float(r['median_ms'])
 r['cpu_med']=median(float(x['cpu_ms']) for x in v)
 if j<20:
  assert float(r['E_rel'])<0
  assert float(r['err_min'])>1e-4 if j%5==0 else float(r['err_max'])<1e-8
for i,x in enumerate(cc):
 b=s[i*5:i*5+5]
 x['L1_pct_vs_PAIRWISE_cpu']=100*(b[3]['cpu_med']/b[2]['cpu_med']-1)
 x['RELPRS_over_PAIRWISE_cpu']=b[1]['cpu_med']/b[2]['cpu_med']
with open('cpu_check.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(cc[0]));w.writeheader();w.writerows(cc)
f=open('report.md','w')
def p(x=''):print(x,file=f)
def table(header,rows):
 p();p('| '+' | '.join(header.split())+' |');p('|'+'---|'*len(header.split()))
 for row in rows:p('| '+' | '.join(map(str,row))+' |')
 p()
def fmt(x):return '%.4g'%float(x)
p("""# Session 13 · Mixed binaries and solo IAS15 timings

Dave specified the comparison and stress-test criterion. Codex (OpenAI) implemented the private builds, selected the outer stress cases by pilot, ran the benchmark and analyzed the data. No independent reproduction or human review is claimed. All systems are synthetic.

## Findings

* Both original outer disks **passed** with PRS23 (1.44e−9 at N50 and 7.85e−11 at N200). Only the adjusted outer systems were timed. Those and the two unchanged fast cases exceed 1e−4 with PRS23 against every tight reference, despite negative final binary energy and small total energy drift. Every pair-based result lies within 1e−8 of all four references. Reference spread prevents a precise ranking at that scale.
* RELPRS took 1.4–4.3% longer than PAIRWISE in the four mixed cases. The greatest vanilla difference was softened Plummer N500, where RELPRS used 437 steps versus 65 and took 5.03 times as long. Its lower time per step there did not offset the extra steps.
* Removing the Cauchy–Schwarz check increased median time by about 1% at the median vanilla configuration. The effect varies in sign and is often small relative to timing scatter. Disabling it preserved step counts, force counts, energy diagnostics and measured binary endpoints in every comparison.
* KEPPAIR at fixed 1e−10 was slower than PAIRWISE in all four mixed cases. Vanilla speed comparisons are at different tolerances and lack converged trajectory references. Energy drift alone cannot establish comparable accuracy.

## Mixed systems

The disk labels count the star and N−1 disk particles, with two binary members added. All runs use G=1, solar masses, AU and time units giving a 2π circular period at 1 AU around a unit star. Planar prograde equal-mass binaries start at apocenter along x, with barycenter at (+R,0,0) moving along +y at circular speed. Initial dt is 0.01 binary periods. Nominal pull ratio is (1/R²)/(m/a²) for **relative** binary acceleration at separation a. Multiply by 2.25 at apocenter. Hill fraction is a/[R(m/3)^(1/3)].

| Case | R | Total binary mass | a | Period | Hill fraction | Pull ratio | T |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original outer pilot only | 5 | 1e−11 | 1.5e−4 | 3.6502 | .201 | 90 | 30 |
| Timed outer N50 and N200 | 5 | 8.52734e−14 | 1.5e−5 | 1.25 | .0983 | 105.54 | 30 |
| Fast disk N200 | 1.5 | 1e−10 | 2e−4 | 1.77715 | .414 | 177.78 | 20 P |
| Four planets + 2000 tests | 1.6 | 1e−10 | 2e−4 | 1.77715 | .388 | 156.25 | 20 P |

The supplied Hill estimates were low by about a factor of ten. The selected outer pair completes 24 nominal periods and competes less closely with the inner disk than originally intended. It was chosen for a PRS23 miss and shared parameters across disk sizes. This selection cannot establish failure prevalence. [Pilot decisions](pilot.md), [locator](locator.csv), [all tight comparisons](reference_summary.csv) and [locked configurations](lock.csv) document the changes. Variant 16 uses m=4π²a³/1.25². The other two cases use variant 0. The mixed disk uses 1e−7 bodies on a linear 1–15 AU grid with e=.01 and the vanilla phase and vertical offsets.

### Reference resolution

RELPRS and PAIRWISE each ran at 1e−12 and 1e−13 from the same FP64 state. The table gives the difference between the two 1e−13 solutions and the maximum of all six inter-reference distances, divided by the norm of PAIRWISE at 1e−13. **All four cases remain unresolved at the strict four-way 1e−9 criterion.** Only the N200 outer tightest pair clears 1e−9. The N50 outer spread approaches 1e−8. The observed spread is a sensitivity check, not a bound on common error in these related solvers.""")
table('System Tightest Four-way',[[r['tag'],fmt(r['tight_gap']),fmt(r['max_gap'])] for r in locks])
p('For separation vector d = x₂ − x₁ the discrepancy is ‖d − d_ref‖/‖d_ref‖. The central column uses PAIRWISE at 1e−13. The range uses each reference with its own denominator. E_rel = ‖v₂ − v₁‖²/2 − m/‖d‖ is instantaneous specific binding energy. All are negative at the target. PRS23 reached the corrector iteration limit twice in every mixed four-planet run, including the pilot. This is one repeated trajectory.')
table('System Method rel_err Across-references E_rel',[[r['tag'],r['method'],fmt(r['rel_err']),fmt(r['err_min'])+'–'+fmt(r['err_max']),fmt(r['E_rel'])] for r in s[:20]])
p("""### Massless bodies

With N_active=7 and type 0 there are 14,021 candidate pairs for N=2007. RELPRS and PAIRWISE took 2.282 and 2.250 s respectively, including 1,076 and 1,057 steps. Vanilla uses five active bodies. The default SIZE_MAX leaves 2,013,021 loop pairs in the mixed case, including 1,999,000 extra massless pairs. RELPRS explicitly skips both-massless arithmetic. PAIRWISE screens them or returns for nonpositive summed mass. KEPPAIR also skips zero summed mass. BASIC gravity likewise loses the active-prefix optimization. This default comparison comes from inspecting gravity.c and integrator_ias15.c, without a default-N_active timing.

## Wall-clock comparison

Each cell for a method gives median milliseconds. R/P divides RELPRS by PAIRWISE. Δ% is 100 × (single-screen / PAIRWISE − 1). Positive means the extra check helped. Wins counts same-repetition comparisons favoring the frozen screen. See [comparisons.csv](comparisons.csv) for the saving relative to single-screen cost and paired median.""")
table('System PRS23 RELPRS PAIRWISE L1 KEP R/P Δ% Wins/7',[[r['tag'],*['%.2f'%float(r[n+'_ms']) for n in names],'%.3f'%float(r['RELPRS_over_PAIRWISE']),'%+.2f'%float(r['L1_pct_vs_PAIRWISE']),r['precheck_faster_reps']] for r in cc])
p("""Across the 15 vanilla configurations, equal-weight median overhead relative to PRS23 was +24.07% for RELPRS, +1.77% for PAIRWISE, +3.63% for single-screen and −23.79% for KEPPAIR. These medians use per-system ratios. No statistical independence of repetitions is assumed.

The run was serial on Darwin arm64 with Apple clang 16. The harness launched one single-threaded executable at a time with no other benchmark worker. There was no exclusive host reservation. Four disk warmups exceeded 1.0 process CPU second in aggregate. Then seven repetitions per system rotated first mode by configuration and repetition in the displayed cyclic order. Setup, IC dumps, energy diagnostics and process startup are outside the monotonic integration timer. Heartbeats, allocation during integration and counters are included. The run took about 617 seconds. No samples were discarded.

Median CPU/wall was .9992, minimum .496 and 33 of 665 were below .95. Scheduling noise matters for the small differences. For softened Plummer N200 the wall delta was −2.16%, while the process CPU median delta was +1.62%. This sign reversal argues against a definitive winner on that case. [CPU sensitivity](cpu_check.csv), [environment](environment.log), [all times](times.csv), [scored repetitions](scored.csv).

## Per-method details

ΔPRS is percent change in median time relative to PRS23. IQR uses interpolated quartiles at indices 1.5 and 4.5 of seven sorted values starting at zero. Steps and acceleration updates include the cost of the full integration. Steps are accepted steps, acceleration calls include retries. Energy column gives absolute fractional system energy drift including softened potential where appropriate. Test particles carry zero mass. The [summary](summary.csv) also gives exact target, tolerance, min_dt, force counts, quartiles and reference flags.""")
table('System Method ms IQR-ms Min–max-ms ΔPRS% µs/step Steps Calls Energy',[[r['tag'],r['method'],fmt(r['median_ms']),fmt(r['IQR_ms']),fmt(r['min_ms'])+'–'+fmt(r['max_ms']),'%+.2f'%float(r['pct_vs_PRS23']),fmt(r['us_step']),r['steps'],r['forces'],fmt(r['dE'])] for r in s])
p("""## Reproduction and scope

Copy the .sh, .py, bench.c and kep.inc sources to a fresh sibling directory under validation and set REBOUND_ROOT as described in ../README.md before running `bash reproduce.sh`. This keeps previous measurements intact. The driver needs macOS arm64, Apple compiler tools and Python 3, no third-party Python packages. For interrupted timing use `bash timing.sh` with intact times.csv and lock.csv. To reduce saved results run `source .venv/bin/activate && python3 analyze.py && python3 report.py`. The prose describes the original campaign. Recheck numerical statements before reusing it for new timings.

* The original build exported a54221fdcbacf741433a2ed78d83d36089788f6e. The archived [build.sh](build.sh) uses the public patches. The archived file and git show output matched byte for byte and by SHA-256 a2bf3d7e658f69082398b5bf258bd4dcdba73e4b77bce34978a1a72a57a295f3. See [provenance](provenance.txt). The library adds identical counters at reb_simulation_update_acceleration and IAS15 floor clamping. Modes 2, 5 and 4 use the same instrumented stock library. RELPRS hoists endpoint derivative data.
* [single.diff](single.diff) removes the fast Cauchy–Schwarz helper, its per-body bound and recomputation and its skip, 17 physical lines including one comment and one blank (15 other lines). PAIRWISE_L1 is the requested name for **detail-only** mode 4. It preserves the 10 m v² + m² a² test with squared-time incumbent m, rounding margin, padding, strict inequality, softened cap safeguards, prior winner and overflow guard.
* [kep.inc](kep.inc) is private mode 6. It hoists compensated IAS15 endpoint increments, computes relative position and velocity by differencing starts and increments, and minimizes √2/√(w²+f²) with w=G(mᵢ+mⱼ)/rₛ³, f=v²/rₛ² and rₛ²=r²+softening². This is the supplied Boekholt-style rule with the normalization in ../session6_prior_work/src/patch_modes.py. No extra PRS cap. The step multiplier is (5040 ε)^(1/7). KEPPAIR uses 1e−10 even for the disk rows labeled e11. Others use 1e−9 except on those e11 rows (1e−11). Prior triple matching was not retested.
* [patch.py](patch.py) extracts vanilla generators and all 15 configurations from ../bench_overhead_pr2.c. Plummer seeds are 77777+N, test particles 99999, disk spiral deterministic. Exact FP64 initial conditions are in [ic](ic/), indexed by tag and variant. [bench.c](bench.c) retains initial dt and target for vanilla but enforces exact finish in place of the archived overshoot. For Plummer without a defined orbital period the floor scale is the shortest initial softened pair circular period. Other scales are the nominal binary period, 2π for vanilla disks and the shortest nominal circular period for vanilla planets and tests.
* Heartbeats stop with REB_STATUS_USER at 500,000 steps or 120 s before target. min_dt is 1e−13 times the stated period. [Raw pilot](pilot.csv), [locator](locator.csv), [warmup](warmup.csv) and all 665 timed trials reached exact T with success, finite states, zero stalls, zero floor clamps and zero accepted floor hits. Only successful endpoints enter diagnostics. The 14 timed corrector-limit events were all on the mixed PRS23 case described above. Seven repeats gave identical diagnostics per setting. The timing comparison is local to these builds, configurations and host conditions.""")
f.close()
