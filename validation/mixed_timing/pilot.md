Use given inputs first. Coplanar prograde, apocenter on +x, circular barycenter, deterministic disk spiral. Mixed disk N is background count including star, plus two components. If PRS23 error <=1e-4 try 0.1 a, 0.001 m at same nominal period, Hill fraction and increased pull ratio. Keep all attempts. Require maximum six pairwise differences of four references / tighter PAIRWISE norm <1e-9. No timing-based selection. Exact target for every case, fixed KEPPAIR epsilon including vanilla e11 rows.

After both outer baselines passed, test a=3e-5,1e-5,3e-6,1e-6 AU at P=1.0 then .6 for outer disks. For other passing systems try original P with a=3e-5,1e-5,3e-6,1e-6 then P=1.0. Screen using production PAIRWISE at 1e-9 as a locator only. Compute all four references on first >1e-4 disagreement. Prioritize resolved failures. If none resolved retain stress test explicitly flagged. No timing selection.

Retain requested cases above 1e-4 even if four-way agreement misses strict cutoff. Report both tightest and four-way spreads. No adjustment solely to shrink reference spread.

Outer variant 3 has >1e-8 spread for N50. To reduce cancellation and better retain period competition, try P=2 with a=5e-5 then 3e-5, P=1.5 with a=4e-5 then 2.5e-5. Select first PRS >1e-4 with tightest gap <1e-9, else smallest four-way gap among failures. Preserve unresolved labels.

N200 P=1.5 did not cross threshold. Final shared outer search at P=1.25 with a=2.5e-5 then 2e-5 then 1.5e-5, seeking first common failure with four-way spreads <1e-8 to keep N comparison matched. Otherwise take smallest spread per N. Freeze before timing.
