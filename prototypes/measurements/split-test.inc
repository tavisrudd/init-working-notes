<div class="eyebrow"><a href="index.html">Experiments</a> / <a href="scaling.html#s27">Bayesian workloads</a></div>
<h1>Bayesian A/B testing with a practical margin</h1>
<p class="lead">Compare two independent conversion rates. The region of practical equivalence (ROPE) is the range of differences too small to matter for this decision.</p>
<p class="delta-key"><a href="#matched-study">21.4% fewer visitors than fixed</a> on the 51-rate fit. Just 0.17% fewer than the likelihood root. <a href="#costs">Compare runtime →</a></p>
<section>
<small>01　/　Posterior probabilities</small>
<h2>Absolute lift of B over A</h2>
<div id="presets"></div><p class=muted>Try a preset or enter counts up to one million per arm.</p>
<div class=grid>
<label>A conversions<input id=sa type=number min=0 max=1000000 value=450></label>
<label>A visitors<input id=na type=number min=0 max=1000000 value=5000></label>
<label>B conversions<input id=sb type=number min=0 max=1000000 value=510></label>
<label>B visitors<input id=nb type=number min=0 max=1000000 value=5000></label>
<label>Margin in percentage points<input id=d type=number min=0 max=100 step=any value=1></label>
<label>Decision threshold (%)<input id=cut type=number min=51 max=99.99 step=any value=95></label>
</div>
<div role=status id=msg></div>
<div id=answer>
<div id=bar class=probabilities aria-hidden=true></div>
<div class=thirds id=labels></div>
<p id=lift></p>
<details><summary>Evidence and information from the next visitor</summary>
<p id=evidence></p><p class="read-result"><!--INFO--></p><p class=muted>The log Bayes factor compares two independent uniform rates with one shared uniform rate. Positive values favour separate rates. A model with identical rates asks a different question from whether two rates are close enough for practical purposes. Information gain is expected reduction in uncertainty about the sampled arm’s own rate.</p></details>
<p class=muted>Independent Beta(1,1) priors. The percentages integrate posterior mass over three intervals. A label requires the chosen posterior probability threshold. The default 95% is illustrative. This does not establish a frequentist error rate or justify repeated tests across many variants.</p>
</div></section>
<section><small>02　/　Next assignment</small><h2>How often would B get the next visitor?</h2>
<div class=thirds id=policy></div>
<p id=cost></p><p class="read-result"><!--THOMPSON--></p>
<details><summary>How the policies assign traffic</summary><p>Ordinary Thompson sampling chooses the larger posterior draw. The tie policy flips a fair coin whenever the two draws differ by at most the margin. Its probability of assigning B is the probability B is meaningfully better plus half the equivalence probability.</p>
<p class=muted>The traffic gate uses the practical tie rule only after 20 visits and when at least 85% of assignments have gone to one arm. Otherwise it uses ordinary Thompson sampling. The threshold above does not affect allocation. None of these rules stops the experiment.</p></details></section>
<section><small>03　/　Policy simulation</small><h2>Balance versus lost conversions</h2>
<label>Assignments per simulated world　<select id=horizon></select></label>
<p id=balance></p>
<div id=scenario></div>
<details><summary>Simulation and uncertainty</summary><p class=muted>Independent simulation with a fixed one-point margin and true rates centred on 50%. Each row uses 1,024 paired worlds. Changing the experiment counts or margin above does not rerun these simulations. Loss is expected conversions forgone compared with always choosing the better arm. Extra loss is relative to Thompson sampling, with one paired standard error.</p></details>
<h2>What changes with the traffic gate?</h2>
<p id=gatedbalance></p>
<div id=contrast class="scroll"></div>
<details><summary>How to read the paired trials</summary><p class=muted>Fresh simulation with the same one-point margin and 1,024 new paired worlds per gap. Compare policies within this table. ± indicates one paired standard error.</p></details></section>
<section><small>04　/　Test duration</small>
<h2>When does a second look save traffic?</h2>
<p>Use equal traffic and a fixed one-point margin. Launch B if the posterior chance of beating that margin reaches 95% at 5,000 visitors per arm. Compare that plan with one interim look at 3,000 per arm and a final cap of 6,250.</p>
<div class=grid><label>True A rate　<select id=base></select></label>
<label>Schedule　<select id=plan><option value="selected">Grid-selected design</option><option value="gentler">Gentler futility</option><option value="two-look">Earlier futility</option></select></label></div>
<p id=rule></p><div id=power class="scroll"></div>
<details><summary>Launch rates and exact early stopping</summary><p class=muted>Launch probability is power when the true gap exceeds one point. At exactly one point it is the boundary false-positive rate. Values are numerical binomial sums at the displayed rates. The selected design used seven training baselines. Eight baselines were held out, and 22 others stress-test the design. The table omits rates above 100%. They do not guarantee uniform error control. Use prespecified thresholds and equal allocation. The traffic policies above are separate experiments.</p>
<p>For an identical binary decision on every possible outcome path, test whether even all remaining B successes and A failures could change a no-launch outcome, or the reverse for a win. At 10% versus 13% this saves only 0.94% on average with the original 5,000 cap.</p></details></section>
<section id="matched-study"><small>05　/　Matched sequential tests</small>
<h2>How much does the choice of statistic save?</h2>
<p class="lead">Bayes used 7.55 fewer visitors per arm across 48 additional base rates. Both rules passed all scheduled checks.</p>

<label>Base rates　<select id="panel"><option value="extra">Refined · 48 new rates</option><option value="screen">Refined · 51 fitted rates</option><option value="training">Coarse · original seven</option><option value="selection">Coarse · 26 fitted rates</option><option value="mid">Coarse · 25 midpoints</option><option value="refit">Coarse · 51 refitted rates</option><option value="stress">Coarse · 22 extremes</option></select></label>
<div class="scroll"><table><thead><tr><th>Statistic</th><th>Mean per arm</th><th>Visitors vs root</th><th>Peak boundary error</th><th>Failed rates</th></tr></thead><tbody id="matched"></tbody></table></div>

<details><summary>Calibration, failures and power checks</summary><p>We tried 28,413 finer schedules per method after the initial 45,696. At 3,000 per arm the refined Bayesian rule stops for futility below 46.9% and launches at 97.4%. Otherwise it requires 96.6% at 6,250. The coarser grid had favoured the likelihood root. This small reversal depends on the tuning grid.</p><p class=muted>Average visitors per arm give equal weight to no effect and a three-point lift at each rate where both are possible. The fixed plan uses 5,000. A rate fails if the boundary error reaches 5% or exceeds the fixed plan’s, or power falls below fixed by more than 10⁻¹⁰ at any feasible lift of 1.5, 2, 2.5, 3, 4 or 5 points. These finite checks give no guarantee between rates or at smaller lifts.</p><p>Each coarse 26-rate winner failed at one midpoint. The coarse refit uses all 51 rates. Its failures at extreme rates remain visible in the selector.</p></details></section>
<section id="costs"><small>06　/　Runtime</small><h2>Cached decisions tie within 1% at 3,000 per arm</h2>
<p>Direct evaluation favours the likelihood root by 438×. Precomputed tables bring both methods to 0.61 ns per decision in batches.</p>
<p>Setup costs 437 ms for Bayes vs 0.79 ms for the likelihood root.</p><details><summary>Costs by sample size · original 51-rate rules</summary><p>Both tables take 8 bytes per possible A count. Setup grows linearly. Lookup takes constant work. Only the 3,000 case uses the calibrated interim size.</p>
<!--TIMINGS-->
<p><a href="measurements/timing.csv">Eight native timing rounds</a> · <a href="measurements/fine.csv">Refined traffic and launch probabilities</a></p></details></section>
<div class="evidence"><a href="measurements/control-fit.csv">Fitted schedules</a> · <a href="measurements/control-check.csv">All base rates and lifts</a> · <a href="README.md#sequential-comparison">Methods and replay</a><p>Numerical integration in local WebAssembly. Rounded percentages may display as zero. Assumes stationary Bernoulli outcomes with one independent observation per visitor. No visitor data leaves the browser.</p></div>
