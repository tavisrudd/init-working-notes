<div class="eyebrow"><a href="index.html">Experiments</a> / <a href="scaling.html#s27">Bayesian workloads</a></div>
<h1>Bayesian A/B testing with a practical margin</h1>
<p class="lead">Compare two independent conversion rates. The region of practical equivalence (ROPE) is the range of differences too small to matter for this decision.</p>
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
<p id=evidence></p><p class=muted>The log Bayes factor compares two independent uniform rates with one shared uniform rate. Positive values favour separate rates. A model with identical rates asks a different question from whether two rates are close enough for practical purposes. Information gain is expected reduction in uncertainty about the sampled arm’s own rate.</p></details>
<p class=muted>Independent Beta(1,1) priors. The percentages integrate posterior mass over three intervals. A label requires the chosen posterior probability threshold. The default 95% is illustrative. This does not establish a frequentist error rate or justify repeated tests across many variants.</p>
</div></section>
<section><small>02　/　Next assignment</small><h2>How often would B get the next visitor?</h2>
<div class=thirds id=policy></div>
<p id=cost></p>
<p>Ordinary Thompson sampling chooses the larger posterior draw. The tie policy flips a fair coin whenever the two draws differ by at most the margin. Its probability of assigning B is the probability B is meaningfully better plus half the equivalence probability.</p>
<p class=muted>The traffic gate uses the practical tie rule only after 20 visits and when at least 85% of assignments have gone to one arm. Otherwise it uses ordinary Thompson sampling. The threshold above does not affect allocation. None of these rules stops the experiment.</p></section>
<section><small>03　/　Policy simulation</small><h2>Balance versus lost conversions</h2>
<label>Assignments per simulated world　<select id=horizon></select></label>
<p id=balance></p>
<div id=scenario></div>
<p class=muted>Independent simulation with a fixed one-point margin and true rates centred on 50%. Each row uses 1,024 paired worlds. Changing the experiment counts or margin above does not rerun these simulations. Loss is expected conversions forgone compared with always choosing the better arm. Extra loss is relative to Thompson sampling, with one paired standard error.</p>
<h2>What changes with the traffic gate?</h2>
<p id=gatedbalance></p>
<div id=contrast class="scroll"></div>
<p class=muted>Fresh simulation with the same one-point margin and 1,024 new paired worlds per gap. Compare policies within this table. Positive savings indicate fewer expected conversions lost by the gated policy. ± indicates one paired standard error.</p></section>
<section><small>04　/　Test duration</small>
<h2>When does a second look save traffic?</h2>
<p>Use equal traffic and a fixed one-point margin. Launch B if the posterior chance of beating that margin reaches 95% at 5,000 visitors per arm. Compare that plan with one interim look at 3,000 per arm and a final cap of 6,250.</p>
<div class=grid><label>True A rate　<select id=base></select></label>
<label>Schedule　<select id=plan><option value="selected">Grid-selected design</option><option value="gentler">Gentler futility</option><option value="two-look">Earlier futility</option></select></label></div>
<p id=rule></p><div id=power class="scroll"></div>
<p class=muted>Launch probability is power when the true gap exceeds one point. At exactly one point it is the boundary false-positive rate. Negative savings mean longer experiments on average. Values are numerical binomial sums at the displayed rates. The selected design used seven training baselines. Eight baselines were held out, and 22 others stress-test the design. The table omits rates above 100%. They do not guarantee uniform error control. Use prespecified thresholds and equal allocation. The traffic policies above are separate experiments.</p>
<p>For an identical binary decision on every possible outcome path, test whether even all remaining B successes and A failures could change a no-launch outcome, or the reverse for a win. At 10% versus 13% this saves only 0.94% on average with the original 5,000 cap.</p></section>
<section><small>05　/　Matched sequential tests</small>
<h2>How much does the choice of statistic save?</h2>
<p>Each family gets 45,696 schedules, one interim decision and the same 6,250 cap. The winners below all look first at 3,000. We screened 26 base rates and then checked the frozen rules at 25 intermediate rates. All three missed a constraint at a midpoint. The last two panels use new schedules fitted to all 51 rates. Those fits have no independent validation within the range.</p>
<label>Base rates　<select id="panel"><option value="training">Original seven</option><option value="selection">All 26 in selection</option><option value="mid">25 new midpoints</option><option value="refit">51 rates after refit</option><option value="stress">Refit at 22 extremes</option></select></label>
<div class="scroll"><table><thead><tr><th>Statistic</th><th>Mean per arm</th><th>Peak boundary error</th><th>Failed rates</th></tr></thead><tbody id="matched"></tbody></table></div>
<p class=muted>Average visitors per arm give equal weight to no effect and a three-point lift at each rate where both are possible. The fixed plan uses 5,000. A rate fails if the boundary error reaches 5% or exceeds the fixed plan’s, or power falls below fixed by more than 10⁻¹⁰ at any feasible lift of 1.5, 2, 2.5, 3, 4 or 5 points. These finite checks give no guarantee between rates or at smaller lifts.</p>
<p>Across the 51 refitted rates the signed likelihood root averages 3,957 visitors per arm, versus 3,969 for the Bayesian rule. Most of the savings come from stopping early. Any implementation using the same count boundaries makes identical decisions.</p></section>
<div class="evidence"><a href="measurements/control-fit.csv">Fitted schedules</a> · <a href="measurements/control-check.csv">All base rates and lifts</a> · <a href="README.md#sequential-comparison">Methods and replay</a><p>Numerical integration in local WebAssembly. Rounded percentages may display as zero. Assumes stationary Bernoulli outcomes with one independent observation per visitor. No visitor data leaves the browser.</p></div>
