<div id="top" class="eyebrow"><a href="index.html">Experiments</a> / Native performance</div>
<h1>How 27 algorithms scale</h1>
<p class="lead">Select a study to compare recorded measurements across input sizes. Switch between ratios and absolute values, or choose a single comparison method.</p>
<p><a href="#s27">Bayesian workloads ↓</a>　<a href="#s68">Adaptive dispatch ↓</a>　<a href="split-test.html">Live A/B test ↗</a>　</p><p>The 87 grids include 19 adaptive comparisons. A ratio near 1× there means dispatch tracks the best fixed method at that size. Each chart divides the best eligible control by the featured method at each size. Read left to right as the input grows. Above the dashed line the featured method has lower time, cost or error. Each chart has its own logarithmic range.</p>
<div id="studies" aria-label="Studies"></div>
<article id="panel">
<div class="row"><small id="tag"></small><a href="#top">All 27 ↑</a></div>
<h2></h2><div id="source"></div><p id="desc"></p>
<label>Experiment　<select aria-label="Experiment" id="study"></select></label>
<p id="related" class="muted"></p><div class="row" id="stats"></div>
<div class="row"><div><button id="ratio">Speed ratio</button> <button id="time">Elapsed time</button></div>
<select aria-label="Comparison method" id="compare"></select></div>
<div id="chart"></div><div class="row" id="keys"></div><p id="hint"></p>
<div class="scroll"><table></table></div>
<details><summary>All methods and fitted exponents</summary><div class="scroll" id="fits"></div></details>
</article>
<div class="evidence"><small>Reading the evidence · <a href="measurements/scaling.json">Download all plotted values</a></small>
<p>Single-core Ryzen AI 9 HX 370. Timing dots are medians. Other panels report expected races, analytic RMSE, variance, adjusted cost or relaxation time. The best control can change with size. The selector also allows a fixed opponent. Each table names its units. Time whiskers span observed minima and maxima.</p>
<p>β is the least-squares slope of the log of the displayed metric against log size over the displayed grid. A value of 1 indicates linear growth over this range. Setup, cache effects and fallbacks affect the slope. The fit is descriptive and does not establish asymptotic complexity. Small differences near parity may be noise.</p>
<p>Library names identify code actually timed. Local implementations test competing algorithms on matched outputs. Coverage varies by task and does not establish a global state-of-the-art ranking. Orbit dual simplex and the adaptive moment variant are optional comparisons. Other panels include competing native variants.</p></div>
