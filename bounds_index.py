"""Generate bounds.html: algorithmic and complexity bound improvements in Working Notes.

Run it after index.html is built. Titles, abstracts and PDF pages come from there. The
mathematics is converted again only when the text in SECTIONS changes.
"""
from hashlib import sha256
from html import escape, unescape
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parent
SITE = 'https://tavisrudd.github.io/math-papers-summary/'
MACROS = (
    r'\newcommand{\Q}{\mathbb{Q}}' '\n'
    r'\newcommand{\R}{\mathbb{R}}' '\n'
    r'\newcommand{\C}{\mathbb{C}}' '\n'
    r'\newcommand{\Z}{\mathbb{Z}}' '\n'
    r'\newcommand{\E}{\mathbb{E}}' '\n'
    r'\newcommand{\Rborder}{\mathrm{R}^{\mathrm{border}}}' '\n'
)

# (section_id, section_title, rows)
# Each row: (row_id, chapters, problem_tex, kind_label, kind_tags, sota_tex, result_tex, delta_tex)
SECTIONS = [
    ('optimization', 'Optimization & SGD', [
        ('gd-variable-horizon', ['D59'],
         r'Randomized plain GD on $\mathcal{F}_L(\R^d)$, variable-horizon combs',
         'Worst-case UB', 'ub',
         r'$N^{-13/10}$ ($1.300$, 8-block; Zhang 2026)',
         r'$N^{-818/625}$ ($1.3088$, exact rational $LDL^\top$ 14-block comb; plus simultaneous gradient-norm upgrade for all B-PEP trees)',
         r'faster: $N^{-1.300} \to N^{-1.3088}$'),
        ('gd-strongly-convex', ['D59'],
         r'Restarted strongly convex plain GD (condition number $\kappa$)',
         'Worst-case UB', 'ub',
         r'$O(\kappa^{10/13}\log(1/\varepsilon))$ (Zhang 2026)',
         r'$O(\kappa^{625/818}\log(1/\varepsilon))$ ($0.7641$ vs. $0.7692$)',
         r'$\kappa^{0.769} \to \kappa^{0.764}$'),
        ('gd-det-horizon', ['D58', 'D59'],
         r'Strictly deterministic-horizon randomized GD on $\mathcal{F}_L(\R^d)$',
         'Worst-case UB', 'ub',
         r'$N^{-32/25}$ ($1.280$; Zhang 2026); $N^{-1.27742}$ (Grimmer--Shu--Wang 2026); det.\ silver $N^{-1.27155}$ (Altschuler--Parrilo 2025)',
         r'$N^{-1.28348}$ (Narayana, D58) and $N^{-257/200}$ ($1.285$, 4-block prefix-sharing, D59)',
         r'faster: $N^{-1.280} \to N^{-1.285}$'),
        ('gd-iid-lower', ['D58'],
         r'Universal i.i.d.\ and $B$-block-i.i.d.\ stepsize GD on $\mathcal{F}_L(\R)$',
         'Lower bound', 'lb',
         r'$N^{-2}$ quadratic barrier (Altschuler--Parrilo 2026); only inverse-arcsine refuted (Agrawal 2026)',
         r'Universal $\Omega(1/N)$ lower bound ($\ge \frac{7}{256N}$ i.i.d.; $\ge \Omega(\frac{1}{B^3 N})$ $B$-block-i.i.d.)',
         r'higher floor: $N^{-2} \to N^{-1}$'),
        ('gd-n1-n2-minimax', ['A87'],
         r'Randomized $N=1,2$ stepsize minimax on $\mathcal{F}_L(\R^d)$ ($\E\|\nabla f(x_N)\|^2$)',
         'Exact minimax', 'minimax ub',
         r'Det.\ Lemniscate $0.17157$ ($N=1$) and $0.05771$ ($N=2$) (Kim--Ryu--Das Gupta / Grimmer--Jo--Park 2026); GSW $N=1$ Game 1 unproved',
         r'Exact $N=1$ minimax $0.14987$ ($-12.65\%$ vs.\ Lemniscate) plus exact strongly convex $(\theta,q)$ surface; $N=2$ coin-flip $0.0568$ beating Lemniscate without momentum',
         r'$-12.65\%$ (exact)'),
        ('sgd-phase-transition', ['A88', 'A89'],
         r'Bounded-variance SGD ($\sigma^2 = c_0 N^{-2\alpha} L^2 D^2$)',
         'Phase transition', 'ub lb separation',
         r'Det.\ exponent $\min\{p,\frac{p+(2p-2)\alpha}{2p-1},\alpha+\frac{1}{2}\}$ ($p\approx 1.27155$, Bai--Zhou / D\textquotesingle Ambrosio 2026); randomization at $\sigma^2>0$ open (GSW 2026)',
         r'Exact transition at $\alpha_c=\frac{1}{2}$: universal pathwise resistance for $\alpha<\frac{1}{2}$ (and 1-capped HH); for $\alpha>\frac{1}{2}$, log-free $\beta_{\mathrm{Nar}}\approx 1.28348$ beats all det.\ predetermined schedules by $N^{\Omega(1)}$; strict separation on critical line $\alpha=\frac{1}{2}$',
         r'$N^{\Omega(1)}$ gain ($\alpha>\frac{1}{2}$)'),
    ]),
    ('sampling', 'Sampling, MCMC & Exact Simulation', [
        ('pairwise-comparisons', ['A38'],
         r'Exact sampling from passive random pairwise comparisons (gap $\lambda(Q)$, edge ratios $\le\varphi$)',
         'Worst-case UB + LB', 'ub lb',
         r'$O(\frac{n^2\log^2 n}{\lambda(Q)}\log\frac{1}{\delta})$ ($\widetilde{O}(n/\lambda)$ flat); tightness and any LB open (Fotakis--Kalavasis--Tzamos 2023)',
         r'$O(\frac{\varphi^2\log^2 n}{\lambda(Q)})$ mean (removes $n^2$ factor, $O(N^4)$ time) plus first general $\Omega(1/\lambda(Q))$ lower bound',
         r'$\div\, n^2$ + 1st LB'),
        ('uniform-pairs', ['A37', 'A82'],
         r'Exact sampling from uniform random pairs (ratio $\le\Phi$) and active duels',
         'Exact minimax', 'minimax ub lb',
         r'$\widetilde{O}(n^2)$ for flat targets only (FKT 2023); no uniform-in-weights active bound',
         r'Exact $(n-1)^2$ pairs ($\binom{n}{2}$ duels) for all weights (A37); exact minimax $\Theta(na\log(1+n/a))$ with $a=\min(\Phi,n)$ (A82); active $O(m\log m)$ vs.\ $\Omega(m)$ (A37)',
         r'exact $\Theta(na\log(1+\frac{n}{a}))$'),
        ('simulated-tempering', ['A26'],
         r'Continuous-time simulated tempering for any real analytic loss on a compact manifold',
         'Worst-case UB + LB', 'ub lb',
         r'$O((\log n)^5)$ general discrete decomposition (Woodard--Schmidler--Huber 2009); $n^{O(1)}$ PT (Rudzis 2026); $O(n^{11})$--$O(n^{12})$ torus (Son 2026)',
         r'Matching $\Theta((\log n)^2)$ relaxation time (balanced weights, no nondegeneracy needed)',
         r'$\log^5 n \to \log^2 n$'),
        ('ais-physical-time', ['A28'],
         r'Annealed Importance Sampling (AIS) total physical time',
         'Worst-case UB + LB', 'ub lb',
         r'$O(n^2)$ for comparable-mass nondegenerate wells (Agarwal et al.\ 2026; Son 2026)',
         r'$O((\log n)^2)$ (exponential improvement) for nondegenerate submanifolds with matching $\Omega((\log n)^2/\log V)$ LB; $O(n)$ for every real analytic loss; tight $\Theta(n^{1-2/k})$ for order-$k$ zeros',
         r'$n^2 \to \log^2 n$ (exp)'),
        ('exact-atlas-coins', ['A30'],
         r'Exact sampling of $\mu_n \propto e^{-nK}\rho$ (certified atlas) and coin-toss oracle',
         'UB + instance-opt LB', 'ub lb minimax',
         r'Tropical rejection degrades exponentially in $n$ (Borinsky et al.\ 2023); no atomless coin-toss LB',
         r"$O(1)$ expected proposals uniformly in $n$ ($O(\log n)$ for entire path $0\le n'\le n$); instance-optimal coin-toss LB matched by rejection sampling at every $[0,1]$-loss",
         r'$\exp(n) \to O(1)$'),
        ('verdict-by-races', ['A32'],
         r'Exact 2-hypothesis posterior draw by single-observation races ($N$ observations)',
         'Mean UB + LB', 'ub lb',
         r'$N^2$ races via recursive merging (Stumpf-F\'etizon--Gon\c{c}alves 2026)',
         r'$O(N)$ for i.i.d.\ data via one pilot race per site; universal matching $\Theta(\min(N^2, N/\Delta))$',
         r'$N^2 \to O(N)$'),
        ('short-reversible-chains', ['A33'],
         r'$N$ parallel short reversible Markov chains (length $T$, gap $g$)',
         'Exact minimax', 'minimax ub lb',
         r'Burn-in averaging needs $T \ge \frac{\log N}{2g}$ for $R=N^{-1/2+o(1)}$ (Glynn--Heidelberger 1991; Rudolf 2012)',
         r'Signed weights cut length to $\frac{\log N}{\pi g}$ (factor $2/\pi$, beating $N$ exact draws); exact black-box minimax ``disc law\textquotesingle\textquotesingle{} plus fixed-$T$ floor $\Omega(e^{-2T\sqrt{g}})$ vs.\ $\Omega(e^{-2Tg})$ non-reversible',
         r'$\times\,\frac{2}{\pi}$ length ($-36\%$)'),
        ('bernoulli-die-factory', ['B22'],
         r'Bernoulli / $K$-face die factory uniform exponential tail rate on closed $[0,1]$ or $\Delta$',
         'Exact optimal rate', 'minimax',
         r'Only interior $[a,b]\subset(0,1)$ solved; boundary $0,1$ open (Nacu--Peres 2005; Long 2026)',
         r'Exact optimal uniform rate $\rho=1/s^*$ (largest holomorphic domain $E_s$) on closed $[0,1]$ and $\Delta$',
         r'open $\to$ exact $1/s^*$'),
        ('heat-score-flow', ['H18'],
         r'Normalized heat-score transport flow on $\mathbb{T}^d$ worst-case energy decay',
         'Tightening', 'tightening ub lb',
         r'$O(1/t)$ for MMD gradient flow under Sobolev bound (Arbel et al.\ 2019)',
         r'Tight worst-case $\Theta(1/(t\log t))$ (with exact leading constant on $\mathbb{T}^1$)',
         r'$\frac{1}{t} \to \frac{1}{t\log t}$'),
    ]),
    ('testing', 'Testing, Simulation & Source Identification', [
        ('prefix-simulation', ['A123'],
         r'Simulating an infinite record from $n$ letters for any family on a common finite alphabet. Lower exponential rates of minimax total variation error with prefix preserved ($P$) or free ($D$)',
         'Exact rates', 'minimax tightening',
         r'$P\le D$ by relaxing the prefix constraint',
         r'$P\le D\le C\le 2P$, where $C$ is the lower decay rate of worst finite-prior next-letter parameter information given the prefix. Two laws realize every triple. For stationary pairs with $0<P<\infty$, exactly $D=2P$ is excluded',
         r'At most twice the exponent'),
        ('component-packing', ['Z5', 'A124'],
         r'Counting distinct ergodic components of stationary sources on $a\ge2$ letters of real Hankel rank at most $r$, given full-path simulation from $n$ letters with uniform total variation error $O(e^{-cn})$, $c>0$',
         'Upper bound', 'ub tightening',
         r'Z5 gives $r\binom{2D}{D}$ for $D=a^L$, $L=2r^2\lceil\log(32r^2)/c\rceil$',
         r'$O_{a,r}((L\log(2L))^{(a-1)r^2})$ by packing representatives with nonproportional weight functions at total variation gap $1/2$',
         r'Doubly exponential to polynomial in $L$'),
        ('positive-source-packing', ['A124'],
         r'Packing stationary laws on $a\ge2$ letters of real Hankel rank $s$ at length-$L$ total variation gap $1/2$. Write $d=(a-1)s^2$',
         'Sharp power', 'ub lb minimax',
         r'$O_{a,s}((L\log(2L))^d)$ over the full rank stratum (A124)',
         r'$O_{\mathcal K}(L^{d/2})$ on a compact family $\mathcal K$ where each law has a finite strictly positive hidden presentation after some disjoint blocking. Some such families attain this order',
         r'Power $d\to d/2$ under positivity'),
        ('finite-rank-testing', ['Z5', 'A126'],
         r'Optimal equal-prior error $e_n$ for two stationary laws of finite real Hankel rank on a common finite alphabet. Let $e_\infty$ be half their common ergodic mass',
         'Exact exponent', 'minimax tightening',
         r'Z5 gives $e_n-e_\infty=O(e^{-cn})$ for some $c>0$',
         r'The excess is zero eventually or $\exp(-nE+O(\log n))$. $E$ is the minimum overlap exponent across pairs of components with opposite weight differences. With such pairs, eventual equality can be tested at the largest opposing rank product',
         r'Exponential bound to polynomial precision'),
        ('hidden-overlap', ['A125'],
         r'Finite hidden Markov laws on a common finite alphabet, positive initial distributions and a cycle in the joint graph. Normalized log overlap $n^{-1}\log\sum_w\min_i e^{nb_i}P_i(w)$ over length-$n$ words',
         'Uniform precision', 'tightening ub',
         r'One global Chernoff tilt gives an upper bound on the limiting log overlap and can be strict',
         r'Optimizing the tilt separately on each chain of joint communicating classes and taking the largest value gives the exact limit. The finite-length error is $O(\log(2n)/n)$ uniformly over all real shifts $b_i$',
         r'One-sided bound to exact rate'),
        ('reversal-bit', ['Z5'],
         r'Reconstructing $n$ letters from any randomized bit under a stationary ergodic finite-alphabet law of finite real Hankel rank and its distinct reversal. Minimax total variation error $\eta$ versus minimax testing error $r$ from the bit',
         'Tight lower bound', 'lb tightening',
         r'Test and resample gives $\eta\le r$',
         r'If the two laws share a word at every length, $\eta\ge(1-e^{-cn})r$ for some $c>0$ uniformly over bits for large $n$. With disjoint supports, $\eta=r$ from that length on',
         r'Exponentially small relative gap'),
        ('rotation-testing', ['A90'],
         r'Equal-prior reversal testing for a dense rotation of a compact metrizable abelian group with uniform phase. A finite Borel partition with null boundaries selects conditionally independent observations from fixed probability rows',
         'Exact exponent', 'minimax tightening',
         r'Order-$1/2$ affinity bounds error from above up to a constant factor',
         r'The optimal error exponent equals the affinity exponent. Minimize the mean negative log affinity of the rows at $x$ and $a-x$ over reflections $x\mapsto a-x$, including infinite costs',
         r'Exact exponent by reflection minimization'),
        ('rank-two-packing', ['A124'],
         r'Packing stationary laws on $a\ge2$ letters of real Hankel rank two at length-$L$ total variation gap $1/2$',
         'Sharp power', 'ub lb minimax',
         r'$O_a((L\log(2L))^{4(a-1)})$ from the general rank bound',
         r'$\Theta_a(L^{2(a-1)})$ over the full rank-two class. More generally, at rank $s$ and gap $0<\eta\le1$, nonnegative presentations of uniformly bounded size and disjoint block length give $O((\sqrt L/\eta)^{(a-1)s^2})$ even with zero entries',
         r'Sharp rank-two power without positivity'),
        ('hidden-spectral', ['A125'],
         r'Approximating the limiting normalized log overlap under exponential shifts for finite hidden Markov laws with positive initial distributions on a common finite alphabet. Let $d$ be the largest cyclic component size in the joint graph, assumed to have a cycle',
         'Sharp width', 'ub tightening',
         r'At block length $n$, maximum-entry bounds include a penalty depending on the smallest positive transition weight',
         r'Spectral radii give intervals of width at most $(\log d)/n$ uniformly in the shifts. The bound is sharp and intervals nest along multiples of the block length',
         r'Transition-independent width'),
        ('tilt-recovery', ['A126', 'A127'],
         r'Stationary laws of finite real Hankel rank on a common finite alphabet with a common word at every length. Normalized log sums of weighted geometric means over common words',
         'Uniform precision', 'ub tightening',
         r'A126 gives $O(\log(2n)/n)$ convergence for normalized log sums of minima with arbitrary exponential shifts',
         r'The entire shifted limit function determines all geometric rates with the same order of convergence uniformly over the closed tilt simplex, including zero weights on the fixed support',
         r'Uniform recovery up to the boundary'),
        ('tensor-recovery', ['A127'],
         r'Recovering the limiting hypograph of normalized log counts of words meeting simultaneous normalized log norm thresholds for complex square matrix families on a finite alphabet $\Sigma$ with a common nonzero word at every length',
         'Exact minimax', 'ub lb minimax',
         r'The outer approximation from order $K\ge1$ alone has sharp sup-norm Hausdorff error $(\log|\Sigma|)/K$',
         r'Given precisely the capped minimum pressures at all thresholds and integer tensor orders $1$ through $K$, minimax error is $(\log|\Sigma|)/(2K)$, even in dimension two. Order $K$ alone determines every lower order. Centering its approximation suffices',
         r'Half the outer error is optimal'),
        ('reversal-states', ['A125'],
         r'Testing a stationary irreducible finite machine against ordinary reversal with equal priors, positive probability of every letter in every state and permutation updates',
         'Sharp threshold', 'lb ub separation',
         r'For affinity exponent $A$ and optimal error exponent $E$, the classical affinity inequalities give $A\le E\le 2A$',
         r'At most five states force $E=A$. Six states suffice for $E>A$ and for $E/A$ arbitrarily close to two, even with a primitive chain',
         r'Six states necessary and sufficient for a gap'),
        ('reversal-cuts', ['A114'],
         r'How many thresholds of a measurable real signal distinguish forward and reverse word laws for a dense translation of the $d$-torus with uniform phase? Assume no reflection preserves the signal almost everywhere',
         'Sharp count', 'ub lb minimax',
         r'One threshold can fail at every level even on the circle when all superlevel sets are arcs',
         r'$d+1$ suffice and can be necessary even for smooth signals. For real analytic signals two suffice in every dimension',
         r'Sharp $d+1$, analytic upper bound $2$'),
        ('reversal-lag', ['A94', 'A95', 'A96'],
         r'Attaining equal-prior reversal error $\sim r(n)$ and relative entropy at most $\lambda(n)+o(1)$ nats, $\lambda=-\log r$, through some fixed strictly positive finite memoryless channel with a stationary finite-alphabet input',
         'Exact criterion', 'separation minimax',
         r'For positive, eventually nonincreasing and discretely convex $r$, A95 gives a lag test when $\lambda(n)\ge(\log n)^2$ eventually',
         r'For the same shape with $r(n)=O(n^{-\alpha})$, $\alpha>0$, existence is equivalent to $m=n-\lfloor\lambda(n)\rfloor>0$ eventually and $\lambda(n)-\lambda(m)\to0$. For $r(n)=e^{-n^a}$, $a>0$, this means $a<1/2$',
         r'Extends to polynomial decay'),
    ]),
    ('scans', 'Circular Scans, Quadrature & Conditional Sampling', [
        ('scan-error', ['A103', 'A104'],
         r'$M$ independent uniform circle points. Probability that fewer deletions than the minimum open $1/n$-turn count destroy nonnegative trigonometric quadrature through degree $n-1$, $n\ge3$',
         'Sharp order', 'ub lb tightening',
         r'$O(n^3/M)$ (Rudd, Theorem 8.1 cited in A103)',
         r'$\Theta(n/M)$ for $M\ge K n^2\log M$ with absolute $K$ and large $M$. At fixed $n$ the probability is $2\pi\cot(\pi/n)/M+O_n(M^{-3/2})$',
         r'$n^3/M\to n/M$ in the dense regime'),
        ('scan-deletions', ['A98'],
         r'Certifying nonnegative quadrature through degree $n-1$ after every deletion of at most $h$ of $M$ independent uniform circle points for an integer $h$ as $n\to\infty$. Put $\lambda=M/n>h\ge0$, $\delta=1-h/\lambda$',
         'Sharp threshold', 'separation',
         r'A surviving gap longer than $1/n$ turn rules out quadrature. The converse can fail',
         r'If $\lambda\delta^2\to\infty$ and $M\delta\Pr(\mathrm{Poisson}(\lambda)=h)=\Theta(1)$, the gap test works simultaneously with high probability exactly for $h=o((\log n)^2)$',
         r'Sharp budget scale $(\log n)^2$'),
        ('conditional-redraw', ['A100', 'A120'],
         r'Exact conditional block redraw for $M$ independent uniform circle points given cubic deletion excess at least fixed $k\ge1$ (A100), with third moment cap $0<c=c_M<1$ and $M\arccos((\sqrt{c^2+8}+c)/4)/(2\pi)=\Theta(\log M)$',
         'Mean cost', 'ub',
         r'A100 gives the limiting signs and relative spacings of the crossing block',
         r'Including the span gives an exact redraw at fixed exterior. The mean over active observations is $1+o(1)$ proposals including success, excluding the cost of sampling the exterior',
         r'Asymptotically one proposal'),
    ]),
    ('streaming', 'Streaming, Memory, Rounding & Sketching', [
        ('streaming-products-sum', ['A34', 'B3'],
         r'1-pass streaming products of $n$ $b$-bit probabilities ($\mathrm{APP}_\varepsilon$) and real summation',
         'Lower bound + separation', 'lb separation',
         r'Det.\ UB $2\log_2 n+\log_2 b+\log_2(1/\varepsilon)$ (Alur et al.\ 2020) vs.\ LB $\log_2 n+\log_2 b+\log_2(1/\varepsilon)$ (Lohrey et al.\ 2025; $\log_2 n$-bit gap)',
         r'Closes gap: det.\ $2\log_2 n+\log_2 b+\log_2(1/\varepsilon)\pm O(1)$, rand.\ $\frac{3}{2}\log_2 n+\log_2 b+\log_2(1/\varepsilon)\pm O(1)$ ($\frac{1}{2}\log_2 n$ separation); real sum width $\Theta(N^2/\delta)$ det.\ vs.\ $\Theta(N^{3/2}/\delta)$ rand.',
         r'closes $\log n$ gap'),
        ('streaming-matching', ['B14'],
         r'1-pass $O(1)$-per-vertex streaming random matching (endpoint shares $x,y$)',
         'UB + Pareto-optimal', 'ub minimax',
         r'$\frac{xy}{x+y-xy}$ (Bansal--Harris 2023); $\frac{\min(x,y)}{1+\min(x,y)}$ (Kelly--Postle 2024)',
         r'$\frac{xy(2-x-y)}{1-xy}$ (beats Bansal--Harris whenever $x+y>1$), proven Pareto-maximal across all finite graphs',
         r'Pareto-max ($x+y>1$)'),
        ('finite-state-rounding', ['B60', 'G28'],
         r'Online finite-state rounding and 1-bit prime-block streaming recovery',
         'Exact minimax + separation', 'minimax separation',
         r'Unquantized state in $\Sigma\Delta$ (Daubechies--DeVore 2003); no finite-state minimax cost',
         r'Exact minimax cost $D(1+\sum 1/S_t)$ (B60); exponential separation $\Omega(T)$ det.\ bits (B60) vs.\ $O(\log\log T)$ rand.\ bits (G28) on prime-profile weights',
         r'$\Omega(T)$ vs.\ $\log\log T$'),
        ('lattice-rounding-batches', ['B1'],
         r'Non-adaptive lattice rounding and $r$-round adaptive parallel batches',
         'Exact floor + subcase', 'minimax lb',
         r'Naive grids on $A_2$ stall at $\Omega(1/n)$; no all-dim $M_\Lambda/n^2$ or parallel-batch floor',
         r'Exact $\ge M_\Lambda/n^2$ (equality iff orthogonal); $O_d(1/n^2)$ on $A_d$; exact adaptive floor $1/(12P^2)$ ($r=n-1$ rounds match sequential $r=n$)',
         r'$1/n \to 1/n^2$ ($A_d$)'),
        ('parity-window-memory', ['B41'],
         r'Stationary finite-Markov-chain memory for $k$-window parity bias $Q_{k,t}$',
         'Tightening', 'tightening ub lb',
         r'$(k-1)\log 2$ (Ryabko 2015)',
         r'Tight $k J(u)+\Theta_u(k^{1/3})$ for both state entropy and $\log N$',
         r'$k\log 2 \to kJ + k^{1/3}$'),
    ]),
    ('coresets', 'Coresets, Compression, Attention & Approximation', [
        ('attention-coresets', ['H15', 'H19'],
         r'Fixed-dim positively reweighted coresets for $q$-dim softmax/Gaussian attention ($D_n=\dim P_{\le n}$)',
         'Tightening + LB', 'tightening lb',
         r'$(q+1)D_n$ rows (He--Yu 2026); no matching lower bound',
         r'Tight $q D_n$ at one scale (saves $D_n$, H15); tight $2(q+1)D_n$-scaling at $\ge 2$ scales showing the $q\to q+1$ jump is unavoidable (H19)',
         r'$(q+1)D_n \to qD_n$'),
        ('ising-joint-compression', ['H26', 'Z2'],
         r'Joint Ising log-partition compression ($V$-vertex bounded-degree) and general softmax coresets',
         'Worst-case UB + LB', 'ub lb',
         r'Exact Ising density of states $\Theta(V^2)$ cells (Ren--Eubank--Nath 2016); unweighted softmax coreset $O_d(e^B/\epsilon)$ (Cohen 2026)',
         r'Tight $\Theta(V)$ Ising compression (even against signed sums, Z2); general positive subset $O_d(q(BR/\epsilon)^{d/2})$ (exponential-to-polynomial in $B$, H26)',
         r'$V^2 \to V$; $e^B \to \mathrm{poly}(B)$'),
        ('lee-yang-rational', ['B49'],
         r'1D Ising free energy near Lee--Yang edge $r_{\mathrm{LY}}\to 0$ and dual log-partition compression',
         'Exp. UB + tightening', 'ub tightening lb',
         r'Polynomial degree $r_{\mathrm{LY}}^{-1}\log(1/\epsilon)$ (Barvinok 2016; Liu--Sinclair--Srivastava 2019); $d$-dim TV LB $(\sqrt{2}/(d\pi))^d$ (Ma--Wu--Yang 2025)',
         r'Conformal rational degree $\frac{2}{\pi^2}\log(\frac{4\sinh H}{r_{\mathrm{LY}}})\log(1/\epsilon)$ (exponentially better in $1/r_{\mathrm{LY}}$); sharper $d$-dim LB constant and explicit 1D $L^\infty$ constants $[0.450, 2.778]\sqrt{A\log(1/\delta)}$',
         r'$r_{\mathrm{LY}}^{-1} \to \log r_{\mathrm{LY}}^{-1}$'),
        ('mixture-coreset-streaming', ['A31', 'B10', 'B11'],
         r'Mixture log-likelihood coreset size and turnstile streaming bit complexity',
         'Exact asymptotic + separation', 'minimax separation',
         r'$O_P((\log N)^2)$ UB without sharp constants or LBs (Zhang 2026)',
         r'Exact worst-case $\frac{C}{2}\log(N/\delta)$ (free) vs.\ $C\log(N/\delta)$ (subset, A31); exact 1D phase-space integral (B10); turnstile sketch plus strict 3-way separation $\text{offline} < \text{rand 1-pass} < \text{det 1-pass}$ (B11)',
         r'exact const + 3-way sep.'),
        ('heat-scale-counts', ['F22'],
         r'Exponential sums for $\lambda^{-\alpha}$ on $[1,\Lambda]$ to relative error $\varepsilon$ ($A=\log\Lambda, L=\log\frac{1}{\varepsilon}$)',
         'Tightening', 'tightening ub lb',
         r'UB $\frac{A}{\pi^2}(L+\alpha\log L+O(1))$ (Braess--Hackbusch 2026); LB only for $\alpha=1$ (Moussa 2020)',
         r'Exact $A/h_C+O(1)$ with $\pi^2/h_C = L+(\alpha-\frac{1}{2})\log L+B_\alpha+o(1)$ (improves $\log L$ term by $-\frac{1}{2}\log L$; matches signed-sum LB)',
         r'$-\frac{1}{2}\log L$ + exact LB'),
        ('bilateral-laplace', ['F4'],
         r'$m$-term real exponential sums vs.\ rank-$m$ approximation of bilateral Laplace transforms',
         'Exact separation', 'separation lb',
         r'One-sided UBs (Braess--Hackbusch 2026); no bilateral separation',
         r'Tight $\Theta(\sqrt{m}\,e^{-2mV})$ vs.\ $\Theta(e^{-2mV})$ (exact $\Theta(\sqrt{m})$ penalty)',
         r'exact $\sqrt{m}$ gap'),
    ]),
    ('circuits', 'Circuits, Rigidity, SDP & Conic Relaxations', [
        ('kronecker-border-rigidity', ['B65'],
         r'Linear-rank border rigidity and binary linear-circuit size of mixed-order Kronecker products and polar $P_k$',
         'Lower bound + UB', 'lb ub',
         r'Fixed-$d$ circuit dichotomy only; border rigidity of non-monomial powers (incl.\ $P_k$) and mixed-order open (Tomar 2026)',
         r'Resolves both: $\Rborder(\beta_D N) \ge \eta_D N 2^{c_D\sqrt{r}}$ ($\ge \eta N 2^{0.002\sqrt{k}}$ for $P_k$) and $\Omega_D(N\sqrt{r}) \le C_K \le O_{\varepsilon,D}(N r^{1/2+\varepsilon})$ ($\Theta_D(N\sqrt{r})$ in char 0)',
         r'resolves 2 open probs'),
        ('clifford-circuits', ['B66'],
         r'Classical binary complex linear-circuit complexity of abelian Clifford unitaries $U\in\mathrm{Cliff}(A)$',
         'Exact order', 'ub lb',
         r'Batched abelian DFTs only (OpenAI / Alman 2026); no classical linear-circuit bound for Cliffords',
         r'Exact $\Theta(N\sqrt{\log_2 M_B})$ with universal constants plus joint rank/sparse border robustness',
         r'exact $\Theta(N\sqrt{\log M_B})$'),
        ('symmetric-grothendieck', ['D47'],
         r'Real symmetric Grothendieck constant $K_\gamma^\R$ and SDP integrality gap $\alpha$',
         'Exact constant', 'tightening minimax',
         r'$K_\gamma^\R\le \sinh(\pi/2)\approx 2.3013$ (Friedland--Lim 2020); $\alpha\le \frac{\pi-2}{4-\pi}\approx 1.3299$ (Nesterov 1998)',
         r'Exact $K_\gamma^\R = \pi-1\approx 2.1416$ and exact $\alpha = \frac{\pi}{2}-1\approx 0.5708$ ($2.33\times$ tighter SDP gap)',
         r'$2.33\times$ tighter (exact)'),
        ('lovasz-triangle-c4-free', ['D50'],
         r'Lov\'asz $\vartheta(\bar{G})$ for triangle-free and $C_4$-free $n$-vertex graphs',
         'Tightening', 'tightening ub',
         r'Triangle-free $\le 1+(n-1)^{1/3}$ (Alon--Kahale 1998) / $2^{2/3}n^{1/3}$ (Kashin--Konyagin 1981); $C_4$-free $\le 24n^{1/4}$ (Balla--Letzter--Sudakov 2020)',
         r'Triangle-free $<4^{-1/3}n^{1/3}+1$ ($1.59\times$--$2.52\times$ tighter, SRG equality); $C_4$-free $\le(\sqrt{2}+o(1))n^{1/4}$ ($17\times$ tighter, within $\sqrt{2}$ of LB); girth $\ge 5$: $(1+o(1))n^{1/4}$',
         r'$17\times$ ($C_4$); $1.6\times$ ($C_3$)'),
        ('parrilo-sos-hierarchy', ['D44', 'H23'],
         r'Parrilo SOS / copositive hierarchy separations and imbalance degree complexity',
         'Separation + degree', 'separation lb',
         r'$U_{\mathrm{SDP}}<U_{\mathrm{CP}}^\Delta$ only on deg $\ge 35$ Ramanujan graphs (Zhou / Tomar 2026); no SOS degree in imbalance $K$ (A72)',
         r'First quadruple strict separation $U_{\mathrm{SDP}}<U_{\mathrm{P1}}<U_{\mathrm{CP}}^\Delta<U_{\mathrm{CP}}$ on $\overline{G_{27}}$ (D44); exact $\Theta(\sqrt{K})$ SOS level threshold (H23)',
         r'1st 4-way sep; $\Theta(\sqrt{K})$'),
    ]),
    ('distributed', 'Local / Distributed Algorithms, Communication & Nonlocal Games', [
        ('scan-privacy', ['A121'],
         r'Distinguishing two joint inputs from independent copies with the same marginals. Countable transcripts with coordinate privacy budgets $\epsilon_i>0$, $u_i=\tanh(\epsilon_i/2)$. One input is countable discrete',
         'Sharp contraction', 'ub lb separation',
         r'Unrestricted private channels retain at most $\min(u_1,u_2)$ of the total variation distance, attained by randomized response to a joint test',
         r'Local channels with factored transcript probabilities retain at most $u_1u_2$. In the conditioned circular scan regime of A121, one randomized bit per observer attains this fraction to first order',
         r'Minimum to product under locality'),
        ('bell-violations', ['D36'],
         r'Two-party no-signalling Bell violations ($S\times S$ settings) and nonlocal game ratio $w_{\mathrm{NS}}/w_{\mathrm{L}}$',
         'Tightening + exact', 'tightening minimax',
         r'$\Lambda_{S,S}\le 2S-1$ (Degorre et al.\ 2011; Loubenets 2012); $DS/\log S \le w_{\mathrm{NS}}/w_{\mathrm{L}}\le S$ (Amr--Palazuelos--Villanueva 2020)',
         r'$S-\frac{S-1}{2S-1}\le \Lambda_{S,S}\le S$ (halves $2S-1$); exact $w_{\mathrm{NS}}/w_{\mathrm{L}}=\frac{S^2}{2S-1}$ (general: fractional arboricity $\alpha(E)$)',
         r'$2S-1 \to S$; exact game'),
        ('marginal-gluing', ['D43', 'D45'],
         r'Marginal gluing (Sherali--Adams negative mass) for $k$-subsets / $m$ views',
         'Tightening', 'tightening ub lb',
         r'$O(n^k)$ for $k$-subsets (Gladkov--Kolesnikov--Zimin 2022); $2^{m-1}-1$ for $m$ views (Kellerer 1964)',
         r'Tight $\Theta_k(n^{k-1})$ (D43) and tight $\Theta_k(m^{1-1/k})$ (exact $\sqrt{m/2}$ leading constant for $k=2$, D45)',
         r'$n^k \to n^{k-1}$; $2^m \to m^{1-1/k}$'),
        ('local-uniform-colouring', ['D8', 'D55'],
         r'0-round local uniform vertex and edge colouring on $d$-regular graphs',
         'Exact complexity', 'minimax ub lb',
         r'Non-uniform $2d+2$ colours (Hoyrup 2026); no exact uniform-marginal palette or state bounds',
         r'Exact $2^d$ vertex colours on finite $d$-regular graphs, dropping exponentially to $(1+o(1))d^2/\ln d$ on $d$-regular trees (D8); exact $d$ states/vertex for uniform $d^2$-edge-colouring (D55)',
         r'exact $2^d$; trees $\sim d^2/\ln d$'),
        ('bayesian-disagreement', ['C24'],
         r'Bayesian agreement dialogue length (two agents, $n$ states)',
         'Exact worst-case', 'minimax ub lb',
         r'$\le 2n$ steps / $a+b$ (Geanakoplos--Polemarchakis 1982; Crescenzi 2022); trivial $n-1$',
         r'Exact $n-2$ (all priors), $\lceil n/2\rceil$ (uniform prior), $\min(a+b-2, 2a-1)$ (cell counts)',
         r'$2n \to \lceil n/2\rceil$ (unif.)'),
        ('noninteractive-agreement', ['B28', 'B36'],
         r'Non-interactive agreement ($v$ sources, $t$-subset observers, $N$ uniform outcomes)',
         'Exp. tightening', 'tightening ub lb',
         r'Finner/Wang UB $N^{1-v/t}$; $t=2, N>2$ fixed-law order open (Bal--Cutler--Pebody 2025)',
         r'Tight general-law $B(q)$ up to $(W/m)^W$ (B28); exponential improvement over $N^{1-v/2}$ for $v>\sqrt{N}+1$ and exact $\Theta_{q,t}(N^{-v}v^{(t-1)(N-1)/2})$ resolving BCP 2025 (B36)',
         r'exp.\ tighter + exact'),
    ]),
    ('mechanisms', 'Mechanisms, Databases, Queries, Graphs & Conformal Prediction', [
        ('refreshed-sample-prices', ['C20'],
         r'Online multi-good unit-demand allocation with $m-1$ sample buyers (random order)',
         'Competitive ratio + LB', 'ub lb',
         r'$1-1/e$ only for 1 good (Correa et al.\ 2019) or known law (Ehsani et al.\ 2024); $1/e$ without samples (Kesselheim et al.\ 2013)',
         r'Refreshed VCG prices achieve $\ge 1-1/e$ welfare and VCG revenue for arbitrary supplies (exact $1-(1-1/m)^m$ for unit supply $m\ge n$); static VCG sample prices get no constant factor',
         r'1 good $\to$ all goods'),
        ('approximate-joins', ['E19'],
         r'Spurious tuples $\sigma$ in approximate acyclic database joins ($N$ rows, CMI loss $J$)',
         'Exact UB + exponent', 'ub minimax',
         r'Only LB $J\le\log(1+\sigma/N)$; UB posed as open problem (Kenig--Weinberger PODS 2023)',
         r'Exact 2-bag UB (attained by double stars) plus exact multi-bag exponent $\Theta_m(N^m(j/\log(1/j))^\mu)$ (matching number / min vertex cover)',
         r'open UB $\to$ exact'),
        ('local-fractional-edge-colouring', ['E18'],
         r'Local fractional edge colouring of multigraphs (degrees $D,\delta$, multiplicity $\mu$)',
         'Unified UB', 'ub tightening',
         r'Separate local Vizing $\frac{1}{D+\mu}$ and local Shannon $\frac{2}{3D}$ (Kelly--Postle 2024)',
         r'Single random matching gives $(D+\min(\mu, D-\mu, 2\mu(1-\mu/\delta)))^{-1}$, simultaneously beating both',
         r'beats Vizing & Shannon'),
        ('cross-conformal-cvplus', ['A56'],
         r'$K$-fold cross-conformal and CV+ marginal miscoverage (exchangeable data, level $\alpha$)',
         'Tightening', 'tightening ub',
         r'$2\alpha + O(\min(\frac{1}{m}, \frac{1}{K}))$ (Barber et al.\ 2021; Angelopoulos et al.\ 2026); correction removed only for $K=2$ or $m\le 2$ (Yi 2026)',
         r'Strictly $<2\alpha$ ($\le \frac{2\ell}{n+2}$) with zero additive correction for all $K$, unequal folds, and averaged splits; answers Yi 2026',
         r'drops $+O(1/K)$ term'),
        ('best-of-k-scores', ['A57', 'A79'],
         r'Post-calibration selection among $k$ conformal scores on $m$ i.i.d.\ points',
         'Tightening + exact', 'tightening minimax',
         r'Factor $k$ Bonferroni (tight for exchangeable); $O(\sqrt{\log k / m})$ additive (Yang--Kuchibhotla 2025)',
         r'Sharp multiplicative factor $H_k = 1+\frac{1}{2}+\dots+\frac{1}{k}$ (approached at $j=1$) plus exact second-order deficit $\sim \frac{k(k-1)}{4(k-2)}(1-\frac{2}{k})^{m+1}$',
         r'$k \to H_k$ ($\approx \ln k$)'),
        ('unitary-determinant-queries', ['B58'],
         r'Queries to $|\det(I-zU)|^2$ to recover spectrum of $n\times n$ unitary $U$',
         'Exact query complexity', 'minimax ub lb',
         r'$2n+1$ fixed, $n+2$ adaptive for real degree-$n$ polynomials (Przyby\l ek--Siedlecki 2019)',
         r'Exact $2n$ fixed, $n+1$ det.\ adaptive, $\lfloor 3n/2\rfloor$ noisy det.\ adaptive ($n\ge 4$), $n+1$ noisy randomized',
         r'$-1$ fixed & adaptive'),
        ('weyl-sampling-divergence', ['B62', 'Z4'],
         r'1-bit Weyl sampling test frequency and divergence-constrained sample complexity',
         'Tightening + rates', 'tightening minimax',
         r'Naive frequency $O(n^4)$; only extreme rates $n^{13/2}$ (indep.) and $n^6$ (free) known (Rudd 2026)',
         r'Frequency $O(n^2)$ (B62); exact intermediate rates $\Theta(n^{25/4})$ ($\chi^2$ budget) and $\Theta(n^6\log n)$ (MI budget) (Z4)',
         r'$n^4 \to n^2$; exact rates'),
        ('linear-junta-locality', ['E4'],
         r'Property-testing locality of linear $l$-juntas ($f:V\to S$)',
         'Tightening', 'tightening minimax',
         r'Finite locality with no effective bound (Bhattacharyya et al.\ STOC 2013)',
         r'Exact tight locality $l+1$ over any division ring',
         r'ineffective $\to l+1$'),
        ('cyclotomic-ghosts', ['F24'],
         r'Minimum support of cyclotomic discrete-tomography ghosts on $\Z/n\Z$',
         'Tightening LB', 'lb tightening',
         r'Uncertainty bound $n/\varphi(n)$ (Meshulam 2006)',
         r'Sharp $2^{\omega(n)}$ (and density $2^{\omega(n)}/n$ on $\Z$) plus binary-ghost decidability',
         r'higher floor: $n/\varphi(n) \to 2^{\omega(n)}$'),
    ]),
]


def load_chapter_catalog():
    """Map chapter code (e.g. 'A38', 'Z4') -> the metadata and PDF link of its entry in index.html."""
    catalog = {}
    for tag in re.findall(r'<a class="row" [^>]*>', (ROOT / 'index.html').read_text(encoding='utf-8')):
        entry = {key.removeprefix('data-'): unescape(value) for key, value in re.findall(r'([\w-]+)="([^"]*)"', tag)}
        catalog[entry['code']] = entry
    return json.loads((ROOT / 'volume.json').read_text(encoding='utf-8')), catalog


def check_codes(old, catalog):
    """Codes are positions in a part. Stop if one that a row cites now names another chapter."""
    moved = []
    for row_id, row in re.findall(r'<tr id="([^"]+)" data-kind=(.*?)</tr>', old, re.S):
        cited = {code for _, _, rows in SECTIONS for r in rows if r[0] == row_id for code in r[1]}
        for code, slug in re.findall(r'data-code="([^"]+)".*? data-slug="([^"]+)"', row):
            if code in cited and catalog.get(code, {}).get('slug') != slug:
                moved.append(f'{row_id}: {code} was {slug}')
    if moved:
        raise SystemExit('bounds_index: chapter codes moved, update SECTIONS and the row in bounds.html:\n' + '\n'.join(moved))


def convert_all(snippets):
    source = MACROS + '\n\n' + '\n\n'.join(snippets)
    res = subprocess.run(
        ['pandoc', '--sandbox', '--fail-if-warnings', '-f', 'latex', '-t', 'html5', '--mathml', '--wrap=none'],
        input=source, capture_output=True, text=True, check=True,
    )
    lines = res.stdout.splitlines()
    if len(lines) != len(snippets) or any(not re.fullmatch(r'<p>.+</p>', line) for line in lines):
        raise ValueError(f'Expected {len(snippets)} paragraph lines from pandoc, got {len(lines)}')
    return [line[3:-4] for line in lines]


def reuse(old, digest):
    """The converted cells of the current page, if they were made from the same text."""
    if f'data-source="{digest}"' not in old:
        return None
    cells = []
    for row in re.findall(r'<tr id="[^"]+" data-kind=.*?</tr>', old, re.S):
        cells.extend(re.search(
            r'<td data-label="Problem / Setting">(.*?)<div class="ch-badges">.*'
            r'<td data-label="Previous bound / baseline" class="sota-cell">(.*?)</td>'
            r'<td data-label="Our Result" class="our-cell">(.*?)</td>'
            r'<td data-label="Delta" class="delta-cell"><span class="delta-pill">(.*?)</span></td>', row, re.S).groups())
    return cells


def render(old=''):
    volume, catalog = load_chapter_catalog()
    check_codes(old, catalog)
    snippets = []
    for _, _, rows in SECTIONS:
        for _, _, problem, _, _, sota, result, delta in rows:
            snippets.extend([problem, sota, result, delta])
    digest = sha256(json.dumps([MACROS, snippets]).encode()).hexdigest()[:16]
    rendered = reuse(old, digest)
    if rendered is None or len(rendered) != len(snippets):
        rendered = convert_all(snippets)

    it = iter(rendered)
    total_rows = 0
    tbodies = []
    topic_opts = []
    for sec_idx, (sec_id, sec_title, rows) in enumerate(SECTIONS, 1):
        topic_opts.append(f'<option value="{sec_id}">{sec_idx}. {escape(sec_title)}</option>')
        trs = [
            f'<tbody id="{sec_id}" data-topic="{sec_id}">'
            f'<tr><th colspan="5" scope="rowgroup"><span>{sec_idx:02d}</span>{escape(sec_title)}</th></tr>'
        ]
        for row_id, codes, _, kind_label, kind_tags, _, _, _ in rows:
            total_rows += 1
            prob_html, sota_html, res_html, delta_html = next(it), next(it), next(it), next(it)
            badges = []
            for code in codes:
                ch = catalog[code]
                badges.append(
                    f'<a class="ch-badge" href="{escape(ch["href"])}" '
                    f'data-code="{code}" data-part="{escape(ch["part"])}" '
                    f'data-title="{escape(ch["title"])}" data-slug="{escape(ch["slug"])}" '
                    f'data-summary="{escape(ch["summary"])}" data-abstract="{escape(ch["abstract"])}" '
                    f'data-keywords="{escape(ch["keywords"])}">{code}</a>'
                )
            badges_html = (
                '<div class="ch-badges">' + ''.join(badges)
                + f'<a class="row-anchor" href="#{row_id}" aria-label="Link to this row">#</a></div>'
            )
            trs.append(
                f'<tr id="{row_id}" data-kind="{kind_tags}">'
                f'<td data-label="Problem / Setting">{prob_html}{badges_html}</td>'
                f'<td data-label="Kind"><span class="kind-tag">{escape(kind_label)}</span></td>'
                f'<td data-label="Previous bound / baseline" class="sota-cell">{sota_html}</td>'
                f'<td data-label="Our Result" class="our-cell">{res_html}</td>'
                f'<td data-label="Delta" class="delta-cell"><span class="delta-pill">{delta_html}</span></td>'
                '</tr>'
            )
        trs.append('</tbody>')
        tbodies.append('\n'.join(trs))

    doi = f' · <a href="https://doi.org/{volume["doi"]}">doi:{volume["doi"]}</a>' if volume.get('doi') else ''
    return (
        '<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        # The same policy and hashes stand in read.html, pages.py, chapter_pages.py and theorem_index.html.in.
        f'<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; script-src \'self\' {SITE}assets/; '
        f'style-src \'self\' {SITE}assets/ \'unsafe-inline\'; font-src \'self\' {SITE}assets/; img-src \'self\' data:; '
        'connect-src \'self\'; base-uri \'none\'; form-action \'none\'">\n'
        '<meta name="referrer" content="strict-origin-when-cross-origin">\n'
        '<meta name="viewport" content="width=device-width,initial-scale=1">\n'
        f'<title>Algorithmic &amp; Complexity Bound Improvements · {escape(volume["title"])}</title>\n'
        '<link rel="icon" href="data:,">\n'
        f'<link rel="stylesheet" href="{SITE}assets/fonts.css">\n'
        '<link rel="stylesheet" href="site.css">\n'
        f'<link rel="stylesheet" href="{SITE}assets/package/dist/katex.min.css" integrity="sha384-5TcZemv2l/9On385z///+d7MSYlvIEw9FuZTIdZ14vJLqWphw7e7ZPuOiCHJcFCP" crossorigin="anonymous">\n'
        f'<script defer src="{SITE}assets/package/dist/katex.min.js" integrity="sha384-cMkvdD8LoxVzGF/RPUKAcvmm49FQ0oxwDF3BGKtDXcEc+T1b2N+teh/OJfpU0jr6" crossorigin="anonymous"></script>\n'
        f'<script defer src="{SITE}assets/package/dist/contrib/auto-render.min.js" integrity="sha384-hCXGrW6PitJEwbkoStFjeJxv+fSOOQKOPbJxSfM6G5sWZjAyWhXiTIIAmQqnlLlh" crossorigin="anonymous"></script>\n'
        '<script src="site.js"></script>\n'
        '</head>\n<body>\n'
        f'<header><div class="bar"><a class="brand" aria-label="Hard Problems over Hidden Structure" href="{SITE}">'
        '<span>Hard Problems</span><em>Hidden Structure</em></a>\n'
        f'<nav><a href="{SITE}discover/">Discover</a><a href="{SITE}papers/">Papers</a>'
        f'<a href="{SITE}visual-guides/">Visual Guides</a><a href="{SITE}docs/">Atlas</a>'
        '<a aria-current="page" href="./">Working Notes</a>'
        '<a href="https://tavisrudd.github.io/ergodis/">Ergodis ↗</a></nav>\n'
        '<button id="theme" aria-label="Switch colour theme">◐ Carbon</button></div></header>\n'
        '<main class="bounds-main">\n'
        f'<div class="eyebrow">Working Notes · {escape(volume["version"])}</div>\n'
        '<h1>Algorithmic &amp; Complexity Bound Improvements</h1>\n'
        f'<p class="meta-line">Tavis Rudd · {escape(volume["date"])}{doi}</p>\n'
        f'<p class="lead">{total_rows} algorithmic, statistical-computation, and complexity bound improvements '
        'proved in the Working Notes, with earlier bounds and comparison baselines. '
        'Select or hover any chapter badge (e.g., A38, D59) to preview its abstract or jump straight to its PDF page.</p>\n'
        '<div class="actions">'
        f'<a href="./">← All {len(catalog)} chapters</a>'
        '<a href="theorems.html">Search the table of theorems →</a>'
        '<a href="prototypes/">Algorithm experiments →</a>'
        f'<a href="{SITE}papers/">Browse finished preprints →</a>'
        '</div>\n'
        '<form hidden id="bounds-filters" class="bounds-filters" role="search">\n'
        '<input id="bounds-query" type="search" aria-label="Search bounds" placeholder="Search problem, bound, chapter or citation">\n'
        '<select id="bounds-topic" class="filter-select" aria-label="Area">'
        '<option value="">All areas</option>' + ''.join(topic_opts) + '</select>\n'
        '<select id="bounds-kind" class="filter-select" aria-label="Bound type">'
        '<option value="">All bound types</option>'
        '<option value="ub">Upper bound / algorithm</option>'
        '<option value="lb">Lower bound</option>'
        '<option value="minimax">Exact minimax / optimal</option>'
        '<option value="tightening">Tightening</option>'
        '<option value="separation">Separation / phase transition</option>'
        '</select>\n'
        '<button type="reset" class="filter-btn">Clear</button>\n'
        '<output id="bounds-count" aria-live="polite"></output>\n'
        '</form>\n'
        f'<table class="bounds-table" data-source="{digest}" aria-label="Algorithmic and complexity bound improvements">\n'
        '<thead><tr><th>Problem / Setting</th><th>Kind</th><th>Previous bound / baseline</th><th>Our Result</th><th>Delta</th></tr></thead>\n'
        + '\n'.join(tbodies) + '\n'
        '</table>\n'
        '<p hidden id="bounds-empty">No entries match these filters.</p>\n'
        '</main>\n'
        f'<footer><a href="{SITE}">Tavis Rudd · Mathematics</a>\n'
        '<a href="https://github.com/tavisrudd/init-working-notes">GitHub ↗</a></footer>\n'
        '</body>\n</html>\n'
    )


if __name__ == '__main__':
    out = ROOT / 'bounds.html'
    old = out.read_text(encoding='utf-8') if out.is_file() else ''
    page = render(old)
    if page != old:
        out.write_text(page, encoding='utf-8')
    print(f'{out.name}: ' + ('updated' if page != old else 'unchanged'))
