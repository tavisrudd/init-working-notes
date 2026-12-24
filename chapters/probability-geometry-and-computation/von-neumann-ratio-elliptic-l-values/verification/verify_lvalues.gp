\\ verify_lvalues.gp — Exact algebraic identities, modular symbols, and rigorous isogeny-class
\\ Manin-constant enclosures for von Neumann's ratio (n=5, n=7, n=9) and uncentered DW (n=4).
\\ Replay: nix shell nixpkgs#pari --command gp -q -s 128M < scripts/verify_lvalues.gp

default(realprecision, 38);

\\ Rigorous AGM enclosure for Omega^+(E) when E has 3 real roots e1 > e2 > e3 (disc > 0).
\\ Endpoints are outwardly padded by 10^-30 to absorb 38-digit floating-point rounding.
agm_omega_bounds(E) =
{
  my(f = x^3 + E.a2*x^2 + E.a4*x + E.a6); \\ valid for a1=a3=0
  my(r = vecsort(real(polroots(f)))); \\ r[1] < r[2] < r[3]
  my(e3 = r[1], e2 = r[2], e1 = r[3]);
  my(a = sqrt(e1 - e3), b = sqrt(e1 - e2));
  for(k=1, 10, my(na = (a+b)/2, nb = sqrt(a*b)); a = na; b = nb);
  my(pad = 1e-30);
  [Pi/a - pad, Pi/b + pad]; \\ exact sandwich: lo <= Omega^+ <= hi
};

\\ Rigorous L(E, 1) enclosure via functional equation (w = +1) and |a_n| <= d(n)*sqrt(n) <= 2*n.
\\ Endpoints are outwardly padded by 10^-30 to absorb 38-digit floating-point rounding.
lval_bounds(E, M) =
{
  my(N = ellglobalred(E)[1]);
  my(w = ellrootno(E));
  if(w != 1, error("Root number is not +1"));
  my(an = ellan(E, M));
  my(q = exp(-2*Pi/sqrt(N)));
  my(S = 2 * sum(n=1, M, an[n] / n * q^n));
  my(err = 4 * q^(M+1) / (1 - q) + 1e-30);
  [S - err, S + err, err];
};

\\ Exact modular-symbol verification in M_2(Gamma_0(N))^+ without assuming E is Gamma_0(N)-optimal.
\\ Uses the full Q-isogeny class ellisomat(E) to compute D = lcm_i deg(phi_i : E_i -> E),
\\ so r_0 * Omega_E^+ / L(E,1) = c_{E_opt} * d_{opt} lies in (1/D)*Z_{>= 1}.
verify_curve(label, E, M_terms, expected_ratio) =
{
  my(N = ellglobalred(E)[1]);
  my(iso = ellisomat(E));
  my(degs = vector(#iso[1], i, iso[2][1, i]));
  my(D = lcm(degs));
  my(M = msinit(N, 2, 1));
  my(S = mscuspidal(M)[1]);
  my(sub = S, p = 2, primes_used = List());
  while(matsize(sub)[2] > 1,
    if(N % p != 0,
      my(Tp = mshecke(M, p, sub), ap = ellap(E, p));
      my(K = matker(Tp - ap));
      sub = sub * K;
      listput(primes_used, [p, ap]);
    );
    p = nextprime(p + 1);
  );
  my(vint = mslattice(M, sub)[,1]);
  my(r_exact = abs(mseval(M, vint, [oo, 0])));

  my(ob = agm_omega_bounds(E));
  my(lb = lval_bounds(E, M_terms));
  \\ Ratio q_eff = r_exact * Omega_E^+ / L(E, 1) = c_{E_opt} * d_{opt} in (1/D)*Z_{>= 1}
  my(q_lo = r_exact * ob[1] / lb[2]);
  my(q_hi = r_exact * ob[2] / lb[1]);
  my(thresh = 1 / (2*D));

  print("CURVE ", label);
  print("  model = ", vector(5, i, E[i]), "  conductor = ", N, "  disc = ", E.disc);
  print("  isogeny_class_size = ", #iso[1], "  isogeny_degrees = ", degs, "  D_lcm = ", D);
  print("  root_number = ", ellrootno(E), "  torsion = ", elltors(E)[2]);
  print("  dim_S2_plus = ", matsize(S)[2], "  hecke_primes = ", Vec(primes_used));
  print("  r_exact_mslattice = ", r_exact);
  print("  omega_plus_lo = ", ob[1]);
  print("  omega_plus_hi = ", ob[2]);
  print("  L1_lo = ", lb[1], "  L1_hi = ", lb[2], "  tail_plus_pad = ", lb[3]);
  print("  q_eff_lo = ", q_lo, "  q_eff_hi = ", q_hi, "  sep_threshold = ", 1.0*thresh);
  if(r_exact != expected_ratio, error("r_exact mismatch"));
  if(abs(q_lo - 1) >= thresh || abs(q_hi - 1) >= thresh, error("q_eff not enclosed within 1/(2D) of 1"));
  print("  STATUS = VERIFIED_EXACT (L(E,1)/Omega^+ = ", r_exact, ", D = ", D, ", q_eff = 1)");
};

print("=== PART 1: EXACT ALGEBRAIC IDENTITIES ===");
U4 = polchebyshev(4, 2, t);
print("ALGEBRA n=5: U4(t) = ", U4);
U6 = polchebyshev(6, 2, t);
g7 = sum(i=0, 3, polcoef(U6, 2*i)*v^i);
chkA7 = subst(-g7, v, (2-x)/4) - (x^3 - x^2 - 2*x + 1);
chkB7 = subst(-v*g7, v, 1/(4*x+8)) * (4*x+8)^4 / 64 - (x^3 - 7*x - 7);
print("ALGEBRA n=7: A7_diff = ", chkA7, "  B7_diff = ", chkB7);
if(chkA7 != 0 || chkB7 != 0, error("n=7 algebra mismatch"));

U8 = polchebyshev(8, 2, t);
g9 = sum(i=0, 4, polcoef(U8, 2*i)*v^i);
chkA9 = subst(-g9, v, (x-3)/(4*x)) * x^4 / 9 - (x^3 - 9*x - 9);
print("ALGEBRA n=9: A9_diff = ", chkA9);
if(chkA9 != 0, error("n=9 algebra mismatch"));

chkDW4 = subst(-t*(t-1)*(t^2 - 1/2), t, 2/(1-x)) * (1-x)^4 - (x^3 - x^2 - 9*x - 7);
print("ALGEBRA DW4_noint: diff = ", chkDW4);
if(chkDW4 != 0, error("DW4 algebra mismatch"));

print("\n=== PART 2: MODULAR SYMBOLS & ISOGENY-CLASS CERTIFICATION ===");
E5 = ellinit([0, 0, 0, -7, -6]);
verify_curve("E5_vonNeumann_n5", E5, 60, 1/2);

B7 = ellinit([0, 0, 0, -7, -7]);
verify_curve("B7_vonNeumann_n7", B7, 300, 2);

E128 = ellinit([0, -1, 0, -9, -7]);
verify_curve("E128_NoInterceptDW_n4", E128, 120, 1);

print("\n=== PART 3: RANK-1 PERIOD CHECKS (A7 and A9) ===");
A7 = ellinit([0, -1, 0, -2, 1]);
print("A7 (n=7, cond=", ellglobalred(A7)[1], "): model=", vector(5,i,A7[i]), " rk=", ellanalyticrank(A7)[1], " rootno=", ellrootno(A7), " omega1=", A7.omega[1]);
A9 = ellinit([0, 0, 0, -9, -9]);
print("A9 (n=9, cond=", ellglobalred(A9)[1], "): model=", vector(5,i,A9[i]), " rk=", ellanalyticrank(A9)[1], " rootno=", ellrootno(A9), " omega1=", A9.omega[1]);

print("\nALL_CHECKS_PASSED");
quit;
