\\ verify_obstructions.gp — Exact Frobenius characteristic polynomials proving non-GL_2-type
\\ obstructions (excluding BOTH real and imaginary quadratic fields) for genus-2 Jacobian
\\ factors B9 (n=9) and A11, B11 (n=11).
\\ Replay: nix shell nixpkgs#pari --command gp -q -s 128M < scripts/verify_obstructions.gp

check_genus2(name, f) =
{
  print("CURVE ", name, ": y^2 = ", f);
  my(D = poldisc(f));
  print("  discriminant = ", factor(abs(D)));
  my(cores = List());
  forprime(p=5, 43,
    if(D % p != 0 && pollead(f) % p != 0,
      my(c = lift(hyperellcharpoly(Mod(1, p) * f)));
      my(a = polcoef(c, 3), b = polcoef(c, 2));
      my(d = a^2 - 4*(b - 2*p));
      my(sf = core(d));
      my(irred = polisirreducible(c));
      my(nbiq = (b + 2*p)^2 - 4*p*a^2);
      my(non_biquad = !issquare(nbiq));
      print("  p=", p, "  charpoly=", c, "  irred=", irred, "  disc_real=", d, "  core=", sf, "  N_biquad=", nbiq, "  non_biquad=", non_biquad);
      if(irred && non_biquad && sf > 1, listput(cores, sf));
    );
  );
  my(uniq = Set(cores));
  print("  distinct_nonbiquad_real_disc_cores = ", uniq);
  if(#uniq < 2, error("Expected at least 2 distinct non-biquadratic non-square cores"));
  print("  STATUS = PROVED_NON_GL2_OVER_Q (distinct non-biquad cores ", uniq, ")");
};

U8 = polchebyshev(8, 2, x);
g9 = sum(i=0, 4, polcoef(U8, 2*i)*x^i);
check_genus2("B9_n9", -x * g9);

U10 = polchebyshev(10, 2, x);
g11 = sum(i=0, 5, polcoef(U10, 2*i)*x^i);
check_genus2("A11_n11", -g11);
check_genus2("B11_n11", -x * g11);

print("\nALL_OBSTRUCTIONS_VERIFIED");
quit;
