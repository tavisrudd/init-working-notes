\\ Exact group certificates for the entropy production of dx = -A x dt + sqrt2 dW, c = 1-2k.
\\ P(r) = det(A^T A - r^2 + c r (A^T - A)) = g(r^2).
\\ Part 1 [fixed-drift]: one integer A for each n = 3..6 and two rational values c = 1/3, 1/5. Printed:
\\   cycles: three primes, in this order: modulo which g is irreducible, g has degree pattern (1,n-1), g has degree pattern (2,1,..,1);
\\     such cycles generate S_n, so Gal(g) = S_n at c = 1/3.
\\   sg: a prime modulo which g splits and exactly two of its roots are nonsquares (an even sign change): with S_n, all of W(D_n).
\\   disc classes at 1/3 and 1/5 differ: no quadratic constant field, hence the group over C(k) is W(D_n) for this A.
\\   distinct branch points: number of distinct roots in c of disc(g), to compare with 2*floor(n^2/2).
\\ Part 2 [complex-type]: m = 2, p(r) = det(A2 A1 - r^2 + c r (A2 - A1)) for the pair (A1,A2) below (A2 replaces A*): group S_4, same data.
\\ Part 3 [quaternion-type]: A in M_2(H), n = 8, c = 1/3 and 1/5: P = q(r^2)^2, q of degree 4: same data as in Part 1.
\\ (A is redrawn until deg disc is 2*floor(n^2/2); it is smaller when two eigenvalues of A^T-A have the same modulus.)
\\ Replay: nix shell nixpkgs#pari --command gp -q groups.gp < /dev/null
pat(f,p)=my(F=factormod(f,p),v=[]);for(i=1,#F~,if(F[i,2]>1,return([0]));v=concat(v,poldegree(F[i,1])));vecsort(v);
bad(f,p)=(pollead(f)%p==0||poldisc(f)%p==0||polcoeff(f,0)%p==0);
find(f,w)={forprime(p=3,10^6,if(bad(f,p),next);if(pat(f,p)==w,return(p)));0};
cyc(f)={my(n=poldegree(f));[find(f,[n]),find(f,vecsort([1,n-1])),find(f,vecsort(concat([2],vector(n-2,i,1))))]};
sg(f,m=2)={my(n=poldegree(f));forprime(p=3,10^5,if(bad(f,p),next);my(v=polrootsmod(f,p));if(#v==n&&sum(i=1,n,kronecker(lift(v[i]),p)==-1)==m,return(p)));0};
Pm(A,c)=my(n=#A);matdet(A~*A-r^2*matid(n)+c*r*(A~-A));
int(f)=f/content(f);
gg(P,n)=sum(i=0,n,polcoeff(P,2*i,r)*x^i);
{setrand(3);
for(n=3,6,
 until(polisirreducible(g=gg(Pm(A,1/3),n))&&vecmin(apply(real,polroots(charpoly(A))))>0&&poldegree(poldisc(gg(Pm(A,c),n),x),c)==2*(n^2\2),A=matrix(n,n,i,j,random(5)-2)+(n+1)*matid(n));
 g=int(g);h=int(gg(Pm(A,1/5),n));
 G=gg(Pm(A,c),n);D=poldisc(G,x);
 print("n=",n," A=",A," cycles=",cyc(g)," sg=",sg(g)," disc classes differ=",!issquare(poldisc(g)*poldisc(h)),
  " deg disc=",poldegree(D,c)," distinct branch points=",poldegree(D/gcd(D,D'),c)," 2floor(n^2/2)=",2*(n^2\2)));
}
A1=[2,1;1,5];A2=[4,-1;3,3];
pc(c0)=int(subst(matdet(A2*A1-r^2*matid(2)+c0*r*(A2-A1)),r,x));
{f=pc(1/3);h=pc(1/5);
 print("complex type: f=",f," irreducible=",polisirreducible(f)," cycles=",cyc(f)," disc classes differ=",!issquare(poldisc(f)*poldisc(h)))};
Q(a,b,c,d)=[a,-b,-c,-d;b,a,-d,c;c,d,a,-b;d,-c,b,a];
A=matconcat([Q(5,1,0,2),Q(1,2,-1,0);Q(0,-1,1,3),Q(7,-2,1,1)]);
q(c0)=my(P=gg(Pm(A,c0),8),s);if(!issquare(P,&s),error("not a square"));int(s);
{f=q(1/3);h=q(1/5);
 print("quaternion type: deg=",poldegree(f)," cycles=",cyc(f)," sg=",sg(f)," q(0)*lead square=",issquare(polcoeff(f,0)*pollead(f)),
  " disc classes differ=",!issquare(poldisc(f)*poldisc(h))," disc*(-1) square=",issquare(-poldisc(f)))};
\\ Part 4 [observables, a test of the theorem, not used in its proof]: n = 4, kappa = 1/3.
Po(A,V,G,k)=int(gg(matdet(A~*A-4*k*V-r^2*matid(#A)+r*(A~-A+2*k*(G-G~))),#A));
{A=[3,0,-2,0;1,3,-1,-2;2,-2,7,2;0,-2,0,5];Z=matrix(4,4);E=Z;E[1,2]=1;U=Z;U[1,1]=1;
 f=Po(A,Z,E,1/3);print("area of (x1,x2): cycles=",cyc(f)," sg=",sg(f)," prod r_i^2 square=",issquare(polcoeff(f,0)*pollead(f))," prime below 10^5 with one nonsquare root: ",sg(f,1));
 f=Po(A,U,Z,1/3);print("integral of x1^2: cycles=",cyc(f)," prod r_i^2 square=",issquare(polcoeff(f,0)*pollead(f))," prime with one nonsquare root: ",sg(f,1))};
quit
