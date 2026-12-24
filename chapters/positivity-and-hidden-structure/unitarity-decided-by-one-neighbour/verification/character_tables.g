# Exact character tables of H3, F4, H4, E6, E7, E8. For an irreducible character tau let N(tau) be the scalar of the
# sum of all reflections. For every nontrivial tau one line: "tau deg N(tau) max N(sigma) e", the maximum over the
# constituents sigma of V*tau, and e the scalar of -1 (0 if -1 is not in the group). Used by filter.py.
LoadPackage("ctbllib");;
Refl:=function(gens)  # matrix group from Cartan-like data: simple roots orthonormal form given by Gram matrix
  local n,i,j,m,L; n:=Length(gens); L:=[];
  for i in [1..n] do m:=IdentityMat(n)*One(gens[1][1]); m:=List(m,ShallowCopy);
    for j in [1..n] do m[j][i]:=m[j][i]-gens[i][j]; od; Add(L,m); od; return Group(L); end;;
Do:=function(name,t,r,K,h)
  local ir,cl,V,p,x,N,k,nm,tau,cons,e,ord,z0;
  ir:=Irr(t); cl:=SizesConjugacyClasses(t);
  ord:=OrdersClassRepresentatives(t);
  V:=First(ir,x->x[1]=r and Sum(Filtered([2..Length(cl)],i->x[i]=r-2 and ord[i]=2),i->cl[i])=K);
  p:=Filtered([2..Length(cl)],i->V[i]=r-2 and ord[i]=2);
  if Sum(cl{p})<>K then Print("BAD REFLECTION CLASS\n"); fi;
  N:=List(ir,x->Sum(p,i->cl[i]*x[i])/x[1]);
  Print(name," K=",K," h=",h," irreducibles=",Length(ir)," reflection classes=",Length(p),"\n");
  z0:=Filtered([2..Length(cl)],i->V[i]=-r);
  for k in [1..Length(ir)] do
    if ForAny(ir[k],x->x<>1) then
      cons:=Filtered([1..Length(ir)],j->ScalarProduct(t,ir[k]*V,ir[j])<>0);
      if Length(z0)=0 then e:=0; else e:=ir[k][z0[1]]/ir[k][1]; fi;
      Print("tau ",ir[k][1]," ",N[k]," ",Maximum(List(cons,j->N[j]))," ",e,"\n");
    fi;
  od;
end;;
z:=E(5)+E(5)^4;; ph:=-(E(5)^2+E(5)^3);;  # golden ratio ph
H3:=Refl([[2,-ph,0],[-ph,2,-1],[0,-1,2]]);;
H4:=Refl([[2,-ph,0,0],[-ph,2,-1,0],[0,-1,2,-1],[0,0,-1,2]]);;
F4:=Refl([[2,-1,0,0],[-1,2,-2,0],[0,-1,2,-1],[0,0,-1,2]]);;
tb:=function(G) local n,o; n:=Length(One(G)); o:=Union(List(One(G),v->Orbit(G,v,OnRight))); return CharacterTable(Action(G,o,OnRight)); end;;
Do("H3",tb(H3),3,15,10);
Do("F4",tb(F4),4,24,12);
Do("H4",tb(H4),4,60,30);
Do("E6",CharacterTable("U4(2).2"),6,36,12);
Do("E7",CharacterTable("Cyclic",2)*CharacterTable("S6(2)"),7,63,18);
Do("E8",CharacterTable("2.O8+(2).2"),8,120,30);
QUIT;
