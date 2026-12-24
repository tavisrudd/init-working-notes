/* Points of F_p^k on none of m hyperplanes, by backtracking.  Args: k m p1 p2 ...; stdin: m lines "k c1 .. ck".  Uses scaling: the count of
   points is (p-1) * #(points whose first nonzero coordinate is 1). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int k,m,p,c[256][8],nl[8],L[8][256],s[9][256],inv[64];
static long rec(int d,int nz){
  if(d==k) return 1;
  char bad[64]; memset(bad,0,sizeof bad); long t=0;
  /* hyperplanes whose last nonzero coordinate is d */
  for(int a=0;a<nl[d];a++){int h=L[d][a]; int v=s[d][h]*inv[((c[h][d]%p)+p)%p]%p; bad[(p-v)%p]=1;}
  int hi=nz?p:2;
  for(int x=0;x<hi;x++) if(!bad[x]){
    if(d==k-1){t+=(nz||x);continue;}
    for(int h=0;h<m;h++) s[d+1][h]=(s[d][h]+c[h][d]*x)%p;
    t+=rec(d+1,nz||x);}
  return t;}
int main(int n,char**v){k=atoi(v[1]);m=atoi(v[2]);
 for(int h=0;h<m;h++){int q;if(scanf("%d",&q)!=1)return 1;int l=0;for(int i=0;i<k;i++){if(scanf("%d",&c[h][i])!=1)return 1;if(c[h][i])l=i;}L[l][nl[l]++]=h;}
 for(int a=3;a<n;a++){p=atoi(v[a]);for(int x=1;x<p;x++)for(int y=1;y<p;y++)if(x*y%p==1)inv[x]=y;
  memset(s,0,sizeof s);printf("%ld ",rec(0,0)*(p-1));fflush(stdout);}
 return 0;}
