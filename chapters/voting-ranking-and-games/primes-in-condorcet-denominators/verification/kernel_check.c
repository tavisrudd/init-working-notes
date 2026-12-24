/* Independent check of the completeness of runs/kernels-8-37.txt.  A different program from kernels.rs, with a different method.
   Visits every multiset {f_1 <= ... <= f_r} of residues mod p (no scaling normalisation, so each class should be met (p-1)/|stabiliser| times) and every f_0.
   For each kernel {A : f_0 + sum_{j in A} f_j = 0 mod p} of weight >= cut with f_0 + (1/2) sum f_j != 0:
     rational rank by exact Bareiss elimination; if it is r+1, a perceptron looks for an integer h with h.sigma_A > 0 on the kernel (verified exactly).
   Every form of full rank without such h is printed: weight, number of types, f.  A form with such an h carries no vertex with zero margins.
   Usage: gcc -O3 -march=native -fopenmp kernel_check.c -o DIR/kc; DIR/kc 8 37 46945 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int r,p,cut; static int al[256];
static long nf=0,heavy=0,fr=0,sep=0,left=0;
static int rank_full(const int*t,int k){ static _Thread_local long long m[256][9]; int n=r+1;
  for(int i=0;i<k;i++){ m[i][0]=1; for(int j=0;j<r;j++) m[i][j+1]=t[i]>>j&1; }
  long long prev=1; for(int c=0;c<n;c++){ int f=-1; for(int i=c;i<k;i++) if(m[i][c]){f=i;break;} if(f<0) return 0;
    if(f!=c) for(int j=0;j<n;j++){ long long x=m[f][j]; m[f][j]=m[c][j]; m[c][j]=x; }
    for(int i=c+1;i<k;i++){ for(int j=c+1;j<n;j++) m[i][j]=(m[i][j]*m[c][c]-m[i][c]*m[c][j])/prev; m[i][c]=0; } prev=m[c][c]; } return 1; }
static int separated(const int*t,int k){ int h[8]={0}; for(int it=0;it<3000;it++){ int worst=1<<30,w=0;
    for(int i=0;i<k;i++){ int v=0; for(int j=0;j<r;j++) v+=(t[i]>>j&1)?h[j]:-h[j]; if(v<worst){worst=v;w=i;} }
    if(worst>0) return 1; for(int j=0;j<r;j++) h[j]+=(t[w]>>j&1)?1:-1; } return 0; }
static void leaf(const unsigned char*s,const int*f){ int w[64]={0}; for(int x=0;x<1<<r;x++) w[s[x]]+=al[x]; int tot=0; for(int j=0;j<r;j++) tot+=f[j];
  for(int q=0;q<p;q++) if(w[q]>=cut && (2*(p-q)+tot)%p!=0){ int t[256],k=0; for(int x=0;x<1<<r;x++) if(s[x]==q) t[k++]=x;
    int full=rank_full(t,k), se=full&&separated(t,k);
    #pragma omp critical
    { heavy++; if(full){ fr++; if(se) sep++; else { left++; printf("%d %d %d",w[q],k,(p-q)%p); for(int j=0;j<r;j++) printf(" %d",f[j]); printf("\n"); } } } } }
static void rec(int d,int from,int*f,unsigned char*s,long*cnt){ if(d==r){ (*cnt)++; leaf(s,f); return; }
  for(int v=from;v<p;v++){ f[d]=v; for(int x=0;x<1<<d;x++){ int y=s[x]+v; s[x+(1<<d)]=y>=p?y-p:y; } rec(d+1,v,f,s,cnt); } }
int main(int c,char**a){ r=atoi(a[1]); p=atoi(a[2]); cut=atoi(a[3]); int F[9]={1}; for(int i=1;i<9;i++) F[i]=F[i-1]*i;
  for(int x=0;x<1<<r;x++){ int k=__builtin_popcount(x); al[x]=F[k]*F[r-k]; }
  #pragma omp parallel for collapse(2) schedule(dynamic) reduction(+:nf)
  for(int u=0;u<p;u++) for(int v=0;v<p;v++){ if(v<u) continue; int f[8]; unsigned char s[256]; long cnt=0; f[0]=u; f[1]=v; s[0]=0; s[1]=u; s[2]=v; s[3]=(u+v)%p; rec(2,v,f,s,&cnt); nf+=cnt; }
  printf("# r=%d p=%d cut=%d multisets %ld heavy forms %ld full rank %ld separated %ld left %ld\n",r,p,cut,nf,heavy,fr,sep,left); }
