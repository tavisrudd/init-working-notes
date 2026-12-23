// Eight units, balanced splits: the largest set in which every nonempty subset has a member that is
// balanced against fewer than R others of the subset. This is the number of splits that can have a
// p-value of at most R/37 when all 36 balanced re-draws are used.
// Method: complementary splits have the same neighbours, so the search uses the 35 pairs {x, complement}
// with multiplicity 0, 1, 2. Such sets are closed under subsets, so all sets of size s+1 arise by adding
// a split to one of size s. The program lists them all, up to the 40320 permutations of the units,
// with an exact canonical form, and stops when a size has none.
// Replay: g++ -O3 -o sparse_sets sparse_sets.cpp && ./sparse_sets 1 && ./sparse_sets 2 && ./sparse_sets 3
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u; typedef pair<u,u> S;
int id[256]; vector<int> pts; u nb[35]; vector<array<unsigned char,35>> to0[35];
int R;
bool ok(u a,u b){ // a: mult>=1, b: mult==2 ; peel vertices with < R neighbours
  bool ch=true; while(a&&ch){ch=false; for(u t=a;t;t&=t-1){int v=__builtin_ctzll(t);
    if(__builtin_popcountll(nb[v]&a)+__builtin_popcountll(nb[v]&b)<R){a&=~(1ull<<v);b&=~(1ull<<v);ch=true;}}} return !a;}
S canon(u a,u b){ S best(~0ull,~0ull); // minimise reversed-bit masks: vertex 0 is always present
  for(u t=a;t;t&=t-1){int v=__builtin_ctzll(t); int l[35],n=0; bool d[35]; for(u s=a;s;s&=s-1){l[n]=__builtin_ctzll(s); d[n]=b>>l[n]&1; n++;}
   for(auto&g:to0[v]){u A=0,B=0; for(int i=0;i<n;i++){u q=1ull<<g[l[i]];A|=q; if(d[i])B|=q;} S c(A,B); if(c<best)best=c;}}
  return best;}
int main(int c,char**v){ R=atoi(v[1]);
 for(int x=0;x<256;x++)if(__builtin_popcount(x)==4&&(x&1)){id[x]=id[255^x]=pts.size();pts.push_back(x);}
 int deg=0; for(int i=0;i<35;i++){nb[i]=0;for(int j=0;j<35;j++)if(__builtin_popcount(pts[i]&pts[j])==2)nb[i]|=1ull<<j;} deg=2*__builtin_popcountll(nb[0]);
 int p[8];iota(p,p+8,0); set<array<unsigned char,35>> seen; do{array<unsigned char,35> g; for(int i=0;i<35;i++){int y=0;for(int k=0;k<8;k++)if(pts[i]>>k&1)y|=1<<p[k];g[i]=id[y];}
   for(int i=0;i<35;i++)if(g[i]==0)to0[i].push_back(g);}while(next_permutation(p,p+8));
 printf("degree %d, stabiliser images %zu\n",deg,to0[0].size());
 vector<S> cur={S(0,0)}; for(int s=1;;s++){ unordered_map<u,vector<u>> raw; set<S> nx; set<S> tried;
   for(auto&q:cur)for(int i=0;i<35;i++){u m=1ull<<i,a=q.first,b=q.second; if(b&m)continue; if(a&m)b|=m; else a|=m; if(ok(a,b)&&tried.insert(S(a,b)).second)nx.insert(canon(a,b));}
   if(nx.empty()){printf("D_%d = %d\n",R,s-1);return 0;}
   cur.assign(nx.begin(),nx.end()); printf("size %d: %zu classes\n",s,cur.size()); fflush(stdout);} }
