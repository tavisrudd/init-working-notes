// Two cuts (n=2): complete enumeration of cut rules on five and six points.
// A cut rule for which all sets of three points are perfect is the same as a bijection phi_U: U -> {0,1,2} for every
// triple U; the label of r given the cuts W is phi_{W+r}(r). A set V is perfect if its pairs W have different types,
// the type being the vector (number of r in V-W with label i)_i.
// Step 1: all rules on five points whose subsets of three and four points are perfect, and how many of them fail on five.
// Step 2: the perfect ones up to relabelling of points and labels, one representative for each orbit.
// Step 3: all extensions of the representatives to six points for which every subset of four or five points is perfect,
//         and how many of them fail on six points.
// Usage: sh two_cuts.sh   (about four seconds)
#include <cstdio>
#include <vector>
#include <algorithm>
#include <set>
#include <string>
using namespace std;
int lab[64][6];                      // lab[U][r] for triples U (bit masks)
vector<int> tr; int P[6][3];         // the triples in the order of their masks: the first ten lie in {0,...,4}
vector<vector<int>> done(20);        // done[k]: subsets of size 4 and 5 whose last triple is tr[k]
vector<string> base; long long fail5=0,leaves=0,fail6=0;
bool perfect(int V){ bool seen[5][5]={};
  for(int W=V;W;W=(W-1)&V) if(__builtin_popcount(W)==2){
    int t[3]={0,0,0}; for(int r=0;r<6;r++) if((V&~W)>>r&1) t[lab[W|1<<r][r]]++;
    if(seen[t[0]][t[1]]) return false;
    seen[t[0]][t[1]]=true; }
  return true; }
void put(int U,int a){ int p=0; for(int r=0;r<6;r++) if(U>>r&1) lab[U][r]=P[a][p++]; }
string code(){ string s; for(int k=0;k<10;k++) for(int r=0;r<6;r++) if(tr[k]>>r&1) s.push_back('0'+lab[tr[k]][r]); return s; }
void load(const string&s){ int p=0; for(int k=0;k<10;k++) for(int r=0;r<6;r++) if(tr[k]>>r&1) lab[tr[k]][r]=s[p++]-'0'; }
void rec(int k,int K){
  if(k==K){
    if(K==10){ if(perfect(31)) base.push_back(code()); else fail5++; }
    else { leaves++; if(!perfect(63)) fail6++; }
    return; }
  for(int a=0;a<6;a++){ put(tr[k],a); bool ok=true;
    for(int V:done[k]) if(!(K==10&&V==31)&&!perfect(V)){ ok=false; break; }
    if(ok) rec(k+1,K); } }
int main(){
  int q[3]={0,1,2},c=0; do{ for(int i=0;i<3;i++) P[c][i]=q[i]; c++; }while(next_permutation(q,q+3));
  for(int U=0;U<64;U++) if(__builtin_popcount(U)==3) tr.push_back(U);
  for(int V=0;V<64;V++){ int s=__builtin_popcount(V); if(s==4||s==5){ int l=0; for(int k=0;k<20;k++) if((tr[k]&V)==tr[k]) l=k; done[l].push_back(V); } }
  rec(0,10);
  printf("five points: %lld rules with all proper subsets perfect; %lld fail on the whole set, %zu do not\n",(long long)base.size()+fail5,fail5,base.size());
  set<string> left(base.begin(),base.end()); vector<string> reps;
  while(!left.empty()){ string s=*left.begin(); reps.push_back(s); load(s);
    int L[64][6]; for(int U:tr) for(int r=0;r<6;r++) L[U][r]=lab[U][r];
    int g[5]={0,1,2,3,4};
    do for(int a=0;a<6;a++){
      for(int k=0;k<10;k++){ int U=tr[k],V=0; for(int r=0;r<5;r++) if(U>>r&1) V|=1<<g[r];
        for(int r=0;r<5;r++) if(U>>r&1) lab[V][g[r]]=P[a][L[U][r]]; }
      left.erase(code()); }
    while(next_permutation(g,g+5)); }
  printf("orbits of these under relabelling: %zu\n",reps.size());
  for(auto&s:reps){ load(s); rec(10,20); }
  printf("six points: %lld extensions of the representatives with all proper subsets perfect; %lld fail on the whole set\n",leaves,fail6);
}
