#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
// All string output lists sites from 0 (the low bit) to n-1.
// rot is the left shift on that displayed word.
struct Ring{
 int n;U mask;Ring(int n):n(n),mask((1ULL<<n)-1){}
 U rot(U a,int j)const{return ((a>>j)|(a<<(n-j)))&mask;}
 U nxt(U a)const{
    U v=rot(a,n-1),z=rot(a,1);
    return ((~(v|z)) | (z&(a^rot(a,2))) | (rot(a,n-2)&v&a))&mask;
 }
 // A nonzero minimum must have low bit 1, or one right bit shift
 // would decrease it. This lets us skip some rotations.
 U canon(U a)const{
    U m=a, b=a;while(b){m=min(m,rot(a,__builtin_ctzll(b)));b&=b-1;}return m;
 }
 string bits(U a)const{string s;for(int j=0;j<n;j++)s+='0'+(a>>j&1);return s;}
};
int k;
vector<vector<char>> A;
ofstream basins;
struct Graph:Ring{
 vector<U> list;
 int high=0;
 // Binary necklace recursion in numerical order. per tracks the
 // shortest repeating prefix. Check the seam as well as short rings.
 void dfs(U a,int len,int per){
   if(len>=high&&!A[min(k,len)][a&((1<<min(len,k))-1)])return;
   if(len==n){
    if(n%per)return;
    U tmp=a;
    if(n<k)for(int j=n;j<k;j+=n)tmp=(tmp<<n)|a;
    if(k){
     if(n<k&&!A[k][tmp&((1<<k)-1)])return;
     for(int s=1;s<min(k,n);s++)if(!A[k][((tmp<<s)|(a>>(n-s)))&((1<<k)-1)])return;
    }
    list.push_back(a);return;
   }
   int d=a>>(per-1)&1;
   dfs((a<<1)|d,len+1,per);
   if(!d)dfs((a<<1)|1,len+1,len+1);
 }
 Graph(int n):Ring(n){
  high=k?min(k,8):999;
  dfs(0,1,1);dfs(1,1,1);
 }
 void analyse(){
  if(list.empty() || list.size()>INT_MAX) throw runtime_error("candidate count outside range");
  int s=list.size();vector<int> next(s,-1),seen(s,-1),dist(k?0:s);
  vector<int> label(k?0:s);
  map<int,U> counts, cycles;
  int maxP=0,maxQ=0,maxmu=0,maxi=0,num=0; U win=0; int winQ=0,winD=0;
  vector<int> path;
  // sorted list, address table by high bits
  int l=min({21,n,2+int(log2(s))});vector<int> bucket((1<<l)+1);
  for(U a:list)bucket[(a>>(n-l))+1]++;
  partial_sum(bucket.begin(),bucket.end(),bucket.begin());
  for(int i=0;i<s;i++){
    U y=canon(nxt(list[i]));int b=y>>(n-l);
    auto t=lower_bound(list.begin()+bucket[b],list.begin()+bucket[b+1],y);
    if(t!=list.end()&&*t==y)next[i]=t-list.begin();
    if(!k)assert(next[i]>=0);
  }
  // seen = -1 for untouched, -2 for finished, otherwise current path index.
  // A path leaving the candidate set cannot be a cycle inside it.
  for(int i=0;i<s;i++)if(seen[i]==-1){
    int u=i;path.clear();
    while(u!=-1&&seen[u]==-1){seen[u]=path.size();path.push_back(u);u=next[u];}
    if(u!=-1&&seen[u]>=0){
      int m=seen[u],q=path.size()-m;
      U a=list[*min_element(path.begin()+m,path.end())],y=a;
      for(int j=0;j<q;j++)y=nxt(y);
      int w=1,d=0;while(rot(a,w)!=a)w++;while(rot(a,d)!=y)d++;
      int r=gcd(w,d), p=q*(w/r);
      if(p>maxP){maxP=p;win=a;winQ=q;winD=d;}
      maxQ=max(maxQ,q);++num;
      if(w==n)cout<<n<<" "<<q<<" "<<d<<" "<<p<<" "<<r<<" "<<bits(a)<<"\n";
      if(!k)cycles[p]+=r;
      for(int j=m;j<(int)path.size();j++){
        seen[path[j]]=-2;
        if(!k)label[path[j]]=p;
      }
      path.resize(m);
    }
    for(int j=(int)path.size()-1;j>=0;j--){
      auto t=path[j];seen[t]=-2;if(k)continue;dist[t]=next[t]==-1?0:dist[next[t]]+1;
      label[t]=label[next[t]];
      if(dist[t]>maxmu)maxmu=dist[t],maxi=t;
    }
  }
  if(!k){
    // A necklace represents w labelled words, where w is its spatial period.
    vector<int> div;
    for(int d=1;d<n;d++)if(n%d==0)div.push_back(d);
    U total=0;
    for(int i=0;i<s;i++){
      int w=n;
      for(int d:div)if(rot(list[i],d)==list[i]){w=d;break;}
      counts[label[i]]+=w;total+=w;
    }
    assert(total==(1ULL<<n));
    for(auto [p,v]:counts) basins<<n<<" "<<p<<" "<<cycles.at(p)<<" "<<v<<"\n";
  }
  cerr<<n<<" "<<s<<" "<<num<<" "<<maxP<<" "<<winQ<<" "<<winD<<" "<<maxQ<<" "<<bits(win)<<" "<<(k?0:maxmu)<<" "<<(k?"":bits(list[maxi]))<<endl;cout.flush();
 }
};
int main(int argc,char**argv){
 if(argc!=4){cerr<<"usage: rings min_n max_n k  (k=0 disables the filter)\n";return 2;}
 k=stoi(argv[3]);
 if(k<0||k>26||stoi(argv[1])<3||stoi(argv[1])>stoi(argv[2])||stoi(argv[2])>46)return 2;
 if(k){
  A.resize(k+1);A[k].resize(1<<k);ifstream f("s"+to_string(k)+".bin",ios_base::binary);
  f.read(A[k].data(),1<<k);if(!f)return 1;
  for(int j=k-1;j>=1;--j){
   A[j].resize(1<<j);
   for(int u=0;u<1<<(j+1);u++)if(A[j+1][u])A[j][u>>1]=1;
  }
 }
 if(k==0){basins.open("basins.txt");if(!basins)return 1;}
 for(int n=stoi(argv[1]);n<=stoi(argv[2]);n++)Graph(n).analyse();
}
