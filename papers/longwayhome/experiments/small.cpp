// Direct elimination in the full labelled graph. No symmetry quotient.
#ifdef NDEBUG
#error Compile with assertions enabled.
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using U=uint32_t;
void run(int n){
    const U N=U(1)<<n,mask=N-1;
    auto right=[&](U x){return ((x<<1)&mask)|(x>>(n-1));};
    auto left=[&](U x){return (x>>1)|((x&1)<<(n-1));};
    auto step=[&](U x){
        U a=left(x),b=right(x);
        return (mask^(a|b)) | left(x&(a^b)) | right(x&a&b);
    };
    vector<U> degree(N),queue;queue.reserve(N);
    for(U i=0;i<N;i++)degree[step(i)]++;
    for(U i=0;i<N;i++)if(degree[i]==0)queue.push_back(i);
    for(size_t i=0;i<queue.size();i++){
        U y=step(queue[i]);
        if(--degree[y]==0)queue.push_back(y);
    }
    U R=N-queue.size(),P=0,sum=0;
    for(U i=0;i<N;i++)if(degree[i]){
        U j=i,p=0;
        do{assert(degree[j]==1);degree[j]=0;j=step(j);p++;}while(j!=i);
        P=max(P,p);sum+=p;
    }
    assert(R==sum);
    cout<<n<<" "<<R<<" "<<P<<"\n";
}
int main(){for(int n=3;n<=24;n++)run(n);}
