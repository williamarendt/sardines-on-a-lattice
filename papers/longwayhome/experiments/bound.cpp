// Exact finite certificate for the bound in The Long Way Home.
// Compile with g++ -O3 -std=c++17 bound.cpp -o bound
// Run with assertions enabled. Only the C++ standard library is needed.
// Word bits go from most to least significant in this verifier.
#ifdef NDEBUG
#error Compile with assertions enabled.
#endif
#include <array>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <limits>
#include <vector>
#include <map>
#include <numeric>
#include <utility>
#include <cstdint>
#include <string>
using namespace std;
using Word=int;
using Edges=vector<array<int,2>>;
using U=uint64_t;
constexpr int K=27, L=23;
int mask(int n){return (1<<n)-1;}

// The output for the middle site of five bits, by counting and sending.
int bit(int w){
    int a=w>>4&1,b=w>>3&1,c=w>>2&1,d=w>>1&1,e=w&1;
    return (b+d==0) || (b && a+c==2) || (d && c+e==1);
}
int image(int w,int k){
    static int table[32]={};
    static bool ready=false;
    if(!ready){
        for(int i=0;i<32;++i)table[i]=bit(i);
        ready=true;
    }
    int v=0;
    for(int j=k-5;j>=0;--j)v=v*2+table[(w>>j)&31];
    return v;
}

// Kosaraju with explicit stacks and forward/backward incidence lists.
vector<int> component(int n,const Edges& e){
    vector<int> h(n,-1),r(n,-1),nx(e.size()),px(e.size());
    for(int j=0;j<(int)e.size();j++){
        int a=e[j][0],b=e[j][1];
        nx[j]=h[a];h[a]=j;px[j]=r[b];r[b]=j;
    }
    vector<int> flag(n,-1),order,st;
    for(int root=0;root<n;++root)if(flag[root]<0){
        st.push_back(root);flag[root]=0;
        while(!st.empty()){
            int a=st.back(),j=h[a];
            if(j<0){order.push_back(a);st.pop_back();continue;}
            h[a]=nx[j];int b=e[j][1];
            if(flag[b]<0){flag[b]=0;st.push_back(b);}
        }
    }
    int m=0;
    while(!order.empty()){
        int a=order.back();order.pop_back();
        if(flag[a])continue;
        flag[a]=++m;st.push_back(a);
        while(!st.empty()){
            int b=st.back();st.pop_back();
            for(int j=r[b];j>=0;j=px[j]){
                int c=e[j][0];
                if(!flag[c]){flag[c]=m;st.push_back(c);}
            }
        }
    }
    return flag;
}

// Retain every edge on a directed cycle. The spatial test has offset -1.
// Repeating all six tests to stability makes the order immaterial.
void prune(vector<Word>& u,int k){
    vector<int> address(1<<(k-1),-1);
    size_t size;
    do{
        size=u.size();
        for(int offset: {-1,0,1,2,3,4}){
            vector<int> vertices;Edges E;
            auto idx=[&](int w)->int{
                if(address[w]<0){address[w]=int(vertices.size());vertices.push_back(w);}
                return address[w];
            };
            E.reserve(u.size());
            for(int w:u){
                int a=offset<0?w>>1:((w>>(4-offset))&mask(k-4));
                int b=offset<0?w&mask(k-1):image(w,k);
                E.push_back({idx(a),idx(b)});
            }
            for(int v:vertices)address[v]=-1;
            auto comp=component(int(vertices.size()),E);
            size_t keep=0;
            for(size_t i=0;i<E.size();i++)
                if(comp[E[i][0]]==comp[E[i][1]])u[keep++]=u[i];
            u.resize(keep);
        }
    }while(size!=u.size());
}

vector<Word> windows(){
    vector<Word> u(64);iota(u.begin(),u.end(),0);
    for(int k=6;k<=K;++k){
        if(k>6){
            vector<Word> next;vector<bool> in(1<<(k-1));
            for(auto w:u)in[w]=true;
            for(auto w:u)for(int b:{0,1}){
                int t=2*w+b;
                if(in[t&mask(k-1)])next.push_back(t);
            }
            u.swap(next);
        }
        size_t before=u.size();
        prune(u,k);
        cout<<"width "<<k<<" "<<before<<" "<<u.size()<<endl;
    }
    assert(u.size()==1122212);
    for(auto& w:u)w>>=(K-L);
    u.erase(unique(u.begin(),u.end()),u.end());
    cout<<"prefixes "<<u.size()<<endl;
    assert(u.size()==181324);
    return u;
}

// Start in one class. Refine by each current class and the two successors.
Edges collapse(const vector<Word>& u){
    int n=u.size();
    vector<int> id(1<<L,-1);
    for(int i=0;i<n;i++)id[u[i]]=i;
    Edges tr(n);
    for(int i=0;i<n;i++)for(int b:{0,1})tr[i][b]=id[(2*u[i]+b)&mask(L)];
    vector<int> a(n,0),next(n);
    for(int step=1;;++step){
        map<array<int,3>,int> ids;
        Edges out;
        for(int i=0;i<n;i++){
            auto f=[&](int j){return j<0?-1:a[j];};
            int x=f(tr[i][0]),y=f(tr[i][1]);
            auto t=ids.emplace(array<int,3>{a[i],x,y},int(ids.size()));
            if(t.second)out.push_back({x,y});
            next[i]=t.first->second;
        }
        if(a==next){
            cout<<"classes "<<out.size()<<" refinement "<<step<<endl;
            assert(out.size()==4966);return out;
        }
        a.swap(next);
    }
}
Edges large(const Edges& t){
    int n=t.size();Edges graph;
    for(int i=0;i<n;i++)for(int j:t[i])if(j>=0)graph.push_back({i,j});
    auto comp=component(n,graph);
    vector<int> num(3),back(n,-1);
    for(int c:comp){assert(c>0&&c<=2);num[c]++;}
    Edges A;
    for(int i=0;i<n;i++)if(num[comp[i]]>4){back[i]=A.size();A.push_back(t[i]);}
    int a=0,b=0;
    for(auto& row:A)for(int& j:row)if(j>=0){j=back[j];a+=j>=0;}
    for(auto e:graph)if(num[comp[e[0]]]==4&&comp[e[0]]==comp[e[1]])b++;
    cout<<"components "<<A.size()<<" "<<a<<" "<<n-A.size()<<" "<<b<<endl;
    assert(A.size()==4962&&a==8242&&n-A.size()==4&&b==4);
    return A;
}

// Compare z^5 with 10^m using decimal school multiplication.
bool lessPower(U z,int m){
    string S=to_string(z);vector<int> v(1,1);
    for(int j=0;j<5;j++){
        vector<int> tmp(v.size()+S.size(),0);
        for(int i=0;i<(int)v.size();++i)for(int a=0;a<(int)S.size();a++)
            tmp[i+a]+=v[i]*(S[S.size()-1-a]-'0');
        for(int i=1;i<(int)tmp.size();i++){tmp[i]+=tmp[i-1]/10;tmp[i-1]%=10;}
        while(tmp.size()>1 && tmp.back()==0)tmp.pop_back();
        v.swap(tmp);
    }
    return int(v.size())<=m;
}

// Each column slab is independent. A row has at most two labelled edges.
void powers(const Edges& A){
    const int n=A.size(),LIM=85;
    constexpr int W=64;
    using Chunk=array<U,W>;
    vector<Chunk> X(n+1),Y(n+1),save(n);
    vector<U> tr(LIM+1,0);
    U margin=numeric_limits<U>::max(),mx=0,prev=0;
    U slack=numeric_limits<U>::max();
    for(int start=0;start<n;start+=W){
        fill(X.begin(),X.end(),Chunk{});
        int width=min(n-start,W);
        for(int j=0;j<width;j++)X[start+j][j]=1;
        for(int m=1;m<=LIM;m++){
            for(int i=0;i<n;i++){
                auto& a=X[A[i][0]<0?n:A[i][0]];
                auto& b=X[A[i][1]<0?n:A[i][1]];
                auto& y=Y[i];
                for(int j=0;j<W;j++)y[j]=a[j]+b[j];
            }
            X.swap(Y);
            // Through power 60, each entry is at most 2^60.
            if(m>=60)for(int i=0;i<n;i++)
                assert(*max_element(X[i].begin(),X[i].end())<(U(1)<<61));
            for(int j=0;j<width;j++){
                U v=X[start+j][j];assert(tr[m]<=numeric_limits<U>::max()-v);tr[m]+=v;
            }
            if(m==80)copy_n(X.begin(),n,save.begin());
        }
        for(int i=0;i<n;i++)for(int j=0;j<width;j++){
            U v=save[i][j],w=X[i][j];
            assert(v<=numeric_limits<U>::max()/10 && 10*v>=w);
            assert(v<=numeric_limits<U>::max()/999 && w<=numeric_limits<U>::max()/100);
            assert(999*v>=100*w);slack=min(slack,999*v-100*w);
            margin=min(margin,10*v-w);mx=max(mx,w);prev=max(prev,v);
        }
    }
    for(int m=1;m<=85;m++){
        cout<<"trace "<<m<<" "<<tr[m]<<'\n';
        if(m>=25)assert(lessPower(tr[m]+4,m));
    }
    cout<<"maximum80 "<<prev<<"\nmaximum85 "<<mx<<"\nminimumSlack "<<margin<<endl;
    cout<<"scaledSlack "<<slack<<endl;
    assert(margin==4607&&tr[80]==9112740622975750ULL&&tr[85]==90599717343462783ULL);
}

int main(){
    auto E=collapse(windows());
    powers(large(E));
}
