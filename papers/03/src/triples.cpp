// Verify all negative witnesses and enumerate all oriented words on successes.
// Shape coverage is checked independently by shapes.py.
#include "evolution.hpp"
#include <fstream>
#include <numeric>
using Signature=array<uint16_t,8>;
struct Record {vector<Cell> seed; string a,b;};
bool permutation(string w) {
    sort(w.begin(),w.end());
    return w=="12345678";
}
bool possible(const vector<Signature>& s, const vector<int>& rows, int first, int left) {
    if(rows.size()<=1) return true;
    if(!left) return false;
    for(int t=first;t<8;++t) {
        if(left==1) {
            bitset<868> used;
            bool good=true;
            for(int i:rows) {
                int x=s[i][t];
                if(used[x]) {good=false; break;}
                used.set(x);
            }
            if(good) return true;
            continue;
        }
        map<int,vector<int>> groups;
        for(int i:rows) groups[s[i][t]].push_back(i);
        vector<const vector<int>*> branches;
        for(auto &g:groups) if(g.second.size()>1) branches.push_back(&g.second);
        sort(branches.begin(),branches.end(),[](auto a,auto b){return a->size()>b->size();});
        if(all_of(branches.begin(),branches.end(),[&](auto b){
            return possible(s,*b,t+1,left-1);
        })) return true;
    }
    return false;
}
void run(int deadline) {
    ifstream file("data/triples"+to_string(deadline)+".txt");
    vector<Record> cases;
    int x,y;
    while(file>>x>>y) {
        Record p;
        p.seed.push_back({x,y});
        for(int i=0;i<2;i++) {file>>x>>y; p.seed.push_back({x,y});}
        int tested;
        file>>p.a>>p.b>>tested;
        assert(file);
        cases.push_back(p);
    }
    assert(cases.size()==(deadline==7?45796:72540));
    vector<int> online(cases.size(),0), fixed(cases.size(),0);
    #pragma omp parallel for schedule(dynamic,4)
    for(int j=0;j<int(cases.size());j++) {
        auto &p=cases[j];
        if(p.a!="0") {
            assert(p.a!=p.b && permutation(p.a) && permutation(p.b));
            auto a=torus<80,8>(forward_word(p.a),p.seed);
            auto b=torus<80,8>(forward_word(p.b),p.seed);
            assert(equal(a.begin(),a.begin()+deadline,b.begin()));
            continue;
        }
        assert(deadline==8 && p.b=="0");
        for(auto [r,c]:p.seed) assert(r>=0 && r<=11 && c>=0 && c<=11);
        vector<Signature> s;
        string w="12345678";
        do {s.push_back(torus<48,8>(forward_word(w),p.seed));}
        while(next_permutation(w.begin(),w.end()));
        sort(s.begin(),s.end());
        assert(adjacent_find(s.begin(),s.end())==s.end());
        if(p.seed==vector<Cell>{{0,0},{0,6},{6,2}}) {
            int expect[]={4,62,1036,10193,31204,39349,40262,40320};
            for(int t=1;t<=8;t++) {
                int n=1;
                for(size_t i=1;i<s.size();++i)
                    n+=!equal(s[i].begin(),s[i].begin()+t,s[i-1].begin());
                assert(n==expect[t-1]);
            }
        }
        vector<int> all(s.size());
        iota(all.begin(),all.end(),0);
        int k=4;
        while(k<=8 && !possible(s,all,0,k)) ++k;
        assert(k>=5 && k<=7);
        online[j]=k;
        for(int t=0;t<8;t++) {
            auto copy=s;
            for(auto &a:copy) a[t]=0;
            sort(copy.begin(),copy.end());
            if(adjacent_find(copy.begin(),copy.end())==copy.end()) fixed[j]|=1<<t;
        }
    }
    int histogram[9]={}, omissions[256]={};
    for(size_t j=0;j<cases.size();j++) if(online[j]) {
        for(auto [r,c]:cases[j].seed) cout<<r<<" "<<c<<" ";
        cout<<online[j]<<" "<<fixed[j]<<"\n";
        histogram[online[j]]++;
        omissions[fixed[j]]++;
    }
    if(deadline==8) {
        assert(histogram[5]==2 && histogram[6]==47 && histogram[7]==24);
        assert(omissions[0]==55 && omissions[1]==17 && omissions[2]==1);
    }
}
int main() {run(7);run(8);}
