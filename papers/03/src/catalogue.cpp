#include "evolution.hpp"
#include <fstream>
#include <numeric>

const vector<Cell> origin={{0,0}};

void bijections() {
    ifstream input("data/counts.txt");
    int wrong20=0;
    string word;
    vector<string> words;
    while(input>>word) words.push_back(word), input.ignore(10000,'\n');
    assert(words.size()==5040);
    vector<array<uint16_t,100>> curves(5040);
    #pragma omp parallel for reduction(+:wrong20)
    for (int i=0;i<5040;i++) {
        auto table=forward_word(words[i]);
        curves[i]=plane<100>(table);
        assert((curves[i]==torus<203,100>(table,origin)));
        auto small=torus<20,9>(table,origin);
        wrong20+=!equal(small.begin(),small.end(),curves[i].begin());
        auto sharp=torus<21,9>(table,origin);
        assert(equal(sharp.begin(),sharp.end(),curves[i].begin()));
        for (int sign:{-1,1}) for(int s=0;s<8;s+=2) {
            auto oriented=table;
            for (char &c:oriented) c='1'+(8+s+sign*(c-'1'))%8;
            assert((sharp==torus<37,9>(oriented,origin)));
        }
    }
    assert(wrong20==2708);
    input.clear(); input.seekg(0);
    for(auto &curve:curves) {
        input>>word;
        for(auto x:curve) {int y; input>>y; assert(input && y==x);}
    }
    cout<<"Plane and torus match all canonical rows through 100 and all orientations through 9.\n";
}

// Enumerate forward words, including nonfree orbits.
bool least(const string &s) {
    for(int a:{1,-1}) for(int b=0;b<8;b+=2) {
        for(char c:s) {
            char d='1'+(8+a*(c-'1')+b)%8;
            if(d<c) return false;
            if(d>c) break;
        }
    }
    return true;
}
struct Entry {
    string w;
    int ports;
    array<uint16_t,18> h{};
};
void unrestricted() {
    vector<Entry> v;
    v.reserve(2097280);
    for(int i=0;i<(1<<24);i++) {
        string s(8,'1');
        bitset<8> mask;
        for(int j=0;j<8;j++) {
            int x=(i>>(j*3))&7;
            s[j]+=x;
            mask.set(x);
        }
        if(s[0]<='2' && least(s)) v.push_back({s,int(mask.count()),{}});
    }
    assert(v.size()==2097280);
    #pragma omp parallel for schedule(dynamic,64)
    for(int i=0;i<int(v.size());i++) {
        auto &r=v[i];
        if(r.ports>=7) {
            r.h=plane<18>(r.w);
            assert((r.h==torus<75,18>(r.w,origin)));
        } else {
            auto x=plane<14>(r.w);
            assert((x==torus<57,14>(r.w,origin)));
            copy(x.begin(),x.end(),r.h.begin());
        }
        assert((r.h[0]==1)==(r.w[6]==r.w[7]));
    }
    v.erase(remove_if(v.begin(),v.end(),[](auto &r){return r.h[0]==1;}),v.end());
    assert(v.size()==1835072);
    sort(v.begin(),v.end(),[](auto &a,auto &b){return a.h<b.h;});
    auto anchor=plane<6>("21876543");
    int sizes[2]={};
    for(auto &r:v) if(equal(anchor.begin(),anchor.end(),r.h.begin())) {
        ++sizes[0];
        sizes[1]+=r.h[6]==136;
    }
    assert(sizes[0]==31 && sizes[1]==1);
    for(int q:{1,6,7}) {
        vector<int> idx;
        for(int j=0;j<int(v.size());j++) if(v[j].ports>=q) idx.push_back(j);
        cout<<"At least "<<q<<(q==1?" direction, ":" directions, ")<<idx.size()<<" nondegenerate classes\n";
        cout<<"t groups largest multiplicity_of_largest ambiguous_bijections\n";
        for(int t=1;t<=(q==7?18:14);t++) {
            int groups=0, biggest=0, multiplicity=0, amb=0;
            for(int i=0,j;i<int(idx.size());i=j) {
                auto &a=v[idx[i]];
                int nb=0;
                for(j=i;j<int(idx.size()) &&
                    equal(a.h.begin(),a.h.begin()+t,v[idx[j]].h.begin());++j)
                    nb+=v[idx[j]].ports==8;
                if(j-i>nb) amb+=nb;
                if(j-i>biggest) biggest=j-i,multiplicity=0;
                if(j-i==biggest) ++multiplicity;
                ++groups;
            }
            cout<<t<<" "<<groups<<" "<<biggest<<" "<<multiplicity<<" "<<amb<<"\n";
            if(q==1 && t==6) assert(biggest==512 && multiplicity==1);
            if(q==1 && t==11) assert(amb==1);
            if(q==1 && t==12) assert(amb==0);
            if(q==6 && t==7) assert(biggest==60 && multiplicity==1);
            if(q==7 && t==17) assert(groups==141119);
            if(q==7 && t==18) assert(groups==141120);
        }
    }
}
// All distances between patch copies are at least five.  Only one
// representative of each kind is needed when computing the sum.
void first_tick() {
    ifstream input("data/first.txt");
    vector<pair<int,vector<Cell>>> blocks;
    int copies;
    int64_t total=0;
    while(input>>copies) {
        vector<Cell> seed;
        for(int r=0;r<9;r++) {
            int bits; input>>bits; assert(input && bits>=0 && bits<512);
            for(int c=0;c<9;c++) if((bits>>c)&1) seed.emplace_back(r,c);
        }
        total+=int64_t(copies)*seed.size();
        blocks.emplace_back(copies,seed);
    }
    assert(total==287972739 && blocks.size()==11);
    set<int64_t> received;
    string w="12345678";
    do {
        int64_t answer=0;
        for(const auto& [n,seed]:blocks)
            answer+=int64_t(n)*torus<17,1>(w,seed)[0];
        assert(received.insert(answer).second);
    } while(next_permutation(w.begin(),w.end()));
    assert(received.size()==40320 && *received.begin()==435785082 && *received.rbegin()==579614316);
    cout<<"First report: 40320 distinct values from 435785082 to 579614316.\n";
}


int main() {
    first_tick();
    bijections();
    unrestricted();
}
