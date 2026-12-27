// Paper III. One adversarial substitution by tick twelve, one hole.
#include "evolution.hpp"
#include <fstream>
#include <numeric>
constexpr int n=5040, last=12;
int h[last+1][n];
using Rows=vector<int>;

// Each unordered pair supplies the set of ticks at which it differs.
void fixed_cost() {
    using Mask=bitset<last>;
    set<unsigned> differences;
    for(int i=0;i<n;i++) for(int j=0;j<i;j++) {
        Mask mask;
        for(int t=1;t<=last;t++) mask[t-1]=h[t][i]!=h[t][j];
        differences.insert(mask.to_ulong());
    }
    assert(differences.size()==2276);
    int best=last+1;
    vector<Mask> opt;
    for(unsigned s=0;s<(1u<<last);s++) {
        Mask m(s);
        if(int(m.count())>best) continue;
        if(any_of(differences.begin(),differences.end(),[&](unsigned d){
            return (Mask(d)&m).count()<3;
        })) continue;
        if(int(m.count())<best) {best=m.count(); opt.clear();}
        opt.push_back(m);
    }
    assert(best==10 && opt.size()==6);
    cout<<"Fixed "<<best<<" readings, "<<opt.size()<<" schedules\n";
    for(auto m:opt) {
        for(int i=0;i<last;i++) if(m[i]) cout<<" "<<i+1;
        cout<<"\n";
    }
}

// Unspent rows can still incur one wrong answer. Spent rows must
// now answer truthfully. Return a winning first tick, or 0 on failure.
int strategy(const Rows &unspent,const Rows &spent,int start,int budget) {
    if(unspent.size()+spent.size()<=1) return last+1;
    if(start>last || !budget) return 0;
    if(unspent.size()>=2 && budget<3) return 0;
    if(!unspent.empty() && budget<2) return 0;
    // Any admissible first tick must leave enough different columns
    // even when all later times can be read.
    int limit=last;
    auto bound=[&](int i,int j,int need) {
        for(int t=last;t>=start;t--) {
            if(h[t][i]!=h[t][j] && --need==0) {
                limit=min(limit,t);
                return true;
            }
        }
        return false;
    };
    for(int i:unspent) {
        for(int j:unspent) if(i<j && !bound(i,j,3)) return 0;
        for(int j:spent) if(!bound(i,j,2)) return 0;
    }
    for(int t=limit;t>=start;t--) {
        // Reading the full suffix works iff the remaining spent rows
        // also have distinct suffixes. All other pairs passed above.
        if(budget>=last-t+1) {
            set<array<int,last>> seen;
            for(int i:spent) {
                array<int,last> row{};
                for(int j=t;j<=last;j++) row[j-1]=h[j][i];
                if(!seen.insert(row).second) break;
            }
            if(seen.size()==spent.size()) return t;
            continue;
        }
        map<int,pair<Rows,Rows>> blocks;
        for(int i:unspent) blocks[h[t][i]].first.push_back(i);
        for(int i:spent) blocks[h[t][i]].second.push_back(i);
        if(!unspent.empty()) blocks[-1]; // all unlisted reports are equivalent
        Rows answers;
        for(auto &g:blocks) answers.push_back(g.first);
        auto size=[&](int a){return 2*blocks.at(a).first.size()+blocks.at(a).second.size();};
        sort(answers.begin(),answers.end(),[&](int a,int b){return size(a)>size(b);});
        bool good=true;
        for(int a:answers) {
            auto &g=blocks.at(a);
            Rows used=g.second;
            for(int i:unspent) if(h[t][i]!=a) used.push_back(i);
            if(!strategy(g.first,used,t+1,budget-1)) {good=false; break;}
        }
        if(good) return t;
    }
    return 0;
}
int main() {
    ifstream f("data/counts.txt");
    for(int i=0;i<n;i++) {
        string text;
        f>>text;
        for(int t=1;t<=last;t++) {f>>h[t][i]; assert(f && h[t][i]>0);}
        getline(f,text);
    }
    fixed_cost();
    Rows all(n); iota(all.begin(),all.end(),0);
    assert(!strategy(all,{},1,6));
    int tick=strategy(all,{},1,7);
    assert(tick==3);
    cout<<"Live 7 readings, first tick "<<tick<<"\n";
}
