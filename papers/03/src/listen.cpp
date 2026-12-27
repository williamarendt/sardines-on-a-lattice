// Paper III. Times here start at 1, column 0 stores the inverse word.
#include "evolution.hpp"
#include <fstream>
#include <numeric>
constexpr int N=5040, INF=10000000;
int h[101][N];
using Rows=vector<int>;
using Pairs=vector<pair<int,int>>;

void schedules(const Pairs &ties,int left,int last,Rows &used,vector<Rows> &sol) {
    for(int t=last;t>=left;--t) {
        used.push_back(t);
        auto same=[t](auto p){return h[t][p.first]==h[t][p.second];};
        if(left==1) {
            if(none_of(ties.begin(),ties.end(),same)) sol.push_back(used);
        } else {
            Pairs sub;
            copy_if(ties.begin(),ties.end(),back_inserter(sub),same);
            schedules(sub,left-1,t-1,used,sol);
        }
        used.pop_back();
    }
}
void fixed_times() {
    int first[8]={};
    for(int t=1;t<=100;++t) {
        map<int,Rows> blocks;
        Pairs ties;
        for(int i=0;i<N;i++) {
            auto &b=blocks[h[t][i]];
            for(int j:b) ties.emplace_back(i,j);
            b.push_back(i);
        }
        assert(!ties.empty());
        if(t<9) continue;
        for(int k=2;k<=7;++k) if(!first[k]) {
            vector<Rows> sol;
            Rows used={t};
            schedules(ties,k-1,t-1,used,sol);
            if(sol.empty()) continue;
            first[k]=t;
            cout<<"fixed "<<k<<" "<<t<<" "<<sol.size()<<"\n";
            for(auto &s:sol) {
                reverse(s.begin(),s.end());
                for(int u:s) cout<<" "<<u;
                cout<<"\n";
            }
        }
    }
    assert((Rows(first+2,first+8)==Rows{100,32,17,12,10,9}));
}

// Recurse on the available time set. A live listener must discard the past.
bool decide(const Rows &rows,const Rows &times,int budget,bool live) {
    if(rows.size()<=1) return true;
    if(!budget) return false;
    for(int t:times) {
        if(budget==1) {
            bitset<31000> seen;
            bool good=true;
            for(int r:rows) {
                int a=h[t][r];
                if(seen[a]) {good=false; break;}
                seen.set(a);
            }
            if(good) return true;
            continue;
        }
        map<int,Rows> blocks;
        for(int r:rows) blocks[h[t][r]].push_back(r);
        if(blocks.size()==1) continue;
        Rows rest;
        for(int u:times) if(live ? u>t : u!=t) rest.push_back(u);
        vector<const Rows*> next;
        for(auto &b:blocks) if(b.second.size()>1) next.push_back(&b.second);
        sort(next.begin(),next.end(),[](auto a,auto b){return a->size()>b->size();});
        if(all_of(next.begin(),next.end(),[&](auto b){
            return decide(*b,rest,budget-1,live);
        })) return true;
    }
    return false;
}
int objective(const Rows &rows,int first,int budget,bool cost) {
    if(rows.size()<=1) return cost?0:1;
    if(budget==0 || first>9) return cost?INF:1;
    int best=cost?INF:1;
    for(int t=9;t>=first;--t) {
        map<int,Rows> groups;
        for(int r:rows) groups[h[t][r]].push_back(r);
        int value=cost?int(rows.size()):0;
        for(auto &g:groups) {
            value+=objective(g.second,t+1,budget-1,cost);
            if(value>=INF) break;
        }
        best=cost?min(value,best):max(value,best);
        if(!cost && best==int(rows.size())) return best;
    }
    return best;
}
void distances() {
    int a[20],b[20];
    fill_n(a,20,100); fill_n(b,20,100);
    for(int i=0;i<N;i++) for(int j=0;j<i;j++) {
        int m=0,d=0;
        for(int t=1;t<=19;t++) {
            int delta=abs(h[t][i]-h[t][j]);
            m+=delta!=0; d=max(d,delta);
            a[t]=min(a[t],m); b[t]=min(b[t],d);
        }
    }
    cout<<"deadline Hamming maximum_norm\n";
    for(int t=9;t<=19;t++) cout<<t<<" "<<a[t]<<" "<<b[t]<<"\n";
}
int main() {
    ifstream f("data/counts.txt");
    for(int i=0;i<N;++i) for(int t=0;t<=100;++t) {
        f>>h[t][i]; assert(f && (t==0 || (h[t][i]>0 && h[t][i]<31000)));
    }
    fixed_times();
    Rows rows(N); iota(rows.begin(),rows.end(),0);
    for(bool live:{true,false}) for(int k=2;k<=5;k++) {
        for(int t=9;t<=40;++t) {
            Rows times(t); iota(times.rbegin(),times.rend(),1);
            if(!decide(rows,times,k,live)) continue;
            cout<<(live?"live ":"replay ")<<k<<" "<<t<<"\n";
            break;
        }
    }
    for(int k=1;k<=5;k++) cout<<"correct "<<k<<" "<<objective(rows,1,k,false)<<"\n";
    for(int k:{5,9}) cout<<"cost "<<k<<" "<<objective(rows,1,k,true)<<"\n";
    distances();
}
