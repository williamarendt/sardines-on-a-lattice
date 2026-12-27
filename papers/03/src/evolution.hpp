// Paper III. Two independent kernels. Rows point south, columns east.
// 'table' is a FORWARD word: table[k-1] is the port digit for count k.
#pragma once
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;
using Cell = pair<int,int>;
constexpr int dy[] = {-1,-1,0,1,1,1,0,-1};
constexpr int dx[] = {0,1,1,1,0,-1,-1,-1};

string forward_word(const string &inverse) {
    string s(8,'0');
    for (int p=0; p<8; ++p) s[inverse[p]-'1']='1'+p;
    return s;
}

// Plane in the frame travelling with the count-eight signal. Direct sums
// over individual cells. The extra two cells absorb outgoing signals.
template<int T> array<uint16_t,T> plane(const string &table) {
    constexpr int W=2*T+7, mid=(W/2)*(W+1);
    int delta[9]={};
    for (int k=1;k<=8;++k) {
        int p=table[k-1]-'1';
        delta[k]=dy[p]*W+dx[p];
    }
    array<uint8_t,W*W> hole{}, hit;
    hole[mid]=1;
    array<uint16_t,T> out;
    for (int t=1;t<=T;++t) {
        for (int y=-t-2;y<=t+2;++y)
            fill_n(&hit[mid+y*W-t-2],2*t+5,0);
        for (int y=-t;y<=t;++y) {
            for (int i=mid+y*W-t;i<=mid+y*W+t;++i) {
                int k=8-hole[i-W-1]-hole[i-W]-hole[i-W+1]-hole[i-1]
                       -hole[i+1]-hole[i+W-1]-hole[i+W]-hole[i+W+1];
                if (!k || !hole[i]) hit[i+delta[k]-delta[8]]=1;
            }
        }
        int count=0;
        for (int y=-t;y<=t;++y)
            for (int i=mid+y*W-t;i<=mid+y*W+t;++i)
                count+=(hole[i]=1-hit[i]);
        out[t-1]=count;
    }
    return out;
}

// Full periodic grid, fixed coordinates. Each bit represents an occupied
// site. Binary addition of three vertical columns counts all eight ports.
// A cell with zero occupied neighbours contributes at its own location.
template<int L,int T>
array<uint16_t,T> torus(const string &table, const vector<Cell> &seed) {
    using Row=bitset<L>;
    Row live[L], send[9][L];
    for (auto &line:live) line.set();
    for (auto [r,c]:seed) live[(r%L+L)%L].reset((c%L+L)%L);
    array<uint16_t,T> out;
    for (int t=0;t<T;++t) {
        for (int i=0;i<L;++i) {
            Row a=live[(i+L-1)%L], b=live[i], c=live[(i+1)%L];
            Row lo=a^b^c, hi=(a&b)|((a^b)&c);
            Row sl=(lo<<1)|(lo>>(L-1)), sr=(lo>>1)|(lo<<(L-1));
            Row cl=(hi<<1)|(hi>>(L-1)), cr=(hi>>1)|(hi<<(L-1));
            Row mid=a^c, cm=a&c;
            Row v0=sl^sr^mid, e=(sl&sr)|((sl^sr)&mid);
            Row v1=e^cl^cr^cm, x=(e&cl)|((e^cl)&cr), y=(e^cl^cr)&cm;
            Row v2=x^y, v3=x&y;
            Row m[] = {~v0&~v1,v0&~v1,~v0&v1,v0&v1};
            send[0][i]=m[0]&~v2&~v3;
            for (int k=1;k<4;++k) send[k][i]=b&m[k]&~v2&~v3;
            for (int k=4;k<8;++k) send[k][i]=b&m[k-4]&v2;
            send[8][i]=b&v3;
        }
        int count=0;
        for (int i=0;i<L;++i) {
            Row arrivals=send[0][i];
            for (int k=1;k<=8;++k) {
                int p=table[k-1]-'1';
                Row u=send[k][(i+L-dy[p])%L];
                if (dx[p]==1) u=(u<<1)|(u>>(L-1));
                if (dx[p]==-1) u=(u>>1)|(u<<(L-1));
                arrivals|=u;
            }
            live[i]=arrivals;
            count+=L-arrivals.count();
        }
        out[t]=count;
    }
    return out;
}
