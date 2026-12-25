#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
inline U local(U a){
 U v=a>>1,w=a>>2,z=a>>3,s=a>>4;
 return (~(v|z)) | (z&(w^s)) | (a&v&w);
}
int main(int ac,char**av){
 if(ac!=2||atoi(av[1])<1||atoi(av[1])>26){cerr<<"usage: filter k  (1..26)\n";return 2;}
 int k=atoi(av[1]),N=1<<k,m=N-1;
 // A is an overapproximation of all k-windows on periodic trajectories.
 // Bits are stored with the earliest site in the least significant bit.
 vector<char> A(N,1);
 for(int t=1;t<2000;t++){
  int sum=0;vector<char> B(N);
  for(int a=0;a<16*N;a++) if(A[a&m]&&A[a>>1&m]&&A[a>>2&m]&&A[a>>3&m]&&A[a>>4&m])B[local(a)&m]=1;
  sum=accumulate(B.begin(),B.end(),0);if(t<10||t%10==0||A==B)cerr<<t<<" "<<sum<<" "<<pow(sum,1./k)<<endl;
  if(A==B)break;
  swap(A,B);
 }
 ofstream f("s"+to_string(k)+".bin",ios_base::binary);
 f.write(A.data(),N);
 if(!f)return 1;
}
