// Exact triangle counts in the common neighbourhood of (0,1) in prime Paley graphs.
// The three smallest endpoints are determined by enumeration and sorted-neighbour masks.
#include <cstdint>
#include <vector>
#include <iostream>
using word = std::uint64_t;
int main(){
    for(int p=5;p<=8192;p+=4){
        bool prime=true;
        for(int t=2;t*t<=p;t++) if(p%t==0){ prime=false;break; }
        if(!prime)continue;
        std::vector<int> sq(p),V;
        for(int i=1;i<p;i++)sq[i*i%p]=1;
        for(int i=2;i<p;i++)if(sq[i]&&sq[i-1])V.push_back(i);
        int n=V.size(), B=(n+63)/64;
        if(n!=(p-5)/4)return 2;
        std::vector<word> N(B*n);
        long long m=0,h=0;
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
            if(sq[V[j]-V[i]]){
                N[i*B+(j>>6)]|=word(1)<<(j%64);
                m++;
            }
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
            if(sq[V[j]-V[i]]){
                const auto u=&N[i*B],v=&N[j*B];
                for(int k=j>>6;k<B;k++)h+=__builtin_popcountll(u[k]&v[k]);
            }
        std::cout<<p<<' '<<n<<' '<<m<<' '<<h<<'\n';
    }
}
