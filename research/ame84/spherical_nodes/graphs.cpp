// Check all labelled 8-site equality-phase graphs through 7-site permutation orbits.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using Rows = std::array<int,8>;
int rankAcross(const Rows& graph,int cut) {
    int pivot[8]={}, rank=0;
    for (int i=0;i<8;++i) if(cut&(1<<i)) {
        int x=graph[i]&(~cut)&255;
        while(x) {
            int k=__builtin_ctz(x);
            if(pivot[k]) x^=pivot[k];
            else { pivot[k]=x; ++rank; break; }
        }
    }
    return rank;
}
int main() {
    int edge[7][7]={}; int bits=0;
    for(int i=0;i<7;++i) for(int j=i+1;j<7;++j) edge[i][j]=edge[j][i]=1<<bits++;
    std::vector<std::array<int,21>> maps;
    std::array<int,7> p;std::iota(p.begin(),p.end(),0);
    do {
        std::array<int,21> map; int k=0;
        for(int i=0;i<7;++i) for(int j=i+1;j<7;++j) map[k++]=edge[p[i]][p[j]];
        maps.push_back(map);
    } while(std::next_permutation(p.begin(),p.end()));
    std::vector<unsigned char> marked(1<<21);
    std::vector<int> cuts;for(int c=1;c<256;c+=2) if(__builtin_popcount((unsigned)c)==4) cuts.push_back(c);
    int minimum=100000,maxPerfect=-1,seven=0;
    std::int64_t labelled=0,atMin=0;
    Rows winner{};
    for(int s=0;s<(1<<21);++s) if(!marked[s]) {
        ++seven;
        int orbit=0;
        for(auto const& m:maps) {
            int transformed=0;
            for(int t=s;t;t&=t-1) transformed|=m[__builtin_ctz(t)];
            if(!marked[transformed]) {marked[transformed]=1; ++orbit;}
        }
        Rows base{};
        for(int i=0;i<7;++i) for(int j=i+1;j<7;++j) if(s&edge[i][j]) {base[i]|=1<<j;base[j]|=1<<i;}
        for(int n=0;n<128;++n) {
            auto g=base;
            for(int i=0;i<7;++i) if(n&(1<<i)) {g[7]|=1<<i;g[i]|=128;}
            int penalty=0,perfect=0;
            for(int c:cuts) {
                int r=rankAcross(g,c);
                penalty+=(1<<(2*(4-r)))-1;
                perfect+=(r==4);
            }
            if(penalty<minimum) { minimum=penalty;winner=g;atMin=0;}
            if(penalty==minimum) atMin+=orbit;
            maxPerfect=std::max(maxPerfect,perfect);
            labelled+=orbit;
        }
    }
    if(labelled!=(1LL<<28)||seven!=1044||cuts.size()!=35) return 1;
    std::cout<<"{\"seven_orbits\":"<<seven<<",\"checked\":"<<seven*128<<",\"labelled\":"<<labelled
             <<",\"minimum_numerator\":"<<minimum<<",\"labelled_minimizers\":"<<atMin
             <<",\"maximum_perfect_cuts\":"<<maxPerfect<<",\"witness_rows\":[";
    for(int i=0;i<8;++i) std::cout<<(i?",":"")<<winner[i];
    std::cout<<"]}\n";
}
