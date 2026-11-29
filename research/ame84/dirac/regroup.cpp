// Search every grouping of 16 binary factors into eight labelled-by-order ququarts.
// Each subset tested contains the first pair. Each of the 35 balanced cuts is charged once.
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>
using Rows=std::array<int,16>;
using Pairing=std::array<int,8>;
struct Search {
    std::array<unsigned char,65536> cost{};
    std::array<std::uint64_t,4> low{};
    std::array<Pairing,4> witnesses{};
    Pairing pairs{};
    std::uint64_t covered=0;
    Search(const Rows& graph) {
        for(unsigned a=1;a<65536;a+=2) if(std::popcount(a)==8) {
            std::array<unsigned,16> pivots{};
            int rank=0;
            for(unsigned m=a;m;m&=m-1) {
                unsigned x=graph[std::countr_zero(m)] & (65535^a);
                while(x) {
                    auto& p=pivots[std::countr_zero(x)];
                    if(p) x^=p;
                    else {p=x; ++rank; break;}
                }
            }
            cost[a]=(1<<(8-rank))-1;
        }
    }
    void search(unsigned left, int depth, int sum) {
        // Number of perfect matchings of remaining 2*k bits, (2k-1)!!.
        static constexpr int completions[]={1,1,3,15,105,945,10395,135135,2027025};
        if(sum>3) {covered+=completions[8-depth];return;}
        if(!left) {
            ++covered;
            if(low[sum]++==0) witnesses[sum]=pairs;
            return;
        }
        unsigned i=left&-left;
        for(unsigned others=left^i;others;others&=others-1) {
            unsigned p=i|(others&-others);
            pairs[depth]=p;
            int score=sum;
            for(int a=1;a<depth && score<=3;a++) for(int b=1;b<a;b++)
                score+=cost[pairs[0]|pairs[a]|pairs[b]|p];
            search(left^p,depth+1,score);
        }
    }
};
int main() {
    Rows g;
    while(std::cin>>g[0]) {
        for(int i=1;i<16;i++) if(!(std::cin>>g[i])) return 1;
        Search s(g);s.search(65535,0,0);
        if(s.covered!=2027025) return 2;
        for(auto c:s.low) std::cout<<c<<" ";
        for(auto p:s.witnesses) for(int v:p) std::cout<<v<<" ";
        std::cout<<"\n";
    }
}
