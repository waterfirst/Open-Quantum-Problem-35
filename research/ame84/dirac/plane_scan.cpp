// Exact single-rank-two graph updates grouped eight cuts per machine word.
// Input: 16 symmetric adjacency rows; canonical generators are 0 < a < b < (a XOR b).
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using Word = std::uint64_t;
constexpr int N = 65536;
constexpr Word low = 0x0101010101010101ULL;
using Rows = std::array<int,16>;

Word byte_parity(Word x) {
    x ^= x >> 4;
    x ^= x >> 2;
    return (x ^ (x >> 1)) & low;
}
int compress(int x, int mask) {
    int result=0, bit=1;
    while(mask) {
        if (x & (mask & -mask)) result |= bit;
        mask &= mask-1;
        bit <<= 1;
    }
    return result;
}
int image(int x, const Rows& rows) {
    int z = 0;
    while(x) { z ^= rows[std::countr_zero((unsigned)x)]; x &= x-1; }
    return z;
}
int bad_score(int mask, const Rows& rows, int a, int b) {
    std::array<int,16> pivots{};
    int rank=0;
    for(int i=0;i<16;i++) if(mask & (1<<i)) {
        int x=rows[i];
        if(a & (1<<i)) x ^= b;
        if(b & (1<<i)) x ^= a;
        x &= 65535 ^ mask;
        while(x) {
            int k=std::countr_zero((unsigned)x);
            if(pivots[k]) x ^= pivots[k];
            else { pivots[k]=x; ++rank; break; }
        }
    }
    return (1 << (8-rank))-1;
}
struct Data {Word solution=0, right=0, diagonal=0;};
int main() {
    Rows rows;
    for(auto& row:rows) if(!(std::cin>>row) || row<0 || row>=N) return 1;
    std::array<std::vector<Data>,5> tables;
    for(auto& t:tables) t.resize(N);
    std::array<Word,5> valid{};
    int good=0, defective=0, badmask=0;
    std::vector<int> good_masks;
    for(int sites=1;sites<256;sites+=2) {
        if(std::popcount((unsigned)sites)!=4) continue;
        int mask=0;
        for(int i=0;i<8;i++) if(sites & (1<<i)) mask|=3<<(14-2*i);
        if(bad_score(mask,rows,0,0)!=0) {++defective;badmask=mask;continue;}
        int right=65535^mask, group=good/8, shift=8*(good%8);
        valid[group] |= Word(1)<<shift;
        std::array<int,256> inverse{};
        // Solve M v = u_A on this cut, one byte at a time.
        for(int v=right;;v=(v-1)&right) {
            inverse[compress(image(v,rows),mask)] = compress(v,right);
            if(!v) break;
        }
        for(int s=0;s<N;s++) {
            int v=inverse[compress(s,mask)], w=compress(s,right);
            Data& t=tables[group][s];
            t.solution |= Word(v)<<shift;
            t.right |= Word(w)<<shift;
            t.diagonal |= Word(std::popcount(unsigned(v&w))%2)<<shift;
        }
        good_masks.push_back(mask);
        ++good;
    }
    if(good!=34 || defective!=1 || bad_score(badmask,rows,0,0)!=3) return 2;

    auto good_score = [&](int a, int b, int cutoff) {
        int score = 0;
        for(int group=0;group<5;group++) {
            const auto& x=tables[group][a]; const auto& y=tables[group][b];
            Word one=valid[group];
            Word u=one ^ byte_parity(x.solution & y.right);
            Word v=one ^ byte_parity(y.solution & x.right);
            Word determinant=(u & v) ^ (x.diagonal & y.diagonal);
            Word nullity_two=one & ~(u | v | x.diagonal | y.diagonal);
            score += std::popcount(one ^ determinant) + 2*std::popcount(nullity_two);
            if(score>cutoff) break;
        }
        return score;
    };
    std::mt19937 rng(8404);
    for(int i=0;i<2000;i++) {
        int a=rng()%N, b=rng()%N, reference=0;
        for(int mask:good_masks) reference += bad_score(mask,rows,a,b);
        if(good_score(a,b,200)!=reference) return 4;
    }
    // Resolve the histogram through score 3, including ties with the initial state.
    std::array<Word,4> histogram{};
    std::array<std::array<int,2>,4> witnesses{};
    Word count=0;
    std::array<unsigned,4> tied_by_target{};
    std::vector<std::array<int,2>> repaired_ties;
    std::array<int,2> broad_witness{};
    int best_defect=4, best_edges=-1;
    for(int a=1;a<N/2;a++) {
        int top=std::bit_floor(unsigned(a));
        for(int start=2*top;start<N;start+=2*top) for(int b=start;b<start+top;b++) {
            ++count;
            int score=good_score(a,b,3);
            if(score<=3) {
                int target=bad_score(badmask,rows,a,b);
                score+=target;
                if(score==3) {
                    ++tied_by_target[target];
                    if(target==0) repaired_ties.push_back({a,b});
                    int changes=0;
                    for(int i=0;i<16;i++) for(int j=0;j<i;j++) if(i/2!=j/2)
                        changes+=(((a>>i)&(b>>j))^((a>>j)&(b>>i)))&1;
                    if(target<best_defect || (target==best_defect && changes>best_edges)) {
                        best_defect=target; best_edges=changes; broad_witness={a,b};
                    }
                }
            }
            if(score<=3 && histogram[score]++==0) witnesses[score]={a,b};
        }
    }
    if(count!=Word(N-1)*(N-2)/6) return 3;
    std::cout<<"{\"planes\":"<<count<<",\"histogram_for_35L_0_through_3\":[";
    for(int i=0;i<4;i++)std::cout<<(i?",":"")<<histogram[i];
    std::cout<<"],\"first_witnesses\":[";
    for(int i=0;i<4;i++)std::cout<<(i?",":"")<<"["<<witnesses[i][0]<<","<<witnesses[i][1]<<"]";
    std::cout<<"],\"tie_counts_by_1247_score_0_to_3\":[";
    for(int i=0;i<4;i++)std::cout<<(i?",":"")<<tied_by_target[i];
    std::cout<<"],\"nonlocal_tie_witness\":["<<broad_witness[0]<<","<<broad_witness[1]
             <<"],\"changed_cross_site_edges\":"<<best_edges<<",\"repaired_planes\":[";
    for(unsigned i=0;i<repaired_ties.size();i++) {
        auto p=repaired_ties[i]; std::cout<<(i?",":"")<<"["<<p[0]<<","<<p[1]<<"]";
    }
    std::cout<<"]}\n";
}
