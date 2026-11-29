// Exact search over two Pauli rotations crossing the defective AME(8,4) cut.
// Input: 16 binary adjacency rows of the published full-support graph.
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>

using Word = std::uint32_t;
using Basis = std::array<Word, 16>;
using Rows = std::array<unsigned, 16>;

struct Gate {
    int left, right;
    Word pauli;
    unsigned label;
};

bool anticommutes(Word a, Word b) {
    return std::popcount(((a >> 16) & b) ^ ((b >> 16) & a)) % 2;
}

Basis quarter_turn(Basis rows, Word gate) {
    for (auto& row : rows)
        if (anticommutes(row, gate)) row ^= gate;
    return rows;
}

unsigned restricted_rank(const Basis& rows, Word mask) {
    std::array<Word, 32> pivots{};
    unsigned rank = 0;
    for (Word row : rows) {
        row &= mask;
        while (row) {
            auto& pivot = pivots[std::bit_width(row) - 1];
            if (!pivot) {
                pivot = row;
                ++rank;
                break;
            }
            row ^= pivot;
        }
    }
    return rank;
}

// For a stabilizer state the normalized contribution of a cut is 2^l - 1,
// with l the dimension of its subgroup supported on the complementary side.
unsigned penalty(const Basis& rows, const std::vector<Word>& cuts, unsigned cutoff) {
    unsigned accumulated = 0;
    for (Word cut : cuts) {
        accumulated += (1u << (16 - restricted_rank(rows, cut))) - 1;
        if (accumulated >= cutoff) break;
    }
    return accumulated;
}

Word local_pauli(int symbol, int site) {
    int shift = 2 * (7-site);
    return (Word(symbol & 3) | (Word(symbol >> 2) << 16)) << shift;
}

int main() {
    Rows adjacency;
    Basis base;
    for (int i=0; i<16; ++i) {
        if (!(std::cin >> adjacency[i]) || adjacency[i] >= 65536u) return 1;
        base[i] = (1u << i) | (Word(adjacency[i]) << 16);
    }
    std::vector<Word> cuts;
    for (unsigned sites=1; sites<256; sites+=2) {
        if (std::popcount(sites) != 4) continue;
        Word mask=0;
        for (int site=0; site<8; ++site)
            if (sites & (1 << site)) mask |= (3u << (2*(7-site)));
        cuts.push_back(mask | (mask << 16));
    }
    if (cuts.size() != 35 || penalty(base,cuts,65536) != 3) return 2;
    // Optional single endpoint for independent direct-Gram cross-checks.
    Word sample_p, sample_q;
    if (std::cin >> sample_p >> sample_q) {
        std::cout << penalty(quarter_turn(quarter_turn(base,sample_p),sample_q),
                             cuts,65536) << "\n";
        return 0;
    }
    std::vector<Gate> gates;
    for (int a : {0,1,3,6}) for (int b : {2,4,5,7})
        for (int i=1;i<16;++i) for (int j=1;j<16;++j) {
            Word p = local_pauli(i,a) | local_pauli(j,b);
            unsigned label = p >> 16;
            for (int k=0;k<16;++k) if (p & (1u << k)) label ^= adjacency[k];
            gates.push_back({a,b,p,label});
        }
    unsigned best=3;
    std::uint64_t pairs=0, dependent=0, independent=0;
    Word first=0, second=0;
    for (const auto& p : gates) {
        const auto kicked = quarter_turn(base,p.pauli);
        auto single = penalty(kicked,cuts,best+1);
        if (single < best) {
            best=single; first=p.pauli; second=0;
        }
        for (const auto& q : gates) {
            if ((p.left == q.left) + (p.right == q.right) != 1) continue;
            if (!anticommutes(p.pauli,q.pauli)) continue;
            ++pairs;
            if (!p.label || !q.label || p.label == q.label) ++dependent;
            else ++independent;
            auto both = penalty(quarter_turn(kicked,q.pauli),cuts,best+1);
            if (both < best) {best=both; first=p.pauli; second=q.pauli;}
        }
    }
    std::cout << "{\"single_gate_choices\":" << gates.size() << ",\"ordered_pairs\":" << pairs
              << ",\"independent\":" << independent << ",\"dependent\":" << dependent
              << ",\"best_corner_numerator\":" << best << ",\"denominator\":35,"
              << "\"improving_pauli_words\":[" << first << "," << second << "]}\n";
}
