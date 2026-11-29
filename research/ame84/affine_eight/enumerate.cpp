// Search rank-four logical Pauli projectors on all affine eight-label supports.
// Input lines give the 35 X masks for each graph-label shift, -1 for no hit.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

constexpr int N = 1 << 14;
constexpr int Cuts = 35;
using Row = std::array<int, Cuts>;
using Witness = std::array<int, 6>;  // displacement, eta, encoded a,b, base cost, exceptional score

struct Search {
    int limit, target;
    std::vector<Row> x;
    std::vector<std::vector<int>> masks;
    std::array<int,N> h{}, cost{};
    std::vector<long long> diagonal_counts, mixed_counts, repaired;
    std::vector<Witness> witness;
    using Pattern = std::array<int,7>; // diagonal excess and six sorted-by-vertex edge costs
    struct Example {long long count = 0; std::array<int,5> labels{};};
    std::map<Pattern,Example> quartets;
    long long frames = 0, retained = 0, tested_pairs = 0;

    Search(int cap, int cut) : limit(cap), target(cut), x(N), masks(N),
        diagonal_counts(cap+1), mixed_counts(cap+1), repaired(cap+1), witness(cap+1) {
        for (int d=0; d<N; ++d) {
            for (int &v : x[d]) {
                if (!(std::cin >> v) || v < -1 || v >= N) throw std::runtime_error("invalid erasure table");
                if (v >= 0) masks[d].push_back(v);
            }
            h[d] = int(masks[d].size());
        }
        for (auto &w : witness) w.fill(-1);
    }
    static int sign(int xmask, int t) {
        return 1 - 2 * (std::popcount(unsigned(xmask & t)) & 1);
    }
    int signed_hits(int d, int t) const {
        int sum = 0;
        for (int mask : masks[d]) sum += sign(mask,t);
        return sum;
    }
    int cut_cost(int d, int t, int eta, int pivot) const {
        if (t==0) return x[d][target]>=0;
        const int s = (d & pivot) ? -1 : 1;
        const int l = d & ~pivot;
        const int a = x[l][target], b = x[l^t][target];
        return ((a>=0 ? 1+s*sign(a,t) : 0) + (b>=0 ? 1+s*eta*sign(b,t) : 0))/2;
    }
    void planes(int t, int eta, int pivot, int base) {
        const int budget = limit-base;
        std::vector<int> pool;
        for (int a=1; a<N; ++a)
            if (a!=pivot && cost[a]<=budget) pool.push_back(a);
        std::sort(pool.begin(),pool.end(),[&](int a,int b){
            return cost[a]!=cost[b] ? cost[a]<cost[b] : a<b;
        });
        const int initial_cut = cut_cost(0,t,eta,pivot)-1;
        for (size_t i=0; i<pool.size(); ++i) {
            const int a=pool[i];
            if (3*cost[a]>budget) break;
            for (size_t j=i+1; j<pool.size(); ++j) {
                const int b=pool[j], c=a^b;
                if (cost[a]+2*cost[b]>budget) break;
                if (c==pivot || cost[c]<cost[b] || (cost[c]==cost[b] && c<=b)) continue;
                ++tested_pairs;
                const int total=base+cost[a]+cost[b]+cost[c];
                if (total>limit) continue;
                const int target_cost=initial_cut+cut_cost(a,t,eta,pivot)+cut_cost(b,t,eta,pivot)+cut_cost(c,t,eta,pivot);
                (t ? mixed_counts : diagonal_counts)[total]++;
                if (target_cost==0) repaired[total]++;
                if (witness[total][0]<0 || target_cost<witness[total][5])
                    witness[total]={t,eta,a,b,base,target_cost};
            }
        }
    }
    void four_words(int t, int eta, int base) {
        const int edges = 2*(limit-base), star = edges/2;
        std::vector<int> pool;
        for (int a=1; a<N; ++a)
            if (cost[a]<=star) pool.push_back(a);
        std::sort(pool.begin(),pool.end(),[&](int a,int b){
            return cost[a]!=cost[b] ? cost[a]<cost[b] : a<b;
        });
        for (size_t i=0;i<pool.size();++i) {
            int a=pool[i], ca=cost[a];
            if (3*ca>star) break;
            for (size_t j=i+1;j<pool.size();++j) {
                int b=pool[j], cb=cost[b], ab=cost[a^b];
                if (ca+2*cb>star) break;
                if (ca+2*cb+ab>edges) continue;
                for (size_t k=j+1;k<pool.size();++k) {
                    int c=pool[k], cc=cost[c], degree=ca+cb+cc;
                    if (degree>star) break;
                    int ac=cost[a^c], bc=cost[b^c];
                    if (degree+ab+ac+bc>edges) continue;
                    std::array<int,4> labels{0,a,b,c};
                    std::sort(labels.begin(),labels.end());
                    // Choose a minimum-degree vertex as origin, then the
                    // lexicographically first translated support to break ties.
                    bool canonical=true;
                    for (int v : {a,b,c}) {
                        int d=0;
                        auto translated=labels;
                        for (auto &x : translated) {
                            x^=v;
                            if (x) d+=cost[x];
                        }
                        if (d>degree) continue;
                        std::sort(translated.begin(),translated.end());
                        if (d<degree || translated<labels) {canonical=false; break;}
                    }
                    if (!canonical) continue;
                    auto perm=labels;
                    Pattern first{99,0,0,0,0,0,0};
                    std::array<int,4> best_vertices{};
                    do {
                        Pattern key{base,0,0,0,0,0,0};
                        int edge=1;
                        for (int u=0;u<4;++u)
                            for (int v=u+1;v<4;++v) key[edge++]=cost[perm[u]^perm[v]];
                        if (key<first) {first=key; best_vertices=perm;}
                    } while (std::next_permutation(perm.begin(),perm.end()));
                    auto &ex=quartets[first];
                    if (!ex.count) ex.labels={t,eta,best_vertices[0]^best_vertices[1],
                                             best_vertices[0]^best_vertices[2],
                                             best_vertices[0]^best_vertices[3]};
                    ex.count++;
                }
            }
        }
    }
    void run() {
        cost=h;
        planes(0,0,0,0);
        four_words(0,0,0);
        for (int t=1; t<N; ++t) {
            const int pivot=t&-t;
            const int self = signed_hits(t,t);
            for (int eta : {1,-1}) {
                ++frames;
                const int base=(h[t]+eta*self)/2;
                if (base>limit) continue;
                ++retained;
                for (int l=0; l<N; ++l) {
                    if (l & pivot) continue;
                    const int m=l^t;
                    const int contrast=signed_hits(l,t)+eta*signed_hits(m,t);
                    cost[l]=(h[l]+h[m]+contrast)/2;
                    cost[l|pivot]=(h[l]+h[m]-contrast)/2;
                }
                if (cost[0]!=Cuts+base) throw std::logic_error("identity mismatch");
                planes(t,eta,pivot,base);
                four_words(t,eta,base);
            }
        }
        std::cout << frames << ' ' << retained << ' ' << tested_pairs << '\n';
        for (int s=0; s<=limit; ++s) {
            std::cout << s << ' ' << diagonal_counts[s] << ' ' << mixed_counts[s] << ' ' << repaired[s];
            for (int v : witness[s]) std::cout << ' ' << v;
            std::cout << '\n';
        }
        for (const auto &[key,example] : quartets) {
            std::cout << "quartet";
            for (int v : key) std::cout << ' ' << v;
            std::cout << ' ' << example.count;
            for (int v : example.labels) std::cout << ' ' << v;
            std::cout << '\n';
        }
    }
};

int main(int argc,char **argv) {
    if (argc!=3) return 2;
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Search search(std::stoi(argv[1]),std::stoi(argv[2]));
    search.run();
}
