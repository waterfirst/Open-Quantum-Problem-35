#include <array>
#include <vector>
#include <random>
#include <iostream>
#include <fstream>
#include <cmath>
using G=std::array<unsigned,16>;
std::vector<unsigned> cuts;
int rk(G const&g,unsigned a){unsigned b=65535^a,p[16]={};int r=0;for(int i=0;i<16;i++)if(a>>i&1){unsigned x=g[i]&b;for(int j=15;j>=0;j--)if(x>>j&1){if(p[j])x^=p[j];else{p[j]=x;r++;break;}}}return r;}
int cost(G const&g){int c=0;for(auto a:cuts)c+=1<<(8-rk(g,a));return c;}
int main(){
for(unsigned m=0;m<256;m++)if((m&1)&&__builtin_popcount(m)==4){unsigned a=0;for(int j=0;j<8;j++)if(m>>j&1)a|=3u<<(2*j);cuts.push_back(a);}
if(cuts.size()!=35)return 2;
G baseline{};std::ifstream in("baseline.txt");for(auto&v:baseline)if(!(in>>v))return 3;if(cost(baseline)!=50)return 4;
std::vector<std::pair<int,int>> edges;for(int i=0;i<16;i++)for(int j=i+1;j<16;j++)if(i/2!=j/2)edges.push_back({i,j});
std::mt19937 rng(20261130);G best=baseline;int bc=cost(best),evals=1;std::uniform_real_distribution<double> U(0,1);
for(int run=0;run<100&&bc>35;run++){G g=best;if(run%3==2){g={};for(auto [i,j]:edges)if(rng()&1){g[i]^=1u<<j;g[j]^=1u<<i;}}int c=cost(g);
for(int t=0;t<5000;t++){auto [i,j]=edges[rng()%edges.size()];g[i]^=1u<<j;g[j]^=1u<<i;int nc=cost(g);evals++;double T=0.15+1.8*(1.0-double(t)/5000);
if(nc<=c||U(rng)<std::exp(double(c-nc)/T))c=nc;else{g[i]^=1u<<j;g[j]^=1u<<i;}
if(c<bc){bc=c;best=g;std::cerr<<"best_cost "<<bc<<" evals "<<evals<<"\n";}if(bc==35)break;}}
std::cout<<"{\"evaluations\":"<<evals<<",\"seed\":20261130,\"cost\":"<<bc<<",\"target_cost\":35,\"rows\":[";for(int i=0;i<16;i++)std::cout<<(i?",":"")<<best[i];std::cout<<"],\"cut_ranks\":[";for(int i=0;i<35;i++)std::cout<<(i?",":"")<<rk(best,cuts[i]);std::cout<<"]}\n";}
