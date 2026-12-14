#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <numeric>
#include <random>
#include <set>
#include <vector>

using Mask = uint32_t;
using Cost = int64_t;
constexpr int n = 128;
constexpr Cost forbidden = 10000000000000LL;
constexpr long double scale = 1e12L;
using Bank = std::array<Mask,n>;
using Rotations = std::array<Mask,32>;
std::array<Cost, 33> losses;
std::mt19937_64 rng(119371);
Cost global_best = INT64_MAX;
Cost pair_limit = INT64_MAX;
const char* output_name = "optimized.bin";
std::array<std::array<double,32>,16> cosine,sine;

Rotations rotations(Mask x) {
    Rotations r;
    for (int s=0;s<32;++s) r[s]=std::rotl(x,s);
    return r;
}
Mask canonical(Mask x) {
    const auto r=rotations(x);
    return *std::min_element(r.begin(),r.end());
}
Cost cost(const Rotations& a, Mask b) {
    Cost c=0;
    for (auto v : a) c+=losses[std::popcount(v & b)];
    return c<=pair_limit ? c : forbidden;
}
Mask random_weight(int len, int k) {
    std::array<int,32> bits;
    std::iota(bits.begin(),bits.end(),0);
    std::shuffle(bits.begin(),bits.begin()+len,rng);
    Mask m=0;
    for(int i=0;i<k;++i) m |= uint32_t(1)<<bits[i];
    return m;
}
Mask flip(Mask m, bool one) {
    unsigned candidates=one? m : ~m;
    std::uniform_int_distribution<int> d(0,std::popcount(candidates)-1);
    for(int i=d(rng);i;--i) candidates&=candidates-1;
    return m^(candidates & -candidates);
}
Mask fourier_candidate() {
    std::array<double,32> value{};
    const int modes=1+rng()%5;
    for(int i=0;i<modes;++i) {
        const int f=rng()%16;
        double a=(int(rng()%10001)-5000)/5000.;
        double b=(int(rng()%10001)-5000)/5000.;
        for(int j=0;j<32;++j) value[j]+=a*cosine[f][j]+b*sine[f][j];
    }
    std::array<int,32> order;
    std::iota(order.begin(),order.end(),0);
    for(auto& v:value) v+=double(rng()%1000)/5000.;
    std::sort(order.begin(),order.end(),[&](int x,int y){return value[x]<value[y];});
    Mask word=0;
    for(int i=0;i<19;++i) word|=1u<<order[i];
    return word;
}
void construct_costs() {
    const long double p=19.L/32, h=21.L/19, l=11.L/13;
    for (int a=0;a<=32;++a){
        if (a>17 || a<6){ losses[a]=forbidden; continue; }
        const long double u=a/32.L;
        const long double v=h*l-(h-l)*(h-l)*(u-p*p)/(2*(p-u));
        const long double gap=(v-h*l)/(h*l);
        const long double centered=2*(p-u)*h*l*((1+gap)*std::log1p(gap)-gap)/std::log(2.L);
        losses[a]=std::llround(centered*scale);
    }
}
Cost total(const Bank& b) {
    Cost sum=0;
    for (int i=0;i<n;++i) {
        auto a=rotations(b[i]);
        for(int j=0;j<i;++j) sum+=cost(a,b[j]);
    }
    return sum;
}
void save(const Bank& b,const char* tag) {
    const Cost t=total(b);
    if (t>=global_best) return;
    global_best=t;
    std::ofstream out(output_name,std::ios::binary);
    for(auto v:b) for(int byte=0;byte<4;++byte) out.put(static_cast<char>(v>>(8*byte)));
    if(!out) throw std::runtime_error("write");
    std::cerr<<tag<<" "<<std::scientific<<static_cast<double>(t/(scale*32*8256))<<" scaled="<<t<<"\n";
}
Bank pool_search(const Bank& start, int poolsize, bool spectral=false) {
    std::set<Mask> poolset;
    for (auto x:start) poolset.insert(canonical(x));
    while (int(poolset.size())<poolsize) {
        Mask x;
        const int arm=rng()%5;
        if (spectral && arm<4) x=fourier_candidate();
        else if (arm<3) x=random_weight(32,19);
        else {
            const int span=1<<(1+rng()%4);
            const int active=std::clamp(int((19*span+16)/32)+(int(rng()%3)-1),1,span-1);
            Mask base=random_weight(span,active); x=0;
            for (int r=0;r<32;r+=span) x|=base<<r;
            while (std::popcount(x)!=19) x=flip(x,std::popcount(x)>19);
        }
        poolset.insert(canonical(x));
    }
    const std::vector<Mask> pool(poolset.begin(),poolset.end());
    std::vector<Cost> sums(poolsize);
    std::array<std::vector<Cost>,n> cols;
    std::array<int,n> chosen;
    Bank b=start;
    auto reset=[&](int i, int index) {
        b[i]=pool[index]; chosen[i]=index;
        auto r=rotations(b[i]);
        for(int z=0;z<poolsize;++z) {
            sums[z]-=cols[i][z]; cols[i][z]=cost(r,pool[z]); sums[z]+=cols[i][z];
        }
    };
    for (int i=0;i<n;++i) {
        cols[i].assign(poolsize,0);
        int id=std::lower_bound(pool.begin(),pool.end(),canonical(start[i]))-pool.begin();
        reset(i,id);
    }
    for (int iter=0;iter<400;++iter) {
        Cost best=0; int slot=-1,to=-1;
        for (int i=0;i<n;++i) {
            Cost old=sums[chosen[i]]-cols[i][chosen[i]];
            for (int z=0;z<poolsize;++z){
                Cost change=sums[z]-cols[i][z]-old;
                if(change<best){best=change;slot=i;to=z;}
            }
        }
        if(slot<0) {
            std::cout<<"pool "<<poolsize<<" "<<iter<<" stationary\n";
            break;
        }
        reset(slot,to);
        if(iter==399) std::cout<<"pool "<<poolsize<<" 400 limit\n";
        if(iter%50==49) save(b,"pool");
    }
    save(b,"pool-end"); return b;
}
Bank local_search(Bank b,int sweeps) {
    std::array<int,n> order;
    std::iota(order.begin(),order.end(),0);
    for(int pass=0;pass<sweeps;++pass){
        std::shuffle(order.begin(),order.end(),rng); int changes=0;
        for(int i:order) {
            auto evaluate=[&](Mask m,Cost limit) {
                auto r=rotations(m); Cost c=0;
                for(int j=0;j<n && c<limit;++j) if(i!=j) c+=cost(r,b[j]);
                return c;
            };
            const Mask initial=b[i]; Mask best=initial;
            Cost low=evaluate(best,INT64_MAX);
            for(int o=0;o<32;++o) if((initial>>o)&1)
                for(int z=0;z<32;++z) if(!((initial>>z)&1)) {
                    Mask test=initial^(1u<<o)^(1u<<z);
                    Cost c=evaluate(test,low);
                    if(c<low) {low=c; best=test;}
                }
            b[i]=best; changes+=(best!=initial);
        }
        save(b,"local");
        if(changes==0 || pass+1==sweeps)
            std::cout<<"local "<<sweeps<<" "<<pass+1<<" "<<(changes==0?"stationary":"limit")<<"\n";
        if(changes==0) break;
    }
    return b;
}
int main(int argc,char** argv) {
    const bool specified=argc==5 && std::string(argv[2])=="--cap-nanobits";
    if(argc!=2 && !(argc==3 && std::string(argv[2])=="--keep-worst") && !specified)
        throw std::runtime_error("expect bank [--keep-worst | --cap-nanobits integer output]");
    std::ifstream in(argv[1],std::ios::binary); Bank initial;
    for(auto& x:initial) {
        x=0;
        for(int i=0;i<4;++i) {
            int a=in.get(); if(a<0) throw std::runtime_error("short bank"); x|=Mask(a)<<(8*i);
        }
        if(std::popcount(x)!=19) throw std::runtime_error("weight");
    }
    construct_costs();
    if (specified) {
        const auto nano=std::stoll(argv[3]);
        if(nano<=0 || nano>=10000000) throw std::runtime_error("invalid pair cap");
        pair_limit=32000*nano;
        output_name=argv[4];
    }
    if(argc==3) {
        Cost threshold=0;
        for(int i=0;i<n;++i) {
            auto a=rotations(initial[i]);
            for(int j=0;j<i;++j) threshold=std::max(threshold,cost(a,initial[j]));
        }
        pair_limit=threshold;
        output_name="companion.bin";
    }
    for(int f=0;f<16;++f) for(int i=0;i<32;++i) {
        double angle=(f+1)*i*std::acos(-1.)/16.;
        cosine[f][i]=std::cos(angle); sine[f][i]=std::sin(angle);
    }
    std::cerr<<"baseline "<<static_cast<double>(total(initial)/(scale*32*8256))<<"\n";
    auto b=pool_search(initial,8192);
    b=local_search(b,6);
    b=pool_search(b,12288);
    b=local_search(b,6);
    b=pool_search(b,16384,true);
    b=local_search(b,16);
    b=pool_search(b,16384,true);
    local_search(b,16);
}
