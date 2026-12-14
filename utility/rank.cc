// Stratified repeated-report rank experiment on a ten-domain aggregate prior.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

constexpr int N=128, domains=10, length=32, looks=6;
constexpr int reps=16, paths=2048, cohorts=32;
using Scores=std::array<double,domains>;
using Ends=std::array<std::pair<int,int>,domains>;
using Grid=std::array<double,length*length>;
using Summary=std::array<std::array<double,4>,looks>;

std::pair<int,int> highest_two(const Scores& s) {
    int a=0,b=1;
    if(s[b]>s[a]) std::swap(a,b);
    for(int i=2;i<domains;++i) {
        if(s[i]>s[a]) { b=a; a=i; }
        else if(s[i]>s[b]) b=i;
    }
    return {a,b};
}

void record(std::array<double,4>& dest,int i,const Scores& native,const Scores& richer) {
    const auto [a,b]=highest_two(native);
    const auto [c,d]=highest_two(richer);
    // Integrate the richer receiver's Bayes gain under the common base measure.
    // Its advantage over the Y-only action is nonnegative on every draw.
    const double gain=(richer[c]+richer[d])-(richer[a]+richer[b]);
    if(gain < -1e-12) throw std::runtime_error("negative conditional regret");
    dest[i]+=native[a]+native[b];
    dest[i+1]+=std::max(0.0,gain);
}

// Prior-weighted mixture likelihood ratio against the generating law.
// Keep the unnormalized path statistics separate from the estimates.
struct Weights {
    double sum=0, sum2=0, largest=0;
    void observe(const Scores& scores) {
        double w=0;
        for(double score:scores) w+=score;
        sum+=w;
        sum2+=w*w;
        largest=std::max(largest,w);
    }
};

struct Cohort {
    Ends ends;
    std::vector<int> used;
    std::array<Grid,domains> raw{}, compressed{};
};

int main() {
    std::array<uint32_t,N> words;
    for(auto& w:words) std::cin>>w;
    Scores prior;
    for(double& p:prior) std::cin>>p;
    std::array<Cohort,cohorts> data;
    const double H=21./19, L=11./13, p=19./32;
    for(auto& c:data) {
        std::array<bool,N> seen{};
        for(int j=0;j<domains;++j) {
            auto& [i,k]=c.ends[j];
            std::cin>>i>>k;
            if(!std::cin || i<0 || i>=N || k>=N) throw std::runtime_error("input");
            seen[i]=true;
            if(k>=0) seen[k]=true;
            for(unsigned s=0;s<32;++s) for(unsigned t=0;t<32;++t) {
                const unsigned b=(words[i]>>s)&1, d=k<0?0:(words[k]>>t)&1;
                double w=(b?H:L)*(k<0?1.0:(d?H:L));
                c.raw[j][s*32+t]=w;
                if(k>=0 && b!=d) {
                    int u=std::popcount(words[i]&std::rotr(words[k],int((t-s)&31)));
                    if(u>17) throw std::runtime_error("ineligible");
                    const double v=u/32.0;
                    w-=(H-L)*(H-L)*(v-p*p)/(2*(p-v));
                }
                c.compressed[j][s*32+t]=w;
            }
        }
        for(int i=0;i<N;++i) if(seen[i]) c.used.push_back(i);
    }
    double memo[length+1][length+1]{};
    for(int m=1;m<=length;++m) for(int s=0;s<=m;++s) {
        const double r=std::ldexp(std::pow(3.0,s),-m);
        memo[m][s]=(3+5*r)/(5+3*r);
    }
    std::array<Summary,reps> output{};
    Weights diagnostic[reps][looks][4]{};
    #pragma omp parallel for schedule(static)
    for(int r=0;r<reps;++r) {
        std::mt19937_64 gen(245671093ull+41719ull*r);
        std::mt19937_64 noise(937490202ull+51217ull*r);
        for(const auto& c:data) for(int q=0;q<paths;++q) {
            std::array<unsigned,N> shifts{}, b{}, count{};
            for(int i:c.used) b[i]=(noise()&7)<3;
            Scores fresh=prior, compressed=prior, permanent=prior, historical{};
            for(int j=0;j<domains;++j) {
                auto [i,k]=c.ends[j];
                permanent[j]*=(b[i]?5./3:3./5)*(k<0?1.0:(b[k]?5./3:3./5));
            }
            for(int m=1;m<=length;++m) {
                for(int i:c.used) {
                    shifts[i]=gen()&31;
                    count[i]+=(noise()&3) < (b[i]?3u:2u);
                }
                for(int j=0;j<domains;++j) {
                    auto [i,k]=c.ends[j];
                    const unsigned idx=32*shifts[i]+(k<0?0:shifts[k]);
                    fresh[j]*=c.raw[j][idx];
                    compressed[j]*=c.compressed[j][idx];
                }
                if(!std::has_single_bit(static_cast<unsigned>(m))) continue;
                const int slot=std::countr_zero(static_cast<unsigned>(m));
                for(int j=0;j<domains;++j) {
                    auto [i,k]=c.ends[j];
                    historical[j]=prior[j]*memo[m][count[i]]*(k<0?1.0:memo[m][count[k]]);
                }
                diagnostic[r][slot][0].observe(fresh);
                diagnostic[r][slot][1].observe(compressed);
                diagnostic[r][slot][2].observe(historical);
                diagnostic[r][slot][3].observe(permanent);
                record(output[r][slot],0,fresh,compressed);
                record(output[r][slot],2,historical,permanent);
            }
        }
    }
    std::cout<<std::setprecision(17);
    std::cerr<<std::setprecision(17);
    for(int r=0;r<reps;++r) for(int i=0;i<looks;++i) {
        for(int k=0;k<4;++k) {
            const auto& d=diagnostic[r][i][k];
            std::cerr<<r<<" "<<(1<<i)<<" "<<k<<" "<<d.sum<<" "<<d.sum2<<" "<<d.largest<<"\n";
        }
        std::cout<<r<<" "<<(1<<i);
        for(double x:output[r][i]) std::cout<<" "<<x/(paths*cohorts);
        std::cout<<"\n";
    }
}
