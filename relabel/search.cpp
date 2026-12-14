// Search for cyclic orderings. The rational certificates are computed separately.
#include <algorithm>
#include <cmath>
#include <string>
#include <iostream>
#include <fstream>
#include <random>
#include <numeric>
#include <map>
#include <vector>
using namespace std;
constexpr int n=128;
int orb[n][n];
double cost[n][n];
int main(int argc, char** argv){
    if(argc!=5) return 1;
    const int m=stoi(argv[2]), tries=stoi(argv[3]);
    if(m<4 || m>128 || (m&(m-1))) return 1;
    unsigned int bank[n];
    ifstream in(argv[1],ios::binary);
    if(!in.read((char*)bank,sizeof(bank)))return 2;
    double avg=0;
    map<int,int> named;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        int a=i/m, b=j/m, d=(j-i)%m;
        if(a==b)d=min(d,m-d);
        int key=(a*n+b)*n+d;
        if(!named.count(key)){int ix=named.size(); named[key]=ix;}
        orb[i][j]=orb[j][i]=named[key];
        const double p=19./32,H=21./19,L=11./13;
        double score=0;
        unsigned w=bank[i];
        for(int r=0;r<32;r++, w=(w>>1)|(w<<31)){
            double z=__builtin_popcount(w&bank[j])/32.;
            double c=(1-z*H*H-(1-2*p+z)*L*L)/(2*(p-z));
            score+=2*(p-z)*c*log2(c/(H*L))*1e6/32;
        }
        avg+=score;
        cost[i][j]=cost[j][i]=score;
    }
    int len=named.size();
    vector<double> count(len),sum(len),deltas(len);
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)count[orb[i][j]]++;
    avg/=8128;
    for(auto& z:count)z=1./z;
    mt19937 rng(17351);
    auto unif=[&](){return (rng()+0.5)/4294967296.;};
    double best=1e9;
    int pi[n];
    for(int rep=0;rep<tries;rep++){
        iota(pi,pi+n,0);
        for(int i=n-1;i>0;--i)swap(pi[i],pi[rng()%(i+1)]);
        fill(sum.begin(),sum.end(),-avg);
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)sum[orb[i][j]]+=cost[pi[i]][pi[j]]*count[orb[i][j]];
        constexpr int rounds=300000;
        for(int t=0;t<rounds;t++){
            int a=rng()%n,b=rng()%n;
            if(a==b)continue;
            double progress=double(t)/rounds;
            double temp=1.8*exp(-progress*10.0);
            double target=(0.62-0.28*progress)*sqrt(32./m);
            fill(deltas.begin(),deltas.end(),0.);
            for(int i=0;i<n;i++)if(i!=a && i!=b){
                double delta=cost[pi[i]][pi[b]]-cost[pi[i]][pi[a]];
                deltas[orb[i][a]]+=delta;
                deltas[orb[i][b]]-=delta;
            }
            double diff=0,top=-1e9;
            for(int j=0;j<len;j++){
                deltas[j]*=count[j];
                double v=sum[j],w=v+deltas[j];
                double x=max(0.,v-target),y=max(0.,w-target);
                diff+=(y*y-x*x)+.004*(w*w-v*v);
                top=max(top,w);
            }
            if(top+avg<best){
                best=top+avg;
                swap(pi[a],pi[b]);
                ofstream out(argv[4],ios::binary);
                for(int z:pi)out.put((char)z);
                swap(pi[a],pi[b]);
            }
            if(diff<=0 || exp(-diff/temp)>unif()){
                swap(pi[a],pi[b]);
                for(int j=0;j<len;j++)sum[j]+=deltas[j];
            }
        }
    }
    cerr<<argv[1]<<" "<<m<<" "<<len<<" orbits, heuristic "<<best<<" mean "<<avg<<endl;
}
