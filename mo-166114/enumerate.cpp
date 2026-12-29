#include <iostream>
#include <string>
#include <cassert>
#include <algorithm>
#include <vector>
#include <bit>
using namespace std;
using M=unsigned;
int n;
M V,H[12],F[12];
vector<M> triples,quints;
bool possible[1<<12];
bool filter(){
    for(int i=0;i<n;++i) F[i]=V^(H[i]|(1u<<i));
    for(int i=0;i<n;++i) for(int j=0;j<n;++j)
        if(i!=j && !(F[i]&~F[j]))return false;
    // Two triples cannot have mutually orthogonal spans.
    for(M t:triples){
        M x=V;
        for(;t;t&=t-1) x&=F[countr_zero(t)];
        if(popcount(x)>=3)return false;
    }
    // Retain possible circuits until exchange pruning reaches a fixed point.
    vector<M> live;
    for(M s:quints){
        bool ok=true;
        for(M a=V^s;a;a&=a-1) if(popcount(H[countr_zero(a)]&s)<2){ok=false;break;}
        possible[s]=ok;
        if(ok)live.push_back(s);
    }
    bool changed=true;
    while(changed){
        changed=false;
        for(M s:live)if(possible[s]){
            for(M a=V^s;a;a&=a-1){
                bool ok=false;
                for(M b=s&H[countr_zero(a)];b;b&=b-1)
                    if(possible[s^(a&-a)^(b&-b)]){ok=true;break;}
                if(!ok){possible[s]=false;changed=true;break;}
            }
        }
    }
    for(int i=0;i<n;++i){
        M all=0,tight=0;
        for(M s:live)if(possible[s] && (s&(1u<<i))){
            all|=s;
            if(!(s&H[i]))tight|=s;
        }
        if(all!=V || (F[i]&~tight))return false;
    }
    return true;
}

#include <array>
#include <sstream>
using States=array<signed char,4096>;
struct Six{M b,opts;};
vector<Six> sixes;
vector<vector<M>> clauses;
vector<M> var;
long long sols=0,nodes=0;
void dfs(States d){
    ++nodes;
    // States by five-set mask. -1 absent, 0 undecided, 1 present.
    bool changed=true;
    M pick=0;
    while(changed){
        pick=0;
        unsigned best=999;
        changed=false;
        for(const auto& list:clauses){
            unsigned num=0;M cand=0;
            for(auto s:list){
                if(d[s]==1){num=10000;break;}
                if(!d[s]){++num;cand=s;}
            }
            if(!num)return;
            if(num==1){d[cand]=1;changed=true;}
            else if(num<best){best=num;pick=cand;}
        }
        // A six-set has zero or two present submasks, with adjacent omissions.
        for(auto [b,opts]:sixes){
            M plus=0,unknown=0;
            for(M a=opts;a;a&=a-1){
                int z=d[b^(a&-a)];
                if(z==1)plus|=a&-a;
                if(z==0)unknown|=a&-a;
            }
            if(popcount(plus)>2)return;
            if(popcount(plus)==2){
                if(!(plus&H[countr_zero(plus)]))return;
                for(M a=unknown;a;a&=a-1){d[b^(a&-a)]=-1;changed=true;}
            }else if(plus){
                M rem=unknown&H[countr_zero(plus)];
                if(!rem)return;
                for(M a=unknown^rem;a;a&=a-1){d[b^(a&-a)]=-1;changed=true;}
                unsigned num=popcount(rem);
                if(num==1){d[b^rem]=1;changed=true;}
                else if(num<best){best=num;pick=b^(rem&-rem);}
            }else{
                for(M a=unknown;a;a&=a-1)if(!(H[countr_zero(a)]&unknown)){
                    d[b^(a&-a)]=-1;changed=true;
                }
            }
        }
    }
    if(!pick)for(auto s:var)if(!d[s]){pick=s;break;}
    if(pick){
        d[pick]=1;dfs(d);
        d[pick]=-1;dfs(d);
    }else{
        ++sols;cout<<" ";
        for(auto s:var)if(d[s]==1)cout<<s<<",";
    }
}
int main(int argc,char**argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    assert(argc==2);n=stoi(argv[1]);assert(n>=5&&n<=12);V=(1u<<n)-1;
    vector<M> bs;
    for(M s=0;s<=V;++s){
        if(popcount(s)==3)triples.push_back(s);
        if(popcount(s)==5)quints.push_back(s);
        if(popcount(s)==6)bs.push_back(s);
    }
    string l;long long good=0,seen=0,passed=0;
    while(getline(cin,l)){
        assert(l.size()==1+(n*(n-1)/2+5)/6 && l[0]==63+n);
        fill(H,H+n,0u);
        int p=0;
        for(int j=0;j<n;++j)for(int i=0;i<j;++i,++p)
            if((l[1+p/6]-63)&(32>>(p%6))){H[i]|=1u<<j;H[j]|=1u<<i;}
        ++seen;
        if(!filter())continue;
        ++passed;
        var.clear();sixes.clear();clauses.clear();
        for(auto s:quints)if(possible[s])var.push_back(s);
        for(auto b:bs){
            M opts=0;
            for(M a=b;a;a&=a-1)if(possible[b^(a&-a)])opts|=a&-a;
            if(opts)sixes.push_back({b,opts});
        }
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j){
            M t=(1u<<i)|(1u<<j);vector<M> row;
            for(M s:var)if((s&t)==t && ((H[i]&(1u<<j))||!(H[i]&s)))row.push_back(s);
            clauses.push_back(row);
        }
        long long before=sols;
        dfs(States{});
        if(before!=sols){cout<<" "<<l<<endl;++good;}
    }
    cerr<<n<<" checked "<<seen<<" passed "<<passed<<" graphs "<<good<<" families "<<sols<<" nodes "<<nodes<<"\n";
}
