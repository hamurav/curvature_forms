// Independent lower bounds for the Hilbert function of the curvature algebra.
// Compile with c++ -std=c++17 -O3 ranks.cpp -o ranks
// Example: ./ranks 322 complete 757 65521
// 'sizes' is a string of single digits. Counts are tested against the integer
// Schur support size for the same graph, calculated separately by counts.py.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>

#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using Mask=uint64_t;
using Scalar=uint16_t;
int prime;
int mod(long long v){int r=v%prime; return r<0?r+prime:r;}
int inverse(int x){
    assert(x>0 && x<prime);
    int r=1;
    for(int k=prime-2;k;k>>=1,x=mod(1LL*x*x)) if(k&1)r=mod(1LL*r*x);
    assert(r!=0);return r;
}
// A form is written in increasing order of its occupied bits.
// The first N bits are forward one-forms, the last N are reverse one-forms.
int wedgeSign(Mask a,Mask b){
    int s=0; assert(!(a&b));
    while(a){Mask bit=a&-a; s^=__builtin_parityll((bit-1)&b);a^=bit;}
    return s?-1:1;
}
using Poly=map<Mask,int>;
struct Generator { int deg; vector<pair<Mask,int>> terms; };
using Matrix=vector<vector<Poly>>;
Matrix multiply(const Matrix& a,const Matrix& b){
    int m=a.size();Matrix c(m,vector<Poly>(m));
    for(int i=0;i<m;++i)for(int k=0;k<m;++k)for(int j=0;j<m;++j)
        for(auto [x,v]:a[i][k]) for(auto [y,w]:b[k][j])
            if(!(x&y)) c[i][j][x|y]+=wedgeSign(x,y)*v*w;
    return c;
}
struct Edge {int i,j,base;};
struct Table {
    int rank=0;
    vector<Scalar> coeff;
};
struct Reduction {int first=-1, perm=-1, sign=0;};
// Image and sign of a wedge under a permutation of edge coordinates.
pair<int,int> transport(int a,const vector<int>& p){
    int r=0,s=1;
    for(;a;a&=a-1){
        int i=p[__builtin_ctz(a)];
        if(__builtin_parity((unsigned)r>>(i+1)))s=-s;
        r|=1<<i;
    }
    return {r,s};
}
int main(int argc,char** argv){
    if(argc!=5){cerr<<"usage: ranks sizes complete|path|del|contract support prime\n";return 1;}
    prime=stoi(argv[4]);
    assert(2<=prime && prime<=65521);
    for(int d=2;d*d<=prime;++d)assert(prime%d);
    string sizes=argv[1], mode=argv[2];
    const int bound=stoi(argv[3]);
    assert(mode=="complete" || mode=="path" || mode=="del" || mode=="contract");
    assert(mode!="del" || sizes=="2211");
    assert(mode!="contract" || sizes=="221");
    int k=sizes.size(),n=0,N=0;
    vector<int> a,base;
    for(char x:sizes){assert(x>='1' && x<='6');base.push_back(n);a.push_back(x-'0');n+=a.back();}
    vector<Edge> es;
    for(int i=0;i<k;++i)for(int j=i+1;j<k;++j){
        if(mode=="path"&&i+1!=j)continue;
        if(mode=="del"&&i==k-2&&j==k-1)continue;
        int m=(mode=="contract"&&j==k-1)?2:1;
        for(int c=0;c<m;++c){es.push_back({i,j,N});N+=a[i]*a[j];}
    }
    assert(N<=20 && n+es.size()<=16);
    // No coordinate or edge can occur 16 times in one forward mask.
    for(int i=0;i<k;++i){
        int degree=0;
        for(auto [u,v,first]:es){
            assert(a[u]*a[v]<16);
            if(u==i)degree+=a[v];
            if(v==i)degree+=a[u];
        }
        assert(degree<16);
    }
    vector<Matrix> Q; for(int m:a)Q.emplace_back(m,vector<Poly>(m));
    vector<Mask> key;
    for(int c=0;c<(int)es.size();++c){
        auto [i,j,b]=es[c];
        for(int u=0;u<a[i];++u)for(int v=0;v<a[j];++v){
            int t=b+u*a[j]+v;
            key.push_back((Mask(1)<<(4*(base[i]+u)))-(Mask(1)<<(4*(base[j]+v)))+(Mask(1)<<(4*(n+c))));
            for(int w=0;w<a[i];++w)
                Q[i][u][w][(Mask(1)<<t)|(Mask(1)<<(N+b+w*a[j]+v))]+=1;
            for(int w=0;w<a[j];++w)
                Q[j][v][w][(Mask(1)<<(N+t))|(Mask(1)<<(b+u*a[j]+w))]-=1;
        }
    }
    vector<Generator> gens;
    for(int i=0;i<k;++i){
        Matrix power=Q[i];
        for(int d=1;d<=a[i];++d){
            if(d>1)power=multiply(power,Q[i]);
            Poly tr;
            for(int u=0;u<a[i];++u)for(auto [x,v]:power[u][u])tr[x]+=v;
            Generator g{d,{}};
            for(auto [x,v]:tr)if(v)g.terms.emplace_back(x,v);
            if(!g.terms.empty())gens.push_back(std::move(g));
        }
    }
    // Simultaneously permuting indices inside a block preserves every trace.
    vector<vector<int>> ps(1,vector<int>(n));
    iota(ps[0].begin(),ps[0].end(),0);
    for(int i=0;i<k;++i){
        vector<vector<int>> more;
        for(auto p:ps){do {more.push_back(p);}while(next_permutation(p.begin()+base[i],p.begin()+base[i]+a[i]));}
        ps.swap(more);
    }
    vector<vector<int>> perm,inv;
    for(auto& p:ps){
        vector<int> q(N),r(N);
        for(auto [i,j,b]:es)for(int u=0;u<a[i];++u)for(int v=0;v<a[j];++v){
            int t=b+u*a[j]+v;
            q[t]=b+(p[base[i]+u]-base[i])*a[j]+p[base[j]+v]-base[j];
            r[q[t]]=t;
        }
        perm.push_back(q);inv.push_back(r);
    }
    int M=1<<N;
    vector<Reduction> red(M);
    vector<int> pos(M),offset(M);
    vector<Mask> weights(M);
    unordered_map<Mask,vector<int>> buckets;
    for(int x=0;x<M;++x){
        if(x)weights[x]=weights[x&(x-1)]+key[__builtin_ctz(x)];
        auto& v=buckets[weights[x]];pos[x]=v.size();v.push_back(x);
    }
    // Keep one forward mask f per orbit. A reverse mask r must have
    // the same torus weight and count on each edge as f.
    vector<vector<Mask>> rows(N+1);
    for(int f=0;f<M;++f)if(red[f].first<0){
        for(int h=0;h<(int)perm.size();++h){
            auto [x,s]=transport(f,perm[h]);
            if(red[x].first<0)red[x]={f,h,s};
        }
        int d=__builtin_popcount(f);
        offset[f]=rows[d].size();
        for(int r:buckets[weights[f]]){
            assert(__builtin_popcount(r)==d);
            rows[d].push_back(f|(Mask(r)<<N));
        }
    }
    vector<Table> basis(N+1);
    basis[0]={1,{1}};

    cerr.tie(nullptr);
    cerr.unsetf(ios::unitbuf);
    int total=1;
    cout<<sizes<<" "<<mode<<" "<<prime<<"  1"<<flush;
    for(int d=1;d<=N;++d){
        int count=rows[d].size(), width=0;
        for(auto& g:gens)if(g.deg<=d)width+=basis[d-g.deg].rank;
        // Each candidate column is a generator times a previously retained
        // product. Compute coefficients by wedge convolution in one row.
        vector<long long> buf(width);
        auto row=[&](int id){
            fill(buf.begin(),buf.end(),0);
            Mask x=rows[d][id];
            int shift=0;
            for(auto& g:gens)if(g.deg<=d){
                const auto& prev=basis[d-g.deg];
                if(!prev.rank)continue;
                for(auto [m,v]:g.terms)if((m&x)==m){
                    Mask y=m^x;
                    int f=y&(M-1),r=y>>N;
                    auto [fc,h,s]=red[f];
                    auto [rc,t]=transport(r,inv[h]);
                    assert(weights[fc]==weights[rc]);
                    int id2=offset[fc]+pos[rc];
                    assert(rows[d-g.deg][id2]==(fc|(Mask(rc)<<N)));
                    const Scalar* src=prev.coeff.data()+size_t(id2)*prev.rank;
                    int factor=v*s*t*wedgeSign(m,y);
                    for(int l=0;l<prev.rank;++l)buf[shift+l]+=1LL*factor*src[l];
                }
                shift+=prev.rank;
            }
        };
        // Independence on the diagonal rows f=r suffices as a lower bound.
        // All rows, including off-diagonal rows, are used in intermediate products.
        vector<vector<Scalar>> piv(width);
        vector<int> keep;
        assert(width<10000);
        for(int z=0;z<count;++z){
            Mask x=rows[d][z];
            if((x>>N)!=(x&(M-1)))continue;
            row(z);
            for(int j=0;j<width;++j){
                int w=mod(buf[j]);if(!w)continue;
                if(piv[j].empty()){
                    int invw=inverse(w);
                    piv[j].resize(width);
                    for(int l=j;l<width;++l)piv[j][l]=mod(1LL*invw*mod(buf[l]));
                    // Identify the row, the retained column and its nonzero pivot.
                    cerr<<sizes<<" "<<mode<<" "<<prime<<" "<<d<<" "<<(x>>N)<<" "<<j<<" "<<w<<"\n";
                    keep.push_back(j);break;
                }
                for(int l=j+1;l<width;++l)buf[l]-=1LL*w*piv[j][l];
            }
        }
        int rank=keep.size();
        total+=rank;
        cout<<","<<rank<<flush;
        auto& tab=basis[d];tab.rank=rank;
        tab.coeff.resize(size_t(rank)*count);
        for(int j=0;j<count;++j){
            row(j);
            for(int l=0;l<rank;++l)tab.coeff[size_t(j)*rank+l]=mod(buf[keep[l]]);
        }
        if(d>=*max_element(a.begin(),a.end()))basis[d-*max_element(a.begin(),a.end())]=Table{};
    }
    cout<<"  "<<total<<" / "<<bound<<(total==bound?" MATCH":" REVIEW")<<endl;
    return total==bound?0:2;
}
