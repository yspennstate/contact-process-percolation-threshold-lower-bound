// Exact inclusion order on the through-relations of square tiles of side 2..5.
// Read integer orbit mass differences from boundary_relations --margins.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <vector>

using Word=uint64_t;
using Mask=uint32_t;
using Mass=int64_t;
constexpr Mass unit=Mass{1}<<58;

struct Relation {
    Word lo=0,hi=0;
    void add(int i) { if(i<64)lo|=Word{1}<<i;else hi|=Word{1}<<(i-64); }
    bool contains(Relation a)const {return !(a.lo&~lo) && !(a.hi&~hi);}
    int rank()const {return __builtin_popcountll(lo)+__builtin_popcountll(hi);}
    bool operator==(Relation a)const {return lo==a.lo && hi==a.hi;}
    template<typename F> void each(F f)const {
        for(Word w=lo;w;w&=w-1)f(__builtin_ctzll(w));
        for(Word w=hi;w;w&=w-1)f(64+__builtin_ctzll(w));
    }
};

// Encode every pair of distinct perimeter vertices and each corner's pair of ports.
static Relation relation(int l,Mask mask,int motion) {
    std::array<int,25> parent{};
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int v){while(parent[v]!=v)v=parent[v];return v;};
    for(int v=0;v<l*l;++v)if(mask&(Mask{1}<<v)){
        if(v%l && (mask&(Mask{1}<<(v-1))))parent[root(v)]=root(v-1);
        if(v>=l && (mask&(Mask{1}<<(v-l))))parent[root(v)]=root(v-l);
    }
    std::vector<int> component;
    std::vector<bool> corner;
    for(int v=0;v<l*l;++v){
        int x=v%l,y=v/l;
        if(x && x!=l-1 && y && y!=l-1)continue;
        corner.push_back((!x || x==l-1) && (!y || y==l-1));
        if(motion&1)std::swap(x,y);
        if(motion&2)x=l-1-x;
        if(motion&4)y=l-1-y;
        int w=x+l*y;
        component.push_back((mask&(Mask{1}<<w))?root(w):-1);
    }
    Relation r;
    int pos=0;
    for(unsigned a=0;a<component.size();++a){
        for(unsigned b=0;b<a;++b){
            if(component[a]>=0 && component[a]==component[b])r.add(pos);
            ++pos;
        }
        if(corner[a]){
            if(component[a]>=0)r.add(pos);
            ++pos;
        }
    }
    if(pos>128)throw std::runtime_error("relation too large");
    return r;
}

class Flow {
    struct Arc {int to,rev;Mass capacity;};
    std::vector<std::vector<Arc>> graph;
    std::vector<int> level,used;
    Mass send(int u,int t,Mass in){
        if(u==t)return in;
        for(int& i=used[u];i<(int)graph[u].size();++i){
            auto& e=graph[u][i];
            if(!e.capacity || level[e.to]!=level[u]+1)continue;
            Mass out=send(e.to,t,std::min(in,e.capacity));
            if(out){e.capacity-=out;graph[e.to][e.rev].capacity+=out;return out;}
        }
        return 0;
    }
public:
    explicit Flow(int n):graph(n),level(n),used(n){}
    void add(int u,int v,Mass cap){
        int i=graph[u].size(),j=graph[v].size();
        graph[u].push_back({v,j,cap});graph[v].push_back({u,i,0});
    }
    Mass solve(int s,int t){
        Mass total=0;
        for(;;){
            std::fill(level.begin(),level.end(),-1);
            std::queue<int> todo;todo.push(s);level[s]=0;
            while(!todo.empty()){
                int v=todo.front();todo.pop();
                for(auto const& e:graph[v])if(e.capacity && level[e.to]<0){
                    level[e.to]=level[v]+1;todo.push(e.to);
                }
            }
            if(level[t]<0)return total;
            std::fill(used.begin(),used.end(),0);
            while(Mass out=send(s,t,unit))total+=out;
        }
    }
    bool reachable(int v)const{return level[v]>=0;}
};

struct Orbit {
    Mask mask;
    Mass balance;
    std::array<Relation,8> images;
    int count=0,rank=0;
};

int main(int argc,char**argv){
    if(argc!=2)throw std::runtime_error("usage: full_order orbit_margins.tsv");
    std::ifstream in(argv[1]);
    int l=0,n=0;in>>l>>n;
    if(l<2 || l>5 || n<1)throw std::runtime_error("bad header");
    std::vector<Orbit> orbits(n);
    Mass net=0;
    for(auto& o:orbits){
        if(!(in>>o.mask>>o.balance))throw std::runtime_error("short record");
        net+=o.balance;
        for(int g=0;g<8;++g){
            auto r=relation(l,o.mask,g);
            if(std::find(o.images.begin(),o.images.begin()+o.count,r)==o.images.begin()+o.count)
                o.images[o.count++]=r;
        }
        o.rank=o.images[0].rank();
    }
    if(net)throw std::runtime_error("nonzero balance");
    std::sort(orbits.begin(),orbits.end(),[](auto const&a,auto const&b){return a.rank<b.rank;});

    // Look up all supersets by any required pair, taking the least frequent.
    std::array<std::vector<int>,128> index;
    for(int i=0;i<n;++i)for(int g=0;g<orbits[i].count;++g)
        orbits[i].images[g].each([&](int k){index[k].push_back(8*i+g);});
    int words=(n+63)/64;
    std::vector<Word> supersets(size_t(n)*words,0);
    for(int i=0;i<n;++i){
        Word* row=supersets.data()+size_t(i)*words;
        auto const& o=orbits[i];auto x=o.images[0];
        int key=-1;
        x.each([&](int k){if(key<0 || index[k].size()<index[key].size())key=k;});
        if(key<0){
            for(int j=i+1;j<n;++j)row[j/64]|=Word{1}<<(j%64);
        }else{
            auto const& ids=index[key];
            auto begin=std::lower_bound(ids.begin(),ids.end(),8*(i+1));
            for(auto p=begin;p!=ids.end();++p){
                int j=*p/8,g=*p%8;
                if(orbits[j].rank>o.rank && orbits[j].images[g].contains(x))
                    row[j/64]|=Word{1}<<(j%64);
            }
        }
    }
    for(auto& v:index)std::vector<int>().swap(v);
    int src=n,sink=n+1;
    Flow f(n+2);
    std::vector<Word> remain(words);
    std::vector<std::pair<int,int>> covers;
    Mass demand=0;
    for(int i=0;i<n;++i){
        auto row=supersets.data()+size_t(i)*words;
        std::copy(row,row+words,remain.begin());
        for(int w=i/64;w<words;++w)while(remain[w]){
            int j=64*w+__builtin_ctzll(remain[w]);
            f.add(i,j,unit);covers.emplace_back(i,j);
            remain[w]&=remain[w]-1;
            auto skip=supersets.data()+size_t(j)*words;
            for(int b=w;b<words;++b)remain[b]&=~skip[b];
        }
        auto d=orbits[i].balance;
        if(d>0){f.add(src,i,d);demand+=d;}
        if(d<0)f.add(i,sink,-d);
    }
    std::vector<Word>().swap(supersets);
    std::cout<<"classes="<<n<<" covers="<<covers.size()<<" demand="<<demand<<std::endl;
    auto sent=f.solve(src,sink);
    std::cout<<"sent="<<sent<<" deficit="<<demand-sent<<" verified="<<(sent==demand)<<'\n';
    if(sent<demand){
        std::vector<bool> minimal(n);
        for(int i=0;i<n;++i)minimal[i]=f.reachable(i);
        for(auto const& [i,j]:covers)if(f.reachable(i))minimal[j]=false;
        std::vector<int> counts(129);
        Mass gap=0;
        for(int i=0;i<n;++i){
            if(f.reachable(i))gap+=orbits[i].balance;
            if(minimal[i])++counts[orbits[i].rank];
        }
        if(gap!=demand-sent)throw std::runtime_error("invalid dual witness");
        std::cout<<"minimal upset orbit counts by rank";
        for(int r=0;r<=128;++r)if(counts[r])std::cout<<" "<<r<<"="<<counts[r];
        std::cout<<"\n";
    }
}
