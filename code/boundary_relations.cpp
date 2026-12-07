// Compare the through-connections of wired contact-process tiles and iid site tiles.
// L<=4 uses labeled states and forward updates. L=5 reads a D4 law checkpoint.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Mask=uint32_t;
using Mass=int64_t;
using Wide=__int128_t;
constexpr Mass unit=Mass{1}<<58;

// With at most 25 sites and 31-bit positive factors, these products fit in 1024 bits.
// Binary long division returns floor(2^58 * num/den) for a single configuration.
static Mass product_mass(int sites,int occupied,int a,int b) {
    using Big=std::array<uint32_t,32>;
    auto multiply=[](Big& x,uint32_t factor) {
        uint64_t carry=0;
        for(int i=31;i>=0;--i) {
            uint64_t term=uint64_t(x[i])*factor+carry;
            x[i]=uint32_t(term);carry=term>>32;
        }
        if(carry)throw std::runtime_error("product too large");
    };
    Big num{},den{};num.back()=den.back()=1;
    for(int j=0;j<sites;++j) {multiply(num,j<occupied?a:b-a);multiply(den,b);}
    Mass result=0;
    for(int k=0;k<58;++k) {
        multiply(num,2);result*=2;
        if(num>=den) {
            ++result;
            uint64_t borrow=0;
            for(int i=31;i>=0;--i) {
                uint64_t sub=uint64_t(den[i])+borrow;
                borrow=uint64_t(num[i])<sub;
                num[i]=uint32_t(uint64_t(num[i])-sub);
            }
        }
    }
    return result;
}

struct Key {
    uint64_t groups;
    uint16_t active;
    bool operator==(const Key& b) const {return groups==b.groups && active==b.active;}
};
struct KeyHash {
    size_t operator()(const Key& a) const {
        uint64_t z=a.groups+0x9e3779b97f4a7c15ULL*a.active;
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
        z=(z^(z>>27))*0x94d049bb133111ebULL;
        return z^(z>>31);
    }
};

// FIFO push-relabel. Only supply at the source is saturated at initialization.
class Transport {
    struct Link {int to,rev; Mass capacity;};
    std::vector<std::vector<Link>> adj;
public:
    explicit Transport(int n):adj(n) {}
    void link(int u,int v,Mass capacity) {
        int i=adj[u].size(), j=adj[v].size();
        adj[u].push_back({v,j,capacity});
        adj[v].push_back({u,i,0});
    }
    Mass value(int s,int t) {
        int n=adj.size();
        std::vector<int> height(n),current(n);
        std::vector<Mass> excess(n);
        std::queue<int> queue;
        auto push=[&](int u,Link& e,Mass amount) {
            if (e.to!=s && e.to!=t && !excess[e.to]) queue.push(e.to);
            excess[e.to]+=amount;
            excess[u]-=amount;
            e.capacity-=amount;
            adj[e.to][e.rev].capacity+=amount;
        };
        for (auto& e:adj[s]) if (e.capacity) push(s,e,e.capacity);
        // Exact reverse distances are valid initial heights and remove long start-up scans.
        auto global_heights=[&] {
            std::fill(height.begin(),height.end(),n+1);
            std::fill(current.begin(),current.end(),0);
            std::queue<int> bfs;
            height[t]=0; bfs.push(t); height[s]=n;
            while (!bfs.empty()) {
                int v=bfs.front();bfs.pop();
                for (auto const& e:adj[v])
                    if (height[e.to]==n+1 && adj[e.to][e.rev].capacity) {
                        height[e.to]=height[v]+1;bfs.push(e.to);
                    }
            }
        };
        global_heights();
        while (!queue.empty()) {
            int u=queue.front();queue.pop();
            while (excess[u]) {
                int& k=current[u];
                if (k==(int)adj[u].size()) {
                    int minimum=2*n+2;
                    for (auto const& e:adj[u]) if (e.capacity) minimum=std::min(minimum,height[e.to]);
                    if (minimum>=2*n+2) throw std::runtime_error("stranded mass");
                    height[u]=minimum+1;k=0;
                } else {
                    Link& e=adj[u][k];
                    if (e.capacity && height[u]==height[e.to]+1)
                        push(u,e,std::min(excess[u],e.capacity));
                    else ++k;
                }
            }

        }
        return excess[t];
    }
};

struct Square {
    int l,n,perimeter;
    Mask size,full,left=0,right=0,corners=0;
    bool quotient;
    std::vector<int> boundary;
    std::vector<Mask> adj;
    std::array<std::array<std::array<Mask,256>,4>,8> lookup{};
    std::vector<std::array<uint16_t,8>> boundary_action;
    std::vector<uint8_t> minimizing;
    static int pop(Mask m){return __builtin_popcount(m);}
    Square(int side,bool use_group):l(side),n(l*l),perimeter(4*l-4),size(Mask{1}<<n),
        full(size-1),quotient(use_group),boundary(n,-1),adj(n),boundary_action(1<<perimeter),
        minimizing(1<<perimeter) {
        int index=0;
        for (int v=0;v<n;++v) {
            int x=v%l,y=v/l;
            if (!x) left|=Mask{1}<<v;
            if (x==l-1) right|=Mask{1}<<v;
            if (!x || x==l-1 || !y || y==l-1) boundary[v]=index++;
            if ((!x || x==l-1) && (!y || y==l-1)) corners|=Mask{1}<<v;
            for (int w=0;w<n;++w) if (std::abs(w%l-x)+std::abs(w/l-y)==1)
                adj[v]|=Mask{1}<<w;
        }
        for (int g=0;g<8;++g) {
            std::array<uint16_t,16> port_map{};
            for (int v=0;v<n;++v) {
                int x=(g&1)?v/l:v%l, y=(g&1)?v%l:v/l;
                if (g&2)x=l-1-x;
                if (g&4)y=l-1-y;
                int w=x+l*y;
                for (int s=0;s<256;++s) if (s&(1<<(v%8)))
                    lookup[g][v/8][s]|=Mask{1}<<w;
                if (boundary[v]>=0) port_map[boundary[v]]=1<<boundary[w];
            }
            for (unsigned s=1;s<boundary_action.size();++s)
                boundary_action[s][g]=boundary_action[s&(s-1)][g]|port_map[__builtin_ctz(s)];
        }
        for (unsigned s=0;s<boundary_action.size();++s) {
            uint16_t best=*std::min_element(boundary_action[s].begin(),boundary_action[s].end());
            for (int g=0;g<8;++g) if (boundary_action[s][g]==best) minimizing[s]|=1<<g;
        }
    }
    Mask image(Mask m,int g)const {
        auto const& t=lookup[g];
        return t[0][m&255]|t[1][(m>>8)&255]|t[2][(m>>16)&255]|t[3][m>>24];
    }
    Key key(Mask mask)const {
        Mask unseen=mask;
        uint16_t groups[16],active=0;
        int count=0;
        while (unseen) {
            Mask c=unseen&-unseen,old=0;
            while (c!=old) {
                old=c;
                c|=unseen&(((c&~right)<<1)|((c&~left)>>1)|(c<<l)|(c>>l));
            }
            if ((c&corners) || pop(c)>=2) {
                uint16_t p=0;
                for (Mask v=c;v;v&=v-1) {
                    int idx=boundary[__builtin_ctz(v)];
                    if (idx>=0) p|=1<<idx;
                }
                if (p && ((c&corners) || (p&(p-1)))) {groups[count++]=p;active|=p;}
            }
            unseen^=c;
        }
        int candidates=quotient?minimizing[active]:1;
        uint16_t active_image=boundary_action[active][__builtin_ctz((unsigned)candidates)];
        uint64_t best=UINT64_MAX;
        for (int gs=candidates;gs;gs&=gs-1) {
            int g=__builtin_ctz((unsigned)gs);
            uint64_t code=0;
            for (int i=0;i<count;++i) {
                unsigned p=boundary_action[groups[i]][g];
                uint64_t id=__builtin_ctz(p);
                for (;p;p&=p-1) code|=id<<(4*__builtin_ctz(p));
            }
            best=std::min(best,code);
        }
        return {best,active_image};
    }
};

static std::vector<Mass> direct_law(const Square& sq,int a,int b,int times) {
    if (a<1 || b<1 || a>10000 || b>10000 || 2*a>b || times<=0)
        throw std::runtime_error("invalid uniformization parameters");
    int D=sq.n*(b+4*a);
    // Upper-round a product parameter 2/3 from above by anchoring the deficit at full.
    std::vector<Mass> m(sq.size);
    std::vector<Wide> sum(sq.size);
    Mass denom=1, residual=unit;
    for (int v=0;v<sq.n;++v) denom*=3;
    for (Mask i=0;i<sq.size;++i) {m[i]=(Wide(unit)<<sq.pop(i))/denom;residual-=m[i];}
    m[sq.full]+=residual;
    for (int k=0;k<times;++k) {
        std::fill(sum.begin(),sum.end(),0);
        for (Mask i=0;i<sq.size;++i) {
            int stay=D;
            for (int v=0;v<sq.n;++v) {
                Mask bit=Mask{1}<<v;
                int rate=(i&bit)?b:a*(4-sq.pop(sq.adj[v]&~i));
                stay-=rate;
                sum[i^bit]+=Wide(rate)*m[i];
            }
            sum[i]+=Wide(stay)*m[i];
        }
        for (Mask i=0;i<sq.size;++i) m[i]=sum[i]/D;
    }
    m[sq.full]+=unit-std::accumulate(m.begin(),m.end(),Mass{0});
    return m;
}

int main(int argc,char** argv) {
    std::string margins;
    bool export_source=false;
    int num_p=5,den_p=9;
    if (argc>=4 && (std::string(argv[argc-2])=="--margins" || std::string(argv[argc-2])=="--source")) {
        margins=argv[argc-1];
        export_source=std::string(argv[argc-2])=="--source";
        argc-=2;
    }
    if (argc>=5 && std::string(argv[argc-3])=="--target") {
        num_p=std::stoi(argv[argc-2]);den_p=std::stoi(argv[argc-1]);argc-=3;
        if (num_p<=0 || num_p>=den_p)throw std::runtime_error("invalid target probability");
    }
    if (argc!=3 && argc!=5) throw std::runtime_error("use 5 checkpoint.bin or L a b updates");
    int L=std::stoi(argv[1]);
    if (L<2 || L>5 || (L==5)!=(argc==3)) throw std::runtime_error("unsupported mode");
    bool quotient=L==5;
    bool grouped=quotient || !margins.empty();
    Square sq(L,grouped);
    std::ifstream in;
    std::vector<Mass> m;
    if (quotient) {in.open(argv[2],std::ios::binary);if (!in) throw std::runtime_error("missing checkpoint");}
    else m=direct_law(sq,std::stoi(argv[2]),std::stoi(argv[3]),std::stoi(argv[4]));
    std::vector<int> class_id(sq.size,-1);
    std::unordered_map<Key,int,KeyHash> dict;
    std::vector<Mask> rep;
    std::vector<int> head,next;
    std::vector<Mass> difference;
    std::vector<Mask> first_mask;
    std::vector<Mass> product(sq.n+1);
    for (int i=0;i<=sq.n;++i) product[i]=product_mass(sq.n,i,num_p,den_p);
    Mass total_in=0,total_product=0;
    for (Mask i=0;i<sq.size;++i) if (class_id[i]==-1) {
        Key k=sq.key(i);
        auto result=dict.emplace(k,dict.size());
        int id=result.first->second;
        if (result.second) {head.push_back(-1);difference.push_back(0);first_mask.push_back(i);}
        next.push_back(head[id]);head[id]=rep.size();rep.push_back(i);
        int multiplicity=0;
        for (int g=0;g<(grouped?8:1);++g) {
            Mask img=sq.image(i,g);
            if (class_id[img]<0) {class_id[img]=id;++multiplicity;}
            else if (class_id[img]!=id) throw std::runtime_error("inconsistent action");
        }
        Mass w=0;
        if (quotient) {
            Mask rep_read=UINT32_MAX;
            in.read(reinterpret_cast<char*>(&rep_read),sizeof(Mask));
            in.read(reinterpret_cast<char*>(&w),sizeof(Mass));
            if (!in || rep_read!=i || w<0) throw std::runtime_error("checkpoint record mismatch");
        } else w=m[i];
        Mass t=product[sq.pop(i)];
        difference[id]+=multiplicity*(export_source?w:w-t);
        total_in+=multiplicity*w;total_product+=multiplicity*t;
    }
    if (total_in!=unit || total_product>unit || (quotient && in.peek()!=EOF))
        throw std::runtime_error("unbalanced input");
    if (!export_source)difference[class_id[0]]-=unit-total_product;
    int num=dict.size(),src=num,sink=num+1;
    std::cout<<"classes="<<num<<" representatives="<<rep.size()<<std::endl;
    if (!margins.empty()) {
        std::ofstream out(margins);
        out<<L<<" "<<num<<"\n";
        for (int id=0;id<num;++id) out<<first_mask[id]<<" "<<difference[id]<<"\n";
        if (!out) throw std::runtime_error("cannot save orbit margins");
        return 0;
    }
    dict.clear();dict.rehash(0);
    Transport flow(num+2);
    Mass demand=0;size_t links=0;
    std::vector<int> seen(num,-1);
    for (int id=0;id<num;++id) {
        for (int ix=head[id];ix>=0;ix=next[ix]) {
            Mask mask=rep[ix];
            for (Mask free=sq.full^mask;free;free&=free-1) {
                int target=class_id[mask|(free&-free)];
                if (target!=id && seen[target]!=id) {
                    seen[target]=id;flow.link(id,target,unit);++links;
                }
            }
        }
        Mass val=difference[id];
        if (val>0) {flow.link(src,id,val);demand+=val;}
        if (val<0) flow.link(id,sink,-val);
    }
    class_id.clear();class_id.shrink_to_fit();
    Mass sent=flow.value(src,sink);
    std::cout<<"relations="<<links<<" demand="<<demand<<" sent="<<sent
             <<" deficit="<<demand-sent<<" verified="<<(sent==demand)<<std::endl;
}
