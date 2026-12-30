// A001200 (unlabeled) and A056642 (labeled, n >= 1).
// Exact counting with Burnside's lemma and residual graphs. No external libraries.
// Build: g++ -O3 -march=native -std=c++17 A001200.cpp -o linear
// Run:   ./linear 14
//        ./linear 15 --all --cycles 2> cycles.csv
//        ./linear 12 --alternate
//
// Graphs use bit sets of neighbors. Each line is a clique. Every pair of
// points must be in precisely one clique, including those of size two.
// Counts are integral. The program checks arithmetic on counts, the class
// sizes, Burnside divisibility, and the OEIS prefix (through n=14).
//
// Main references:
// https://oeis.org/A001200 and https://oeis.org/A056642
// https://github.com/vepirson/A001200 (independent enumerative results).
// All computation below is by counting, without generating representatives
// of the final isomorphism classes. Intended range 0 <= n <= 15 only.

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U = unsigned __int128;

static string decimal(U x) {
    string s;
    do {s.push_back(char('0' + x%10)); x/=10;} while (x);
    reverse(s.begin(),s.end());
    return s;
}
static inline U add_count(U a, U b) {
    U r;
    if (__builtin_add_overflow(a,b,&r)) throw overflow_error("count addition");
    return r;
}
static inline U mul_count(U a, U b) {
    U r;
    if (__builtin_mul_overflow(a,b,&r)) throw overflow_error("count multiplication");
    return r;
}
static bool alternate = false;

// Phase 1. F(G) counts partitions of E(G) into the edge sets of cliques.
// There is exactly one way to cover no edges. At v, the lines through v,
// with v removed, partition N(v) into cliques. Remove v and consume all
// edges of these blocks. Different partitions are disjoint cases, and
// every completion of the remaining graph gives a unique solution.
namespace identity_dp {
constexpr int N=15;
using M=unsigned;
inline int bit(M x){return __builtin_ctz(x);}
inline int deg(M x){return __builtin_popcount(x);}
inline M low(M x){return x&-x;}
struct Hash{
    size_t operator()(U x) const {
        uint64_t a = uint64_t(x) ^ uint64_t(x>>64)*0x9e3779b185ebca87ULL;
        a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
        a=(a^(a>>27))*0x94d049bb133111ebULL;
        return a^(a>>31);
    }
};
unordered_map<U,U,Hash> memo[N+1];

struct Canon {
    const M* a;
    // Begin with degree classes. For each possible next vertex in the
    // first cell, refine each remaining cell by nonadjacency/adjacency.
    // The row for this split consists of runs of zeros then ones.
    // Keep the least complete upper triangle, skipping equivalent twins.
    // This is an exact key, not a hash fingerprint. n is the table index.
    U encode(M* cells, int len,int left,U code) {
        while(left>1){
            M choices=cells[0];
            if((choices&(choices-1))==0){
                int i=bit(choices);
                M b=a[i]; M next[N]; int t=0;
                for(int j=1;j<len;++j){
                    M c=cells[j], e=c&b, f=c&~b;
                    if(f) next[t++]=f;
                    if(e) next[t++]=e;
                    code=(code<<deg(c)) | ((1u<<deg(e))-1);
                }
                memcpy(cells,next,t*sizeof(M));
                len=t; --left;
            }else{
                U best=~U(0);
                while(choices){
                    M u=low(choices); choices-=u; M b=a[bit(u)];
                    for(M z=choices;z;z&=z-1)
                        if(!((b^a[bit(z)])&~(u|low(z)))) choices^=low(z);
                    M next[N]; int t=0; U h=code;
                    for(int j=0;j<len;j++){
                        M c=cells[j]&~u,e=c&b,f=c&~b;
                        if(f) next[t++]=f;
                        if(e) next[t++]=e;
                        h=(h<<deg(c)) | ((1u<<deg(e))-1);
                    }
                    best=min(best,encode(next,t,left-1,h));
                }
                return best;
            }
        }
        return code;
    }
    U key(int n){
        M groups[N]={},cells[N];int t=0;
        for(int i=0;i<n;i++)groups[deg(a[i])]|=1u<<i;
        for(int i=0;i<n;i++) if(groups[i])cells[t++]=groups[i];
        return encode(cells,t,n,0);
    }
};
U solve(int n,const M* a);
struct Step {
    int n;
    M adj[N], twins[N];
    // Choose the block of the least remaining neighbor. Members must form a clique.
    U partitions(M rest){
        if(!(rest&(rest-1)))return solve(n,adj);
        M b=low(rest);
        return extend(rest, b, (rest^b)&adj[bit(b)]);
    }
    // Enumerate every possible next clique once. Options in the same
    // twin class can be selected in binomially many interchangeable ways.
    // In a class of nonadjacent twins at most one vertex can be chosen.
    U extend(M rest,M block,M options){
        U s=0;
        if(block&(block-1)){
            for(M t=block;t;t&=t-1) adj[bit(t)]^=block^low(t);
            s=partitions(rest^block);
            for(M t=block;t;t&=t-1) adj[bit(t)]^=block^low(t);
        }else s=partitions(rest^block);
        while(options){
            M b=low(options); int i=bit(b);
            M eq=options&twins[i];
            options^=eq;
            if(eq==b)s=add_count(s,extend(rest,block|b,options&adj[i]));
            else{
                int d=deg(eq), mult=1;
                M taken=0;
                for(int k=1;k<=d;k++){
                    M e=low(eq);eq^=e;taken|=e;
                    mult=mult*(d-k+1)/k;
                    s=add_count(s,mul_count(mult,extend(rest,block|taken,options&adj[i])));
                    if(!(adj[i]&eq))break;
                }
            }
        }
        return s;
    }
    U run(int size,const M* a,int v){
        n=size-1;
        auto del=[v](M row){ M l=(1u<<v)-1; return (row&l)|((row>>1)&~l); };
        for(int i=0,j=0;i<size;i++) if(i!=v) adj[j++]=del(a[i]);
        M nb=del(a[v]);
        for(M k=nb;k;k&=k-1){
            int i=bit(k); M g=low(k);
            for(M j=k&(k-1);j;j&=j-1){
                if(!((adj[i]^adj[bit(j)])&~(low(k)|low(j)))) g|=low(j);
            }
            twins[i]=g;
        }
        return partitions(nb);
    }
};
U solve(int n,const M* a) {
    if(n<3)return 1;
    int v=0;
    for(int i=1;i<n;i++) if(deg(a[i])<deg(a[v]) || (alternate && deg(a[i])==deg(a[v]))) v=i;
    if(n==3)return 1+(deg(a[v])==2);
    if(deg(a[v])<2){
        Step t;
        return t.run(n,a,v);
    }
    U k=Canon{a}.key(n);
    auto it=memo[n].find(k);
    if(it!=memo[n].end())return it->second;
    Step t;
    U val=t.run(n,a,v);
    memo[n].emplace(k,val);
    return val;
}
// In a complete graph, group the partitions by their block sizes.
U root(int m,int lo,int used,M* adj,U mult){
    if(used==m)return mul_count(mult,solve(m,adj));
    U result=0;
    for(int d=lo;d<=m-used;d++){
        M b=((1u<<d)-1)<<used;
        for(int i=used;i<used+d;i++)adj[i]=((1u<<m)-1)^b;
        int same=0;
        for(int i=0;i<used;i++)if(m-deg(adj[i])==d)same++;
        unsigned long long bin=1;
        for(int j=1;j<=d;j++)bin=bin*(m-used-j+1)/j;
        // same/d counts earlier blocks of size d. Divide for indistinguishability.
        U numerator=mul_count(mult,bin);
        if(numerator%(same/d+1)) throw logic_error("partition multiplicity");
        result=add_count(result,root(m,d,used+d,adj,numerator/(same/d+1)));
    }
    return result;
}
U full(int n){
    M adj[N]={};
    if(n<3) return 1;
    if(!alternate) return root(n-1,1,0,adj,1);
    // The alternative walk uses the general block generator at the root
    // as well, reversing the tie-break for minimum-degree vertices.
    for(int i=0;i<n;i++) adj[i]=((1u<<n)-1)^(1u<<i);
    return solve(n,adj);
}
} // namespace identity_dp
static U F(int m,const unsigned* adj){return identity_dp::solve(m,adj);}

// Phase 2. Burnside terms other than the identity. In a fixed geometry,
// nontrivial lines come in whole orbits, and any orbit using an edge
// twice is impossible. After choosing mixed lines with >=2 fixed points,
// the problem factors into F on the fixed points and an exact cover
// problem on the remaining orbits of moved pairs. Uncovered pairs become
// lines of size two. Each residual orbit mask is memoized.
namespace ls_burnside {
using Count = unsigned __int128;
using Mask = unsigned long long;
static unsigned bit(unsigned x) { return __builtin_ctz(x); }
static Mask low(int k) { return (Mask(1)<<k)-1; }
struct Solver {
    int t,m,f,q; // moving cycles, moved points, fixed points, moved-pair orbits
    int perm[16], cyc[16], orb[16][16];
    unsigned fixed[16], signature[16];
    Mask special[128];
    std::vector<Mask> rows[64];
    std::unordered_map<Mask,Count> memo;
    Mask core;
    Mask touching[16]={};
    Mask diag[8]={},ext[8]={},twist[8]={},earlier[8]={};
    bool triples=false;
    int pairs=0, shift[8]={};
    Mask rigid=~Mask(0),longer[8]={};
    int pos[8][8];

    explicit Solver(const std::vector<int>& c, int n): t(c.size()),m(0),q(0) {
        for(int i=0;i<t;++i) {
            int l=c[i];
            pairs+=(l==2);
            for(int x=0;x<l;++x) {
                perm[m+x]=m+(x+1)%l;
                cyc[m+x]=i;
            }
            m+=l;
        }
        f=n-m;
        triples=(t>=3 && c.front()==3 && c.back()==3);
        for(int x=0;x<f;++x) { fixed[x]=unsigned(low(f))^(1u<<x); signature[x]=0; }
        std::memset(orb,-1,sizeof orb);
        auto label=[this](int i,int j) {
            if(i==j || orb[i][j]!=-1)return;
            int a=i,b=j;
            while(orb[a][b]==-1) {
                orb[a][b]=orb[b][a]=q;
                a=perm[a]; b=perm[b];
            }
            ++q;
        };
        // Number the orbits of moved pairs in lexicographic order of
        // their first pair. Bits q..q+t*f-1 denote orbits of pairs with
        // one fixed endpoint, grouped by the fixed endpoint.
        for(int i=0;i<m;++i) for(int j=i+1;j<m;++j)label(i,j);
        assert(q+t*f<64);
        core=low(q);
        for(int i=0;i<m;++i) for(int j=0;j<m;++j)
            if(i!=j) touching[cyc[i]]|=Mask(1)<<orb[i][j];
        // A transposition is a vertex. Its pairs to another transposition
        // split into two parallel edges, exchanged by a swap of its points.
        for(int i=0;i<pairs;++i) {
            diag[i]=Mask(1)<<orb[2*i][2*i+1];
            for(int x=0;x<f;++x)ext[i]|=Mask(1)<<(q+x*t+i);
            for(int j=0;j<pairs;++j) if(i!=j){
                int index=pos[i][j]=orb[2*i][2*j];
                assert(index+1==orb[2*i][2*j+1]);
                twist[i]|=Mask(1)<<index;
                if(j<i)earlier[i]|=Mask(1)<<index;
            }
            // The bits for all longer cycles form the same contiguous
            // pattern for every transposition, up to a shift.
            rigid&=~(touching[i]|ext[i]);
            if(pairs<t) {
                shift[i]=orb[2*i][2*pairs];
                for(int j=2*pairs;j<m;++j) {
                    int k=orb[2*i][j];
                    longer[i]|=Mask(1)<<k;
                    if(j>2*pairs && cyc[j]==cyc[j-1] && k>orb[2*i][j-1]) {
                        twist[i]|=Mask(1)<<(k-1);
                        earlier[i]|=Mask(1)<<(k-1);
                    }
                }
            }
        }
        // Lines meeting the moved set in at least two points, and with
        // either zero or one fixed point. Keep one row per valid orbit.
        for(unsigned s=1;s<(1u<<m);++s) {
            int k=__builtin_popcount(s);
            if(k<2) continue;
            unsigned b=s, cycles=0;
            int period=0;
            do {
                unsigned a=0;
                for(unsigned y=b;y;y&=y-1)a|=1u<<perm[bit(y)];
                b=a;
                ++period;
            }while(b>s);
            if(b!=s)continue;
            Mask r=0;
            for(unsigned y=s;y;y&=y-1) {
                int i=bit(y); cycles|=1u<<cyc[i];
                for(unsigned z=y&(y-1);z;z&=z-1)r|=Mask(1)<<orb[i][bit(z)];
            }
            int edges=0, vertices=0;
            for(int i=0;i<m;++i) {
                vertices+=(cycles>>cyc[i])&1u;
                for(int j=i+1;j<m;++j)edges+=(r>>orb[i][j])&1u;
            }
            // Equality precisely when the translated lines share no pair.
            if(edges!=period*k*(k-1)/2)continue;
            int p=__builtin_ctzll(r);
            if(k>=3) rows[p].push_back(r); // pairs are implicit
            if(vertices==period*k)
                for(int x=0;x<f;++x) rows[p].push_back(r|(Mask(cycles)<<(q+t*x)));
            if(period==1) special[cycles]=r;
        }
    }
    // All relabelings here commute with the permutation. This incomplete
    // canonicalization can miss cache hits, but never merges inequivalent
    // states. Sort transpositions by degrees, then fix the orientation of
    // one available single edge to an earlier vertex, when possible.
    inline Mask relabel(Mask a) const {
        unsigned key[8]; int order[8]; bool changed=false;
        Mask twice=a&(a>>1);
        for(int i=0;i<pairs;++i) {
            unsigned degree=__builtin_popcountll(a&touching[i]);
            unsigned rank=(degree<<9)+(__builtin_popcountll(a&ext[i])<<5)+(__builtin_popcountll(twice&twist[i])<<1)+bool(a&diag[i]);
            int j=i;
            while(j && key[j-1]>rank){key[j]=key[j-1];order[j]=order[j-1];--j;}
            key[j]=rank;order[j]=i;changed|=i!=j;
        }
        if(changed) {
            Mask b=a&rigid;
            for(int i=0;i<pairs;++i) {
                int v=order[i];
                b|=(((a&ext[v])>>v)<<i);
                if(a&diag[v])b|=diag[i];
                b|=((a&longer[v])>>shift[v])<<shift[i];
                for(int j=0;j<i;++j) b|=((a>>pos[v][order[j]])&3)<<pos[i][j];
            }
            a=b;
        }
        for(int i=0;i<pairs;++i) {
            Mask singles=(a^(a>>1))&twist[i];
            Mask before=singles&earlier[i];
            if((a>>1)&(before&-before)) a^=singles|(singles<<1);
        }
        return a;
    }
    // If all moving cycles have length 3, each pair of cycles has
    // three orbits, indexed by the difference of positions modulo 3.
    // Rotate each cycle to normalize one such difference pattern.
    Mask orient_triples(Mask a) const {
        constexpr int orientation[]={0,0,2,0,1,1,2,0};
        for(int j=1;j<t;++j) {
            int turn=0;
            for(int i=0;i<j;++i) {
                int v=(a>>orb[3*i][3*j])&7;
                if(v!=0 && v!=7){turn=orientation[v];break;}
            }
            if(!turn)continue;
            for(int i=0;i<t;++i) if(i!=j) {
                int p=orb[3*i][3*j], r=i<j?turn:3-turn;
                Mask v=(a>>p)&7;
                a^=(v^(((v<<r)|(v>>(3-r)))&7))<<p;
            }
        }
        return a;
    }
    // Once lines with multiple fixed points have been handled, the
    // remaining moved-pair problem is independent of all fixed-fixed
    // edges. Fixed points can be freely permuted. A cycle with no
    // available moved pair can only form two-point lines with a fixed
    // point, so its corresponding bits do not affect the count.
    inline Mask normalize(Mask a) const {
        if(pairs)a=relabel(a);
        if(triples)a=orient_triples(a);

        if(!f)return a;
        unsigned live=0;
        for(int i=0;i<t;++i) if(a&touching[i])live|=1u<<i;
        if(f==1) return a&(core|(Mask(live)<<q));
        Mask b=a&core;
        unsigned vec[16];
        for(int i=0;i<f;++i) {
            unsigned c=(a>>(q+t*i))&live;
            int j=i;
            while(j && vec[j-1]>c){vec[j]=vec[j-1];--j;}
            vec[j]=c;
        }
        for(int i=0;i<f;++i)b|=Mask(vec[i])<<(q+t*i);
        return b;
    }
    // Cover the first available moved-pair orbit by pairs alone or by
    // exactly one admissible orbit of longer lines. Distinct orbits can
    // have identical masks, so the lists must retain multiplicities.
    Count rest(Mask a) {
        if(!(a&core))return 1;
        a=normalize(a);
        auto it=memo.find(a);
        if(it!=memo.end())return it->second;
        int p=__builtin_ctzll(a);
        Count total=rest(a&(a-1));
        for(Mask r:rows[p]) if((a&r)==r) total=add_count(total,rest(a^r));
        memo.emplace(a,total);
        return total;
    }
    // Any line with >= 2 fixed points is setwise invariant. Its moved
    // points are a union of whole cycles. Such unions are disjoint as
    // every nontrivial cycle has at least two points.
    Count phase(unsigned todo, Mask a) {
        if(!todo || f<2) return mul_count(F(f,fixed),rest(a));
        unsigned first=todo&-todo, more=todo^first;
        Count total=phase(more,a);
        // Equivalent choices within a class of fixed points with equal
        // incidence history are merged with their binomial multiplicity.
        for(unsigned s=1;s<(1u<<f);++s) {
            if(!(s&(s-1)))continue;
            unsigned seen=0;
            bool ok=true;
            for(unsigned y=s;y;y&=y-1) {
                int i=bit(y);
                if((seen&signature[i]) || (i && signature[i]==signature[i-1] && !(s>>(i-1)&1))) {ok=false;break;}
                seen|=signature[i];
            }
            if(!ok) continue;
            unsigned ways=1;
            for(int i=0,j=0;i<f;i=j) {
                while(j<f && signature[j]==signature[i]) ++j;
                int k=__builtin_popcount((s>>i)&low(j-i));
                for(int u=0;u<k;++u) ways=ways*(j-i-u)/(u+1);
            }
            for(unsigned y=s;y;y&=y-1){
                int i=bit(y); fixed[i]&=~s; signature[i]|=first;
            }
            for(unsigned sub=more;;sub=(sub-1)&more) {
                unsigned group=first|sub;
                Mask r=special[group];
                for(unsigned y=s;y;y&=y-1)r|=Mask(group)<<(q+t*bit(y));
                total=add_count(total,mul_count(ways,phase(more^sub,a^r)));
                if(!sub)break;
            }
            for(unsigned y=s;y;y&=y-1){
                int i=bit(y); fixed[i]|=s^(1u<<i); signature[i]^=first;
            }
        }
        return total;
    }
    Count run(){return phase(low(t),low(q+t*f));}
};
} // namespace ls_burnside

inline unsigned __int128 nonid(int n, bool verbose) {
    using namespace ls_burnside;
    assert(n>=0 && n<=15);
    Count result=0;
    Mask mass=1; // identity
    Mask fact[16]={1};
    for(int i=1;i<=n;++i)fact[i]=fact[i-1]*i;
    std::vector<int> c;
    auto generate=[&](auto&& self,int left,int least)->void {
        if(!c.empty()) {
            // z is the order of the centralizer for this cycle type.
            Mask z=fact[left];
            int prev=0, multiplicity=0;
            for(int l:c) {
                if(l!=prev)multiplicity=0;
                z*=l*(++multiplicity);
                prev=l;
            }
            if(fact[n]%z) throw logic_error("centralizer size");
            Mask weight=fact[n]/z;
            mass+=weight;
            Solver solve(c,n);
            Count value=solve.run();
            Count term=mul_count(weight,value);
            result=add_count(result,term);
            if(verbose) {
                cerr<<n<<",1^"<<left;
                for(int l:c) cerr<<" "<<l;
                cerr<<","<<weight<<","<<decimal(value)<<","<<decimal(term)<<"\n";
            }
        }
        for(int l=least;l<=left;++l) {
            c.push_back(l); self(self,left-l,l); c.pop_back();
        }
    };
    generate(generate,n,2);
    if(mass!=fact[n]) throw logic_error("wrong total class size");
    return result;
}

static void compute(int n, bool cycles) {
    const auto start=chrono::steady_clock::now();
    static const uint64_t known[] = {
        1,1,1,2,3,5,10,24,69,384,5250,232929,28872973,8764098353ULL,6410233820202ULL
    };
    static const uint64_t labeled[] = {
        1,1,1,2,6,32,353,8390,433039,50166354,13480967630ULL
    };
    uint64_t fact=1;
    for(int i=2; i<=n; ++i) fact*=i;
    U id=identity_dp::full(n);
    if(cycles) cerr << n << ",1^" << n << ",1," << decimal(id) << "," << decimal(id) << '\n';
    U other=nonid(n,cycles);
    U sum=add_count(id,other);
    if(sum%fact) throw logic_error("Burnside sum not divisible by n!");
    U ans=sum/fact;
    if(n<=14 && ans!=known[n]) throw logic_error("A001200 check failed");
    if(n<=10 && id!=labeled[n]) throw logic_error("A056642 check failed");
    size_t states=0;
    for(const auto& m : identity_dp::memo) states+=m.size();
    const double sec=chrono::duration<double>(chrono::steady_clock::now()-start).count();
    cout << n << ' ' << decimal(ans) << ' ' << decimal(id) << ' ' << decimal(other)
         << ' ' << states << ' ' << fixed << setprecision(6) << sec << endl;
}

int main(int argc,char** argv) try {
    const char* usage="Usage: ./linear N [--all] [--cycles] [--alternate]  (0 <= N <= 15)";
    if(argc<2) throw invalid_argument(usage);
    const string arg=argv[1];
    if(arg.empty() || arg.size()>2 || arg.find_first_not_of("0123456789")!=string::npos)
        throw invalid_argument(usage);
    int n=stoi(arg);
    if(n<0 || n>15) throw invalid_argument(usage);
    bool all=false, cycles=false;
    for(int i=2;i<argc;++i) {
        string opt=argv[i];
        if(opt=="--all") all=true;
        else if(opt=="--cycles") cycles=true;
        else if(opt=="--alternate") alternate=true;
        else throw invalid_argument(usage);
    }
    if(cycles) cerr << "n,cycle_type,class_size,fixed_count,contribution\n";
    cout << "n A001200 labeled nonidentity_sum cached_graphs seconds" << endl;
    for(int i=all?0:n; i<=n; ++i) compute(i,cycles);
    return 0;
} catch(const exception& e) {
    cerr<<"Error: "<<e.what()<<"\n";
    return 1;
}
