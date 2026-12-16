// Exhaustive test of affine closure for 1 <= n <= 27. C++17, assertions on.
// Only path counts are used. The two 64-bit constants screen for equality.
// Every tie is resolved exactly. A single reversal orbit is always affine.
// P_s(u,v)=sum over literal sign paths X of u^#flips(X) v^#mismatches(s,X).
// A and B count paths ending at + and -, respectively.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#ifdef NDEBUG
#error "This verification requires assertions. Compile without -DNDEBUG."
#endif
using namespace std;
using Word = uint32_t;
using Key = uint64_t;
using Counts = array<uint32_t, 27*28>;
const Key u = 0x9e3779b97f4a7c13ULL, v = 0x2545f4914f6cdd1dULL;
int n;
Word mask;
Word reverse_normalized(Word w) {
    Word r = 0;
    for(int i=0; i<n; ++i) r = (r << 1) | ((w>>i) & 1u);
    return (w&1) ? (r^mask) : r;
}
vector<pair<Key,Word>> representatives;
void generate(int i, Word w, Word reverse, Key A, Key B) {
    if(i==n) {
        Word r = (w&1) ? (reverse^mask): reverse;
        if(w <= r) representatives.emplace_back(A+B,w);
        return;
    }
    Key a = A + u*B, b = B + u*A; // unsigned arithmetic modulo 2^64
    generate(i+1, 2*w, reverse, a,v*b);
    generate(i+1, 2*w+1, reverse|(1u<<i),v*a,b);
}
Counts exact(Word w) {
    // No path count exceeds 2^n. Linear index 28*flips + mismatches.
    Counts A{}, B{};
    A[0]=1; B[1]=1; // first control sign is positive
    for(int i=1; i<n; ++i) {
        Counts left{},right{};
        int neg=(w >> (n-1-i)) & 1u;
        for(int j=0;j<i;++j) {
            for(int m=0;m<=i;++m) {
                int k=28*j+m;
                left[k+neg]+=A[k];
                right[k+1-neg]+=B[k];
                left[k+28+neg]+=B[k];
                right[k+28+1-neg]+=A[k];
            }
        }
        A=left; B=right;
    }
    uint32_t total=0;
    for (unsigned i=0;i<A.size();++i) total+=(A[i]+=B[i]);
    assert(total==(1u<<n));
    return A;
}
int main(int argc, char** argv) {
    bool dump = argc == 2 && string(argv[1]) == "--classes";
    if (argc > 1 && !dump) {
        cerr << "Usage: affine27 [--classes]\n";
        return 2;
    }
    uint64_t total_words=0, total_classes=0, total_pairs=0;
    map<int,uint64_t> sizes;
    for(n=1;n<=27;++n) {
        mask=(1u<<n)-1;
        size_t expected=((1u<<(n-1))+(1u<<(n/2)))/2;
        vector<pair<Key,Word>>().swap(representatives);
        representatives.reserve(expected);
        generate(1,0,0,1,v);
        assert(representatives.size()==expected);
        auto &R=representatives;
        sort(R.begin(),R.end());
        map<int,int> hist;
        uint64_t pairs=0;
        for(size_t i=0,j;i<R.size();i=j) {
            j=i+1; while(j<R.size()&&R[j].first==R[i].first) ++j;
            if(j==i+1) {
                ++hist[1+int(R[i].second!=reverse_normalized(R[i].second))];
                continue;
            }
            // Test all tied classes by exact path counts including their mirrors.
            map<Counts,vector<Word>> classes;
            for(size_t h=i;h<j;++h) {
                Word w=R[h].second,r=reverse_normalized(w);
                Counts p=exact(w);
                classes[p].push_back(w);
                if(w!=r) {
                    assert(p==exact(r));
                    classes[p].push_back(r);
                }
            }
            for(auto &group:classes) {
                auto &W=group.second;
                size_t m=W.size();
                assert((m&(m-1))==0);
                ++hist[m];
                int orbit_count=0;
                for(auto a:W) {
                    if(a<=reverse_normalized(a)) ++orbit_count;
                    for(auto b:W)
                        assert(find(W.begin(),W.end(),W[0]^a^b)!=W.end());
                }
                pairs+=orbit_count*(orbit_count-1)/2;
                if(m>=8 || (dump && m>=4)) {
                    cout<<"XOR class (bits with leading zero) n="<<n<<":";
                    for(auto a:W) cout<<' '<<a;
                    cout<<endl;
                }
            }
        }
        uint64_t nc=0,nw=0;
        cout << "n="<<n;
        for(auto [size,count]:hist) {
            cout<<"  #size"<<size<<"="<<count;
            nc+=count; nw+=count*size;
            sizes[size]+=count;
        }
        assert(nw==(1u<<(n-1)));
        total_words+=nw; total_classes+=nc; total_pairs+=pairs;
        cout<<"  cumulative #words="<<total_words<<" #classes="<<total_classes<<" #distinct_orbit_pairs="<<total_pairs<<endl;
    }
    for (auto [size,count]:sizes) cout << "size " << size << ": " << count << " classes\n";
    assert(total_words==134217727 && total_classes==67124686 && total_pairs==563);
    assert(sizes.size()==4 && sizes[4]==557 && sizes[8]==1);
}
