// Integer high-branch certificate for ordinary negativity on a pure 2|2 qubit cut.
// Compile g++ -std=c++17 -O2 -static 20261207-high-witness.cpp -o high.exe
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using I=std::int64_t;
using W=__int128;
constexpr I Q=I(1)<<38;
constexpr int G=1<<18;
I ml(I a,I b){return I(W(a)*b/Q);}
I mh(I a,I b){return I((W(a)*b+Q-1)/Q);}
I dl(I a,I b){return I(W(a)*Q/b);}
I dh(I a,I b){return I((W(a)*Q+b-1)/b);}
I rl(I x){
    W z=W(x)*Q;
    I a=I(std::sqrt(static_cast<double>(z)));
    while(W(a)*a>z)--a;
    while(W(a+1)*(a+1)<=z)++a;
    return a;
}
I rh(I x){I a=rl(x);return a+(W(a)*a<W(x)*Q);}
struct Range{I l,h;};
Range log1p(I x){
    I a=dl(x,2*Q+x),A=dh(x,2*Q+x),v=a,V=A,a2=ml(a,a),A2=mh(A,A),lo=0,hi=0;
    for(int j=1;j<=29;j+=2){
        lo+=2*v/j;hi+=(2*V+j-1)/j;v=ml(v,a2);V=mh(V,A2);
    }
    return {lo,hi+(3*V+30)/31};
}
std::vector<Range> scores;
void initialize(int num,int den){
    auto log2=log1p(Q);
    for(int j=0;j<=G;++j){
        if(j==0||j==G){I q=j?Q:0;scores.push_back({q,q});continue;}
        auto range=log1p(j*(Q/G));
        I a=dl(range.l,log2.h),b=std::min(Q,dh(range.h,log2.l));
        I lo=ml(a,a),hi=mh(b,b);
        const int rem=num-2*den;
        for(int bit=den/2;bit;bit/=2){
            a=rl(a);b=rh(b);
            if(bit&rem){lo=ml(lo,a);hi=mh(hi,b);}
        }
        scores.push_back({lo,hi});
    }
}
I scorelo(I x){return scores[std::min<I>(G,x/(Q/G))].l;}
I scorehi(I x){return scores[std::min<I>(G,(x+Q/G-1)/(Q/G))].h;}
I upperU(I v){return (rh(2*Q+2*mh(v,v))+v-Q+1)/2;}
I spectralV(I v,I E,I a){
    // Positive pure-PT eigengap on the complement of its negative Bell vector.
    I gap=ml(Q-E,Q-rh(Q-ml(a,a)))-E;
    I z=std::abs(v+gap);
    return (v-gap+rh(mh(z,z)+4*mh(E,E))+1)/2;
}
I crosscap(I k,I b){
    // 2n^2+(1-b)n <= (1+b)k, monotone in k and b.
    return (rh(mh(Q-b,Q-b)+8*mh(Q+b,k))-(Q-b)+3)/4;
}
using Box=std::array<Range,5>;
int check(const Box& box,bool four){
    auto [b,B]=box[0]; auto [d,D]=box[1]; auto [e,E]=box[2];
    auto [x,X]=box[3]; auto [y,Y]=box[4];
    E=std::min(E,(Q-b+1)/2);B=std::min(B,Q-2*e);D=std::min(D,B);
    I ell=(rh(3*(Q-ml(b,b)))-b+1)/2;
    X=std::min({X,B,std::max<I>(0,ell)});Y=std::min(Y,X);
    if(b>B||d>D||e>E||x>X||y>Y)return 1;
    I denom=Q-2*e,mu=dl(ml(b,d),2*mh(denom,denom));
    if(mu>Q/2)return 1;
    I K=2*rh(mh(mh(E,Q-E),Q-ml(mu,mu)))-ml(Q-2*E,mu);
    if(K<=0)return 2;
    I gamma=(2*Q+4*rh(2*Q)+6)/7;
    I spill=std::min(K,mh(gamma,Q-b));
    I a1=std::min(Q,dl(b,denom)),a2=std::min(Q,dl(d,denom));
    I n1=std::min(upperU(B),spectralV(B,E,a1)),n2=std::min(upperU(D),spectralV(D,E,a2));
    I n3=std::min({spill,upperU(X),crosscap(K,X)});
    I n4=std::min({spill,upperU(Y),crosscap(K,Y)});
    I sum=scorehi(n1)+scorehi(n2)+scorehi(n3)+scorehi(n4);
    if(sum<Q)return 3;
    I Z=std::max<I>(0,rl(ml(Q-E,ml(Q+a1,Q+a2)))-rh(mh(E,mh(Q-a1,Q-a2))));
    I t=std::max({I(0),b+d-Q,(ml(Z,Z)-2*Q)/2});
    if(four&&d>0&&5*(b+d+x+y)>=8*Q)t=std::max(t,3*(b+d+x+y)/4-Q);
    // The gap sum f(n_i)-f(max(t,n1+n2-1,n3+n4-1)) increases in each
    // n_i in [0,1] by convexity. Evaluate this gap on the upper caps.
    n1=std::min(Q,n1);n2=std::min(Q,n2);n3=std::min(Q,n3);n4=std::min(Q,n4);
    if(sum<Q+scorelo(std::max({t,n1+n2-Q,n3+n4-Q})))return 3;
    // Assuming non-strict failure, invert the four individual objective
    // contributions. All lower ordinary-edge estimates remain physical.
    std::array<I,4> cap{n1,n2,n3,n4},bellLo{b,d,x,y};
    const I adjacent_sum=(209*Q+199)/200;
    for(int step=0;step<5;++step){
        std::array<I,4> lo{};
        for(int i=0;i<4;++i){
            I need=Q+scorelo(t)-(sum-scorehi(cap[i]));
            auto it=std::lower_bound(scores.begin(),scores.end(),need,
                [](Range r,I g){return r.h<g;});
            I j=std::max<I>(0,I(it-scores.begin())-1);
            lo[i]=std::max(bellLo[i],j*(Q/G));
            if(lo[i]>cap[i])return 3;
        }
        for(int i=0;i<4;++i)for(int off=0;off<2;++off){
            int j=(i<2?2:0)+off;
            cap[i]=std::min(cap[i],adjacent_sum-lo[j]);
            if(cap[i]<lo[i])return 3;
        }
        sum=0;for(I n:cap)sum+=scorehi(n);
        if(sum<Q+scorelo(std::max({t,cap[0]+cap[1]-Q,cap[2]+cap[3]-Q})))return 3;
    }
    return 0;
}
int main(int argc,char**argv){
    int num=argc>1?std::stoi(argv[1]):1257,den=argc>2?std::stoi(argv[2]):512;
    if(den<1||den>4096||(den&(den-1))||8*num<19*den||2*num>5*den)
        throw std::invalid_argument("dyadic power in [19/8,5/2] required");
    initialize(num,den);
    if(4*scorehi(upperU((2*Q+4)/5))>=Q)throw std::runtime_error("small-head endpoint");
    for(bool four:{false,true}){
        Box first{{{2*Q/5,(999*Q+999)/1000},{0,(999*Q+999)/1000},{0,(3*Q+9)/10},{0,Q/2},{0,four?Q/2:0}}};
        std::vector<Box> todo{first};
        I visit=0;std::array<I,4> count{};
        while(!todo.empty()){
            Box b=todo.back();todo.pop_back();
            if(++visit>50000000)throw std::runtime_error("visit cap");
            int k=check(b,four);
            if(k){++count[k];continue;}
            constexpr int weights[]={2,2,4,1,1};int j=0;
            for(int i=1;i<5;++i)if((b[i].h-b[i].l)*weights[i]>(b[j].h-b[j].l)*weights[j])j=i;
            I mid=(b[j].l+b[j].h)/2;
            if(b[j].h-b[j].l<=Q/(1<<24)){
                std::cout<<"unresolved "<<num<<"/"<<den<<" four="<<four<<" visits="<<visit;
                for(auto a:b)std::cout<<" "<<double(a.l)/Q;
                std::cout<<"\n";return 1;
            }
            Box other=b;other[j].l=b[j].h=mid;
            todo.push_back(b);todo.push_back(other);
        }
        std::cout<<"PASS "<<num<<"/"<<den<<" four="<<four<<" visits="<<visit<<" empty="<<count[1]
                 <<" matching="<<count[2]<<" gap="<<count[3]<<"\n";
    }
    return 0;
}
