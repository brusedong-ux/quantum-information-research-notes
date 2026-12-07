// Full low-branch test for four physical qubits. Each leaf encloses a box
// in the four ordinary edge negativities. All acceptances use integers.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <initializer_list>
#include <stdexcept>
#include <vector>

using I = std::int64_t;
using W = __int128;
constexpr I U=I(1)<<38, G=I(1)<<18;
// Nonnegative endpoint products need at most 122 bits
// at these scales. Keep a checked multiply to guard changes of scale.
W endpoint_product(std::initializer_list<I> factors){
    constexpr W limit=((W(1)<<126)-1)*2+1;
    W value=1;
    for(I factor:factors){
        if(factor<0 || (factor>0 && value>limit/factor))
            throw std::overflow_error("endpoint product outside signed 128-bit range");
        value*=factor;
    }
    return value;
}
I hi(W a,I b){return I((a+b-1)/b);}
I root(W a){
    I q=I(std::sqrt(static_cast<double>(a)));
    while(W(q)*q>a)--q;
    while(W(q+1)*(q+1)<=a)++q;
    return q;
}
I mul(I a,I b,bool upper){
    return upper?hi(W(a)*b,U):I(W(a)*b/U);
}
I lg(I x,bool upper){
    I d=2*G+x,z=upper?hi(W(U)*x,d):I(W(U)*x/d);
    I z2=mul(z,z,upper),term=z,value=0;
    for(int j=1;j<=33;j+=2){
        value+=upper?hi(2*term,j):2*term/j;
        term=mul(term,z2,upper);
    }
    return value+upper;  // positive atanh remainder < 1/U.
}
struct Tables{
    std::vector<I> loglo,loghi,flo,fhi;
    Tables(int num,int den):loglo(G+1),loghi(G+1),flo(G+1),fhi(G+1){
        for(I x=0;x<=G;++x){
            loglo[x]=lg(x,false);loghi[x]=lg(x,true);
            for(bool up:{false,true}){
                I v=up?loghi[x]:loglo[x],g=mul(v,v,up);
                for(int b=den/2;b>0;b/=2){
                    I q=root(W(v)*U);
                    v=q+(up && W(q)*q<W(v)*U);
                    if((num-2*den)&b)g=mul(g,v,up);
                }
                (up?fhi:flo)[x]=g;
            }
        }
        if(!std::is_sorted(loghi.begin(),loghi.end()))
            throw std::runtime_error("upper logarithm table is not ordered");
    }
    I row(I x,I y) const {
        I l=root(W(loglo[x])*loglo[x]+W(loglo[y])*loglo[y]);
        if(l>loghi[G])return G+1;
        auto it=std::lower_bound(loghi.begin(),loghi.end(),l);
        return std::max<I>(0,I(it-loghi.begin())-1);
    }
};
using Four=std::array<I,4>;
struct Box{Four lo,hi;};
int main(int argc,char**argv){
    int num=argc>1?std::stoi(argv[1]):5,den=argc>2?std::stoi(argv[2]):2;
    if(den<2||den>128||(den&(den-1))||num<0||num>320||num*4<9*den||2*num>5*den)
        throw std::invalid_argument("power outside analytic domain");
    Tables t(num,den);
    const I small_head=num*8>=19*den?G/5:G/12;
    const I small_radius=2*small_head;
    if(W(2*den)*(G+small_radius)*t.loghi[small_radius]>=W(num)*small_radius*U)
        throw std::runtime_error("small-head derivative comparison");
    // Any y<=eta costs at most y^2 f(eta)/eta^2. Beyond eta,
    // the minimum of f'(x)/(2x) is at eta or 1 (unimodality).
    I eta=num*8>=19*den?G/16:G/1024;
    while(eta<G/3){
        I trial=eta+G/1024;
        // Checks R'(trial)>0 and R(trial)<f'(1)/2 with natural-log f.
        if(W(2*den)*(G+trial)*t.loghi[trial]>=W(num)*trial*U ||
           endpoint_product({4*den,G,G,t.fhi[trial],t.loghi[G]})>=endpoint_product({num,trial,trial,t.flo[G],U}))break;
        eta=trial;
    }
    if(W(2*den)*(G+eta)*t.loghi[eta]>=W(num)*eta*U ||
       endpoint_product({4*den,G,G,t.fhi[eta],t.loghi[G]})>=endpoint_product({num,eta,eta,t.flo[G],U}))
        throw std::runtime_error("endpoint comparison");
    I total=0;
    for(int opposite=1;opposite<=3;++opposite){
        std::array<int,2> beside; int j=0;
        for(int i=1;i<=3;++i)if(i!=opposite)beside[j++]=i;
        auto [a,b]=beside;
        std::vector<Box> stack{{{0,0,0,0},{G,G,G,G}}};I leaves=0;
        while(!stack.empty()){
            Box box=stack.back();stack.pop_back();
            auto &lo=box.lo,&h=box.hi;
            for(int i=1;i<4;++i)h[i]=std::min(h[i],h[i-1]);
            for(int i=2;i>=0;--i)lo[i]=std::max(lo[i],lo[i+1]);
            bool empty=false;
            for(int i=0;i<4;++i)if(lo[i]>h[i])empty=true;
            if(empty||h[1]<=eta||h[0]<=small_head){++leaves;continue;}
            I resource=std::max(2*(lo[0]+lo[opposite])-G,2*(lo[a]+lo[b])-G);
            I match=std::max(lo[0]+lo[opposite],lo[a]+lo[b]);
            W square_sum=0;
            for(I edge:lo)square_sum+=W(edge)*edge;
            // 8T^2-3MT-5Q>=0 for each disjoint sum M, Q=sum n_e^2.
            resource=std::max(resource,(3*match+root(W(9)*match*match+160*square_sum))/16);
            for(auto [i,k]:{std::pair<int,int>{a,b},{b,a}}){
                I head=t.row(lo[0],lo[i]),tail=t.row(lo[opposite],lo[k]);
                resource=std::max(resource,root(W(head)*head+W(tail)*tail));
            }
            if(resource>G){++leaves;continue;}
            I score=0;for(I n:h)score+=t.fhi[n];
            if(score<t.flo[resource]){++leaves;continue;}
            int axis=0;
            for(int i=1;i<4;++i)if(h[i]-lo[i]>h[axis]-lo[axis])axis=i;
            if(h[axis]-lo[axis]<=1){
                std::cout<<"unresolved "<<opposite;for(I n:lo)std::cout<<" "<<n;
                std::cout<<" / "<<G<<"\n";return 1;
            }
            I mid=(h[axis]+lo[axis])/2;Box right=box;h[axis]=mid;right.lo[axis]=mid;
            stack.push_back(box);stack.push_back(right);
        }
        total+=leaves;std::cout<<"opposite "<<opposite<<" leaves "<<leaves<<"\n";
    }
    std::cout<<"PASS low p="<<num<<"/"<<den<<" eta="<<eta<<"/"<<G<<" leaves="<<total<<"\n";
}
