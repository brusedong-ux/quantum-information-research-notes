// Integer enclosures for the two-row power-two claim. Assertions required.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <array>
#include "two_row_price_20261212.h"
#ifdef NDEBUG
#error Assertions required
#endif
namespace pairproof {
using I=long long;
using std::min;
using std::max;
constexpr I S=1LL<<26;
constexpr I pos(I x){return max(0LL,x);}
constexpr I up(I a,I b){return (a+b-1)/b;} // nonnegative arguments
constexpr I c(I a,I b=1000){return up(a*S,b);}
constexpr I mul(I a,I b){assert(a>=0 && b>=0);return up(a*b,S);}
constexpr I sq(I x){assert(x>=0);return up(x*x,S);}
constexpr I low(I x){assert(x>=0);return x*x/S;}
inline I root(I v){
    assert(v>=0 && v<64*S);
    I n=v*S,r=I(std::sqrt((double)n));
    while(r*r>n) --r;
    while((r+1)*(r+1)<=n) ++r;
    return r;
}
inline I rup(I v){return root(v)+1;}
struct Range{I l,u;};
using Box=std::array<Range,5>;
constexpr int K=rowprice::COUNT;
constexpr I gam=c(1094),paircap=c(115471,100000);
// Edge negativity bound, given clipped Bell score <=b and concurrence <=a.
inline I N(I b,I a=S){
    assert(b>=0&&b<=S&&a>=0&&a<=S);
    if(a<=b) return a;
    I r=S-b;
    I v=sq(r)+(2*a>=S+b?sq(S+b):4*mul(a,S+b-a));
    return min(a,up(rup(v)-r,2));
}
inline I f(I x){return max(-S/2,2*root(2*x*(S+x)/S)-2*x-S);}
inline I G(I x){
    I t=pos(root(2*x*(S+x)/S)-x)/2;
    return 3*t>=S?4*t-S:t*t/(S-2*t);
}
inline I Ginv(I w){
    I t=min(S/2,3*w>=S?up(S+w,4):rup(mul(w,S+w))-w);
    return min(S,rup(sq(S-2*t)+sq(2*t))-(S-2*t));
}
inline I M(I b,bool first){
    I v=max(c(272),max(c(112)+mul(c(520),b),c(51)+mul(c(660),b)));
    I u=max(c(350),max(c(190)+mul(c(520),b),c(130)+mul(c(640),b)));
    return first?v:u;
}
// Upper bound on n^2-lambda*C^2 for one distinguished edge.
inline I mainprice(I b,int i){
    I m=N(b),num=2*m,k=up(num*S,num+S-b);
    I v=pos(mul(k,S-b)-2*b*i/20);
    return up(sq(b)*(20-i),20)+up(v*v,4*(k+i*S/20));
}
// One row with a leading Bell score in [1-du,1-dl], c_row<=A.
inline I row(Range d,I A){
    I b=S-d.l,B=S-d.u,ac=sq(A),res=ac,m=N(b);
    if(A<B) return 0;
    I x=pos(2*(S+2*B)-rup(sq(S+2*B)+3*(S-low(A))))/3;
    x=min(A,max(x,min(A,b)));
    res=min(res,ac-low(x)+sq(N(b,x)));
    for(int i: {3,5}){
        I r=up(i*ac,20);
        if(b<=S/2) res=min(res,r+M(b,i==5));
        else res=min(res,r+mainprice(b,i)+mul(M(min(S/2,d.u),i==5),d.u));
    }
    I cap=min(m,mul(gam,d.u));
    res=min(res,sq(m)+2*mul(d.u,cap));
    return res;
}
struct Pay { I r; I cost[K]; };
inline Pay price(Range d,Range x,I cap,I A,I r){
    Pay out{};
    I left=pos(d.u-G(x.l));
    I m=min({cap,Ginv(left),pos(mul(paircap,d.u)-x.l)});
    for(int i=0;i<K;i++){
        I head=mainprice(S-d.l,i),tail=rowprice::get(i,m);
        I whole=max(tail,rowprice::get(i,x.u));
        I rest=head+mul(left,tail);
        out.cost[i]=min(head+mul(d.u,whole),rest+up((20-i)*sq(x.u),20));
        r=min({r,out.cost[i]+c(i,20),rest+sq(x.u)+up(i*sq(A),20)});
    }
    out.r=r;
    return out;
}
long long visited=0,counts[12]={};
int depth=0;
inline int verify(Box& src){
    auto &[d,D,q,x,y]=src;
    d.u=min(d.u,D.u); D.l=max(D.l,d.l);
    if(d.l>d.u||D.l>D.u)return 1;
    q.l=max(q.l,S-d.u-D.u);
    if(q.l>q.u)return 1;
    I b=S-d.l,B=S-D.l,b0=S-d.u,B0=S-D.u,goal=S+low(q.l);
    I X=row(d,S),Y=row(D,S);
    // h:j may be stronger than h:l, but its Bell score is at most min(b,d,1/2).
    if(B0<=d.u) Y=max(Y,min(c(250)+M(min({b,d.u,S/2}),true),
                                  c(150)+M(min({b,d.u,S/2}),false)));
    if(X+Y<=goal)return 2;
    q.u=min(q.u,rup(X+Y-S));
    if(q.l>q.u)return 1;
    I C1=min(S,q.u+D.u),C2=min(S,q.u+d.u);
    I p1=row(d,C1),p2=row(D,C2);
    x.l=max(x.l,root(pos(goal-Y-p1)));
    y.l=max(y.l,root(pos(goal-X-p2)));
    I n1=min(N(b),mul(gam,d.u)),n2=min(N(B),mul(gam,D.u));
    x.u=min({x.u,n1,N(D.u),2*d.u-y.l});
    y.u=min({y.u,N(min({b,d.u,S/2})),mul(gam,d.u),2*d.u-x.l});
    if(x.u<x.l||y.u<y.l)return 3;
    I tau=min(S/2,up(min(d.u,pos(q.u+d.u+D.u-S)),2));
    I g=min(S/2,up(S+rup(mul(d.u,D.u)),4));
    I fx=f(x.l),fy=f(y.l);
    I lo=max(0LL,(S+max(fx,fy))/2);
    for(int k=0;k<3&&lo>g;k++){
        I w=pos(root(lo*(S-g)/S)-rup(mul(g,S-lo)));
        I bot=low(w);
        if(bot>tau)return 4;
        g=min(g,S/4+up(rup(mul(pos(d.u-2*bot),pos(D.u-2*bot)))*S,4*(S-bot)));
    }
    I F=min(S,sq(rup(mul(g,S-tau))+rup(mul(tau,S-g))));
    I cap=rup(sq(F)+sq(S-F))-(S-F);
    I path=2*S-pos(S-2*q.u)*7639/30000;
    I chain=N(up(pos(path-b0-B0),2));
    x.u=min({x.u,cap,chain});
    y.u=min({y.u,cap,chain});
    if(x.u<x.l||y.u<y.l)return 4;
    if(b0+B0+fx+fy>max(c(1600),up(4*(S+q.u),3)))return 5;
    X=min(X,p1+sq(x.u)); Y=min(Y,p2+sq(y.u));
    if(X+Y<=goal)return 6;
    I h4=c(2605552,1000000);
    I a1=min(path-2*b0-fy,h4-2*b0-2*fy-B0);
    I a2=min(path-2*B0-fx,h4-2*B0-2*fx-b0);
    n1=min(n1,N(min(S,pos(a1))));
    n2=min(n2,N(min(S,pos(a2))));
    if(G(x.l)>d.u||G(y.l)>D.u)return 3;
    Pay L=price(d,x,n1,C1,X),R=price(D,y,n2,C2,Y);
    if(L.r+R.r<=goal)return 7;
    I U=sq(S+up(2*q.u,3));
    for(int i=1;i<K;i++){
        I l=min(L.cost[i],up(L.r*(20-i),20));
        I r=min(R.cost[i],up(R.r*(20-i),20));
        if(l+r+up(i*U,20)<=goal)return 8;
    }
    x.l=max(x.l,root(pos(goal-R.r-p1)));
    y.l=max(y.l,root(pos(goal-L.r-p2)));
    if(x.u<x.l||y.u<y.l)return 3;
    return 0;
}
void recur(Box box,int level){
    int ok=verify(box);
    ++visited; depth=max(depth,level);
    if(ok){++counts[ok];return;}
    constexpr I weights[5]={5,4,3,2,2};
    int j=0;
    for(int i=1;i<5;i++)if(weights[i]*(box[i].u-box[i].l)>weights[j]*(box[j].u-box[j].l))j=i;
    I m=(box[j].l+box[j].u)/2;
    if(m==box[j].l||level>122||visited>50000000){
        printf("Undecided after %lld nodes depth %d\n",visited,level);
        for(auto a:box)printf("%.10f %.10f\n",double(a.l)/S,double(a.u)/S);
        std::exit(3);
    }
    Box left=box;
    left[j].u=m;box[j].l=m;
    recur(left,level+1); recur(box,level+1);
}
int run(int first,int last){
    assert(first>=0 && first<last && last<=100);
    rowprice::prepare();
    for(int n=first;n<last;++n){
        Box box{{ {max(S*8/100,n*S/100),up((n+1)*S,100)}, {0,S},{0,S},{0,S},{0,S} }};
        recur(box,0);
        if(n%10==9){printf("through %d, nodes %lld depth %d\n",n+1,visited,depth);fflush(stdout);}
    }
    printf("PASS square two rows %d %d nodes %lld leaves %lld depth %d\n",
           first,last,visited,(visited+last-first)/2,depth);
    for(int i=1;i<=8;i++)printf(" %lld",counts[i]);
    printf("\n");return 0;
}
}
int main(int argc,char**argv){
    return pairproof::run(argc>=2?std::atoi(argv[1]):8,argc>=3?std::atoi(argv[2]):100);
}
