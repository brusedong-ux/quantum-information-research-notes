// Pure-state linear support bound for either fixed matching; inputs shared
// with the higher-power pure four-edge witness certificate.
#define main existing_four_edge_program
#include "../four-qubit/20261207-high-witness.cpp"
#undef main

static int linear_check(const Box& box,int k,int m){
    auto [b,B]=box[0]; auto [d,D]=box[1]; auto [e,E]=box[2];
    auto [x,X]=box[3]; auto [y,Y]=box[4];
    E=std::min(E,(Q-b+1)/2); B=std::min(B,Q-2*e); D=std::min(D,B);
    I ell=(rh(3*(Q-ml(b,b)))-b+1)/2;
    X=std::min({X,B,std::max<I>(0,ell)}); Y=std::min(Y,X);
    if(b>B||d>D||e>E||x>X||y>Y)return 1;
    I den=Q-2*e, mu=dl(ml(b,d),2*mh(den,den));
    if(mu>Q/2)return 1;
    I K=2*rh(mh(mh(E,Q-E),Q-ml(mu,mu)))-ml(Q-2*E,mu);
    if(K<=0)return 2;
    I gamma=(2*Q+4*rh(2*Q)+6)/7, spill=std::min(K,mh(gamma,Q-b));
    I a1=std::min(Q,dl(b,den)), a2=std::min(Q,dl(d,den));
    I na=std::min(upperU(B),spectralV(B,E,a1));
    I nb=std::min(upperU(D),spectralV(D,E,a2));
    I nx=std::min({spill,upperU(X),crosscap(K,X)});
    I nz=std::min({spill,upperU(Y),crosscap(K,Y)});
    const I adjacent=(209*Q+199)/200;
    na=std::min(na,adjacent-x); nb=std::min(nb,adjacent-x);
    nx=std::min(nx,adjacent-b);nz=std::min(nz,adjacent-b);
    I h=na+nb,j=nx+nz;
    I Z=std::max<I>(0,rl(ml(Q-E,ml(Q+a1,Q+a2)))-rh(mh(E,mh(Q-a1,Q-a2))));
    I R=std::max((Q+b)/2,ml(Z,Z)/2);
    I f=0;for(I score:{b,d,x,y})f+=score>0?(Q+score)/2:Q/4;
    if(5*f>=14*Q)R=std::max(R,(3*f-6*Q)/2);
    // min(h,j,h+j-R) increases in both actual matching sums.
    I common=std::min({h,j,h+j-R});
    return m*common<=k*(2*Q-std::max(h,j))?3:0;
}

int main(int argc,char**argv){
    int k=argc>1?std::stoi(argv[1]):9,m=argc>2?std::stoi(argv[2]):10;
    Box initial{{{2*Q/5,(99*Q+99)/100},{0,(99*Q+99)/100},{0,(3*Q+9)/10},{0,Q/2},{0,Q/2}}};
    std::vector<Box> pending{initial}; std::array<I,4> leaves{}; I total=0;
    while(!pending.empty()){
        Box v=pending.back();pending.pop_back();if(++total>20000000)throw std::runtime_error("visit limit");
        int pass=linear_check(v,k,m); if(pass){++leaves[pass];continue;}
        int axis=0;std::array<int,5> ws{2,2,4,1,1};
        for(int a=1;a<5;++a)if((v[a].h-v[a].l)*ws[a]>(v[axis].h-v[axis].l)*ws[axis])axis=a;
        if(v[axis].h-v[axis].l<=Q/(1<<20)){
            std::cout<<"unresolved";for(auto r:v)std::cout<<" "<<double(r.l)/Q;std::cout<<"\n";return 1;
        }
        I mid=(v[axis].l+v[axis].h)/2;Box right=v;right[axis].l=v[axis].h=mid;
        pending.push_back(right);pending.push_back(v);
    }
    std::cout<<"PASS "<<k<<"/"<<m<<" visits="<<total<<" empty="<<leaves[1]<<" zeros="<<leaves[2]<<" support="<<leaves[3]<<"\n";
}
