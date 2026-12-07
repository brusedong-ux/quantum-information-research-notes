// Independent four-edge check on the actual mixed-state marginal data.
#define main existing_four_edge_program
#include "../four-qubit/20261207-high-witness.cpp"
#undef main

using NBox=std::array<Range,4>;
I singlet_lo(I n){return std::max(Q/4,rl(2*ml(n,Q+n))-n);}
I cone_lower(I a,I b,I x,I z){
    I d=a-b;
    I radical=rl(ml(std::abs(d),std::abs(d))+2*(ml(x,x)+ml(z,z)));
    return a+b-Q+2*std::max<I>(0,radical+a+b-2*Q);
}
int mixed_check(NBox box){
    auto& a=box[0];auto& b=box[1];auto& x=box[2];auto& z=box[3];
    for(auto e:{&b,&x,&z})e->h=std::min(e->h,a.h);
    z.h=std::min(z.h,x.h);a.l=std::max({a.l,b.l,x.l,z.l});x.l=std::max(x.l,z.l);
    constexpr I adj=(209*Q+199)/200;
    for(auto h:{&a,&b})for(auto k:{&x,&z}){
        I caplo=std::max<I>(0,2*singlet_lo(h->l)-Q), caphi=std::max<I>(0,2*singlet_lo(k->l)-Q);
        I gamma=(2*Q+4*rh(2*Q)+6)/7;
        k->h=std::min({k->h,adj-h->l,mh(gamma,Q-caplo)});
        h->h=std::min({h->h,adj-k->l,mh(gamma,Q-caphi)});
        if(caplo>0)k->h=std::min(k->h,upperU(std::max<I>(0,(rh(3*(Q-ml(caplo,caplo)))-caplo+1)/2)));
        if(caphi>0)h->h=std::min(h->h,upperU(std::max<I>(0,(rh(3*(Q-ml(caphi,caphi)))-caphi+1)/2)));
    }
    for(auto r:box)if(r.h<r.l)return 1;
    I sumsq=0,score=0,f=0;
    for(auto r:box){sumsq+=ml(r.l,r.l);score+=scorehi(r.h);f+=singlet_lo(r.l);}
    I t=rl(std::max<I>(0,sumsq-Q));
    if(5*f>=14*Q)t=std::max(t,(3*f-8*Q)/2);
    t=std::max({t,cone_lower(a.l,b.l,x.l,z.l),cone_lower(x.l,z.l,a.l,b.l)});
    I s=a.l+b.l,h=x.l+z.l;
    t=std::max(t,(10*(s+h-Q)-9*(2*Q-std::max(s,h)))/10-1);
    if(t>Q)return 1;
    // At fixed t0 the gap sum f -f(max{t0,matching sums-1}) is
    // nondecreasing in each negativity; compare at the upper endpoints.
    I eff=std::max({t,a.h+b.h-Q,x.h+z.h-Q});
    if(score<Q+scorelo(eff))return 2;
    return 0;
}

int main(int argc,char**argv){
    int num=argc>1?std::stoi(argv[1]):41,den=argc>2?std::stoi(argv[2]):16;
    initialize(num,den);
    NBox init{{{0,(99*Q+99)/100},{0,Q},{0,Q},{0,Q}}};
    std::vector<NBox> pending{init};std::array<I,3> leaves{};I visits=0;
    while(!pending.empty()){
        NBox v=pending.back();pending.pop_back();if(++visits>50000000)throw std::runtime_error("visit limit");
        int k=mixed_check(v);if(k){++leaves[k];continue;}
        int axis=0;for(int i=1;i<4;++i)if(v[i].h-v[i].l>v[axis].h-v[axis].l)axis=i;
        if(v[axis].h-v[axis].l<=Q/(1<<21)){std::cout<<"unresolved";for(auto r:v)std::cout<<" "<<double(r.l)/Q;std::cout<<"\n";return 1;}
        I mid=(v[axis].l+v[axis].h)/2;NBox next=v;next[axis].l=v[axis].h=mid;
        pending.push_back(next);pending.push_back(v);
    }
    std::cout<<"PASS "<<num<<"/"<<den<<" visits="<<visits<<" empty="<<leaves[1]<<" score="<<leaves[2]<<"\n";
}
