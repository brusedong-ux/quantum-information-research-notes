// Outward-rounded certificate for the two matched quadratic cones.
// All intervals are closed. Grid operations use safe integers.
const Q = 2 ** 20;
function safe(n) {
  if (!Number.isSafeInteger(n)) throw Error("unsafe integer evaluation");
  return n;
}
function down(n, d) {
  if (d <= 0) throw Error("nonpositive denominator");
  safe(n); safe(d);
  let k = Math.floor(n / d);
  while (safe(k*d) > n) k--;
  while (safe((k+1)*d) <= n) k++;
  return k;
}
const up = (n,d) => -down(-n,d);
const lm = (a,b) => down(safe(a*b),Q);
const um = (a,b) => up(safe(a*b),Q);
const ld = (a,b) => down(safe(a*Q),b);
const ud = (a,b) => up(safe(a*Q),b);
function nsqrt(n) {
  safe(n);
  if(n<0) throw Error("negative radicand");
  let k = Math.floor(Math.sqrt(n));
  while(safe(k*k)>n)k--;
  while(safe((k+1)*(k+1))<=n)k++;
  return k;
}
const ls = x => nsqrt(safe(x*Q));
function us(x) { const k=ls(x); return k*k === x*Q ? k : k+1; }
const uU = p => up(us(2*Q+2*um(p,p))+p-Q,2);
const uV = (p,e) => up(p+e+us(um(p-e,p-e)+4*um(e,e)),2);
const upperGamma = ud(2*Q+4*us(2*Q),7*Q);
const low = (n,d) => down(n*Q,d);
const high = (n,d) => up(n*Q,d);
let accepted=0,excluded=0,nodes=0,maxdepth=0,worst=-Infinity;

function gap(a,b,x,z,T) {
  const slack=Math.max(0,down(T+Q,2)-a-b);
  const extra=down(slack,4);
  return um(x,x)+um(z,z)-2*lm(Q-a+extra,Q-b+extra);
}

function inspect(box) {
  // Each consecutive pair is the closed lower/upper endpoint for the
  // Bell scores of the head, opposite edge, failure weight, and two tails.
  let [b,B,d,D,e,E,x,X,z,Z] = box;
  D=Math.min(D,B);
  E=Math.min(E,up(Q-b,2));
  B=Math.min(B,Q-2*e); D=Math.min(D,B);
  X=Math.min(X,B); Z=Math.min(Z,X); x=Math.max(x,z);
  // A zero clipped parameter is always allowed; for positive parameters
  // the Bell-projector ellipse bounds both adjacent scores.
  if(b>B || d>D || e>E || x>X || z>Z) return null;
  const ellipseCap=Math.max(0,up(us(Math.max(0,3*Q-3*lm(b,b)))-b,2));
  X=Math.min(X,ellipseCap);Z=Math.min(Z,ellipseCap);
  if(x>X || z>Z) return null;
  const t=Q-2*e;
  // Lower bounds on B/(1-2e), D/(1-2e). The upper endpoint E of the
  // failure weight is used for the increasing factors in K and for Z.
  const c=ld(b,t), h=ld(d,t);
  const mu=down(lm(c,h),2);
  const K=Math.max(0,2*us(um(um(E,Q-E),Q-lm(mu,mu)))-lm(Q-2*E,mu));
  const cap=Math.min(um(upperGamma,Q-b),K);
  const nu=[Math.min(uU(B),uV(B,E)),Math.min(uU(D),uV(D,E)),
            Math.min(uU(X),cap),Math.min(uU(Z),cap)];
  const plus=ls(lm(lm(Q-E,Q+c),Q+h));
  const minus=us(um(um(E,Q-c),Q-h));
  const diff=Math.max(0,plus-minus);
  let T=Math.max(b,2*(b+d)-Q,lm(diff,diff)-Q);
  // A two-qubit Bell overlap is at least 1/4 even if its score is zero.
  // Thus boxes crossing a clipped-zero boundary need no special mode.
  const twiceF=(v)=>v>0?Q+v:Q/2;
  const f2=twiceF(b)+twiceF(d)+twiceF(x)+twiceF(z);
  if(5*f2>=28*Q) T=Math.max(T,down(3*f2,2)-7*Q);
  const bound=Math.max(gap(...nu,T),gap(nu[2],nu[3],nu[0],nu[1],T));
  return [bound,[b,B,d,D,e,E,x,X,z,Z]];
}
function visit(box,depth) {
  ++nodes; maxdepth=Math.max(maxdepth,depth);
  const g=inspect(box);
  if(!g){++excluded;return;}
  const [bound,rect]=g;
  if(bound<=0){++accepted;worst=Math.max(bound,worst);return;}
  if(depth>105 || nodes>80000000 || rect.every((x,i)=>i%2 || rect[i+1]-x<2)) {
    throw Error(JSON.stringify({bound,rect,depth,nodes,accepted,excluded}));
  }
  let which=0,best=-Infinity;
  for(let i=0;i<rect.length;i+=2){
    const w=rect[i+1]-rect[i];
    const score=w*[1,.75,1.3,.4,.4][i/2];
    if(score>best){best=score;which=i;}
  }
  const mid=down(rect[which]+rect[which+1],2);
  const left=rect.slice(),right=rect.slice(); left[which+1]=mid;right[which]=mid;
  visit(left,depth+1);visit(right,depth+1);
}
visit([low(44,100),high(95,100),0,high(95,100),0,high(28,100),0,Q/2,0,Q/2],0);
console.log(JSON.stringify({grid:Q,accepted,excluded,nodes,maxdepth,worst}));
