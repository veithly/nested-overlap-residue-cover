'use strict';

const test=require('node:test');
const assert=require('node:assert/strict');
const {maxNestedOverlapCoverage,expandNestedWitness}=require('../index.js');

function assertTrue(x,why){assert.ok(x,why);}
function pop(x){x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
function literalMasks(m,L){
 const n=1<<m, lanes=Math.ceil(L/32), basis=Array.from({length:lanes},()=>new Uint32Array(m));
 for(let x=0;x<L;x++)basis[x>>>5][x%m]|=1<<(x&31);
 const table=Array.from({length:lanes},()=>new Uint32Array(n)), counts=new Uint8Array(n);
 for(let i=1;i<n;i++){
   const b=i&-i,j=i^b,r=31-Math.clz32(b);counts[i]=counts[j]+1;
   for(let p=0;p<lanes;p++)table[p][i]=table[p][j]|basis[p][r];
 }
 return {n,lanes,table,counts};
}
function literalOracle([a,b,c],L){
 const X=literalMasks(a,L),Y=literalMasks(b,L),Z=literalMasks(c,L);
 const ix=(u,v,w)=>(u*(b+1)+v)*(c+1)+w;
 const best=new Uint32Array((a+1)*(b+1)*(c+1));
 for(let x=0;x<X.n;x++)for(let y=0;y<Y.n;y++)for(let z=0;z<Z.n;z++){
   let count=0;for(let j=0;j<X.lanes;j++)count+=pop(X.table[j][x]|Y.table[j][y]|Z.table[j][z]);
   const p=ix(X.counts[x],Y.counts[y],Z.counts[z]);if(count>best[p])best[p]=count;
 }
 return {ix,best,tuples:X.n*Y.n*Z.n};
}
function countActual(L,phases){
 let n=0;for(let i=0;i<L;i++)if(phases.some(([d,r])=>BigInt(i)%d===r))n++;return n;
}
function verifyWitness(s,L){
 const phases=expandNestedWitness(s),seen=new Set(),counts=[0n,0n,0n];
 for(const [d,r] of phases){
   const j=s.d.indexOf(d), k=d+":"+r;assertTrue(j>=0&&r>=0n&&r<d,"literal phase range");
   if(s.distinct)assertTrue(!seen.has(k),"distinct phase violated");
   seen.add(k);counts[j]++;
 }
 assertTrue(counts.every((n,i)=>n===(s.mode==="exact"?s.asked[i]:s.effective[i])),"actual quotas");
 assertTrue(BigInt(countActual(L,phases))===s.coveredInLeastPeriod,"literal constructive value");
}
function assignments(max,n){
 const out=[],a=[];
 function go(i,c){
   if(i===n){out.push({a:a.slice(),c});return;}
   for(let z=0;z<=max;z++){a.push(z);go(i+1,c+z);a.pop();}
 }
 go(0,0);return out;
}
// Independent unrestricted integer-occupancy enumeration: no extreme,
// packing, discount placement, or pair-pattern pruning.
function occupancyOracle(g,h,A,B,C){
 const gh=g*h,L=g*h*A*B*C, X=assignments(A,gh),Y=assignments(B,gh),Z=assignments(C,g);
 const dims=[gh*A+1,gh*B+1,g*C+1],best=new Uint32Array(dims.reduce((x,y)=>x*y,1)),u=new Uint32Array(g);
 const ix=(a,b,c)=>(a*dims[1]+b)*dims[2]+c;
 for(const x of X)for(const y of Y){
   u.fill(0);
   for(let j=0;j<g;j++)for(let k=0;k<h;k++){
     const i=j*h+k;u[j]+=(A-x.a[i])*(B-y.a[i]);
   }
   const base=ix(x.c,y.c,0);
   for(const z of Z){
     let remain=0;for(let j=0;j<g;j++)remain+=u[j]*(C-z.a[j]);
     const cover=L-remain, p=base+z.c;if(cover>best[p])best[p]=cover;
   }
 }
 return {dims,best,tuples:X.length*Y.length*Z.length,L};
}

test('a partial outer phase changes the optimal pair placement',()=>{
 const a=maxNestedOverlapCoverage([8,12,10],[3,2,4]);
 const b=maxNestedOverlapCoverage([8,12,10],[3,2,1]);
 assert.equal(a.covered,103n);assert.equal(a.partialGain,25n);
 assert.equal(a.compact[0].partialBlock,a.compact[1].partialBlock);
 assert.equal(b.covered,74n);assert.equal(b.partialGain,32n);
 assert.ok(b.compact[0].partialBlock!==b.compact[1].partialBlock);
 verifyWitness(a,120);verifyWitness(b,120);
});

test('complete coverage uses full outer and full inner block capacities',()=>{
 const d=[8,12,10];
 const f=maxNestedOverlapCoverage(d,[3,6,4]);
 assert.equal(f.complete,false);
 const x=maxNestedOverlapCoverage(d,[6,3,4]);
 assert.equal(x.complete,true);assert.equal(x.covered,120n);verifyWitness(x,120);
 const y=maxNestedOverlapCoverage(d,[8,11,10]);
 assert.equal(y.complete,true);assert.equal(y.covered,120n);verifyWitness(y,120);
});

test('exact distinct versus exact repeated, and scaling to a complete period',()=>{
 const d=[4,8,6],q=[9,10,6];
 const u=maxNestedOverlapCoverage(d,q,{mode:'exact',distinct:false,period:72n});
 assert.equal(u.covered,72n);verifyWitness(u,24);
 assert.throws(()=>maxNestedOverlapCoverage(d,q,{mode:'exact'}),RangeError);
 const z=maxNestedOverlapCoverage(d,[3,3,2],{mode:'exact',period:72n});
 verifyWitness(z,24);assert.equal(z.covered,3n*z.coveredInLeastPeriod);
});

test('h=1 specializes to the common-gcd coprime normalized case',()=>{
 const x=maxNestedOverlapCoverage([4,6,10],[1,2,3]);
 assert.equal(x.h,1n);assert.equal(x.covered,44n);verifyWitness(x,60);
 const n=maxNestedOverlapCoverage([2,4,3],[0,0,0]);
 assert.equal(n.covered,0n);verifyWitness(n,12);
});

test('literal subset oracle for every quota in six small families',()=>{
 for(const d of [[2,4,3],[4,6,5],[4,8,3],[6,9,5],[4,8,6],[4,6,10]]){
   const z=maxNestedOverlapCoverage(d,[0,0,0]),L=Number(z.M),o=literalOracle(d,L);
   for(let i=0;i<=d[0];i++)for(let j=0;j<=d[1];j++)for(let k=0;k<=d[2];k++){
     const x=maxNestedOverlapCoverage(d,[i,j,k]);
     assert.equal(x.covered,BigInt(o.best[o.ix(i,j,k)]));
     assert.equal(x.complete,x.covered===BigInt(L));
     verifyWitness(x,L);
   }
 }
});

test('unrestricted allocations independently check layered occupancy maxima',()=>{
 for(const [g,h,A,B,C] of [[2,2,2,3,5],[3,2,1,2,3],[2,3,1,2,5]]){
   const d=[g*h*A,g*h*B,g*C],o=occupancyOracle(g,h,A,B,C);
   for(let v=0;v<o.best.length;v++){
     let q=v;const k=[];
     for(let i=2;i>=0;i--){k[i]=q%o.dims[i];q=Math.floor(q/o.dims[i]);}
     const x=maxNestedOverlapCoverage(d,k);
     assert.equal(x.covered,BigInt(o.best[v]));
     if(v%23===0)verifyWitness(x,o.L);
   }
 }
});

test('large BigInt period, tiny constructive witness, and guarded huge expansion',()=>{
 const g=1n<<170n,h=3n**80n,A=2n**87n,B=5n**53n,C=7n**60n,d=[g*h*A,g*h*B,g*C];
 const x=maxNestedOverlapCoverage(d,[1n,1n,1n]);
 assert.equal(x.covered,B*C+A*C+h*A*B);
 assert.equal(expandNestedWitness(x,3n).length,3);
 const y=maxNestedOverlapCoverage(d,[d[0],1n,0n]);
 assert.equal(y.covered,y.M);assert.throws(()=>expandNestedWitness(y,100n),RangeError);
});

test('reject unsupported overlap, incompatible period, or a malformed witness',()=>{
 assert.throws(()=>maxNestedOverlapCoverage([6,10,15],[1,1,1]),RangeError);
 assert.throws(()=>maxNestedOverlapCoverage([4,4,3],[1,1,1]),RangeError);
 assert.throws(()=>maxNestedOverlapCoverage([8,12,10],[3,2,1],{period:130n}),RangeError);
 assert.throws(()=>maxNestedOverlapCoverage([8,12,10],[3,2,-1]),RangeError);
 const x=maxNestedOverlapCoverage([8,12,10],[3,2,1]), c=x.compact.map(v=>({...v}));
 c[0].fullCount=1n<<400n;
 assert.throws(()=>expandNestedWitness({...x,compact:c}),RangeError);
});
