"use strict";

function exactNat(x,label,min=0n){
 const z=typeof x==="bigint"?x:Number.isSafeInteger(x)?BigInt(x):-1n;
 if(z<min)throw new RangeError(label+" must be an exact integer >= "+min);
 return z;
}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function lesser(a,b){return a<b?a:b;}
function nestedModel(moduli,budgets,opts){
 if(!Array.isArray(moduli)||!Array.isArray(budgets)||moduli.length!==3||budgets.length!==3)throw new TypeError("need three moduli and three budgets");
 if(!opts||typeof opts!=="object"||Array.isArray(opts))throw new TypeError("options must be an object");
 const d=moduli.map(x=>exactNat(x,"modulus",1n)), asked=budgets.map(x=>exactNat(x,"budget"));
 if(new Set(d).size!==3)throw new RangeError("merge equal moduli before solving");
 const g=d.reduce(gcd), a=d[0]/g,b=d[1]/g,C=d[2]/g,h=gcd(a,b),A=a/h,B=b/h;
 if(gcd(C,a)!==1n||gcd(C,b)!==1n)throw new RangeError("the third normalized modulus must be coprime to both of the first two");
 const mode=opts.mode??"atMost",distinct=opts.distinct??true;
 if(!["atMost","exact"].includes(mode)||typeof distinct!=="boolean")throw new RangeError("invalid count mode or distinct flag");
 if(mode==="exact"&&distinct&&asked.some((k,i)=>k>d[i]))throw new RangeError("no such exact distinct quota");
 const effective=asked.map((x,i)=>lesser(x,d[i])), [x,y,z]=effective;
 const u=x/A,r=x%A,v=y/B,s=y%B,w=z/C,t=z%C;
 const M=g*h*A*B*C,period=exactNat(opts.period??M,"period",1n);
 if(period%M)throw new RangeError("period must be a multiple of the least common period");
 return {d,asked,g,h,A,B,C,mode,distinct,effective,u,r,v,s,w,t,M,period};
}

// The first two axes are the extra-overlap pair. "Inner" block labels
// are outer*h + inner; actual residue modulo g*h is outer + g*inner.
function maxNestedOverlapCoverage(moduli,budgets,opts={}){
 const m=nestedModel(moduli,budgets,opts),{d,g,h,A,B,C,u,r,v,s,w,t,M}=m;
 const limit=g*h, fullInner=u+v, outerOpen=g-w, firstOpen=w*h, reachable=outerOpen*h;
 const complete=fullInner>=reachable;
 let aStart,bStart,aPart=null,bPart=null,R=0n,qLow=0n,qHigh=0n,prePartialUncovered=0n,partialGain=0n;
 if(complete){
   aStart=firstOpen%limit;bStart=(firstOpen+u)%limit;
   if(r)aPart=(aStart+u)%limit;if(s)bPart=(bStart+v)%limit;
 }else{
   R=reachable-fullInner;
   qLow=t?lesser(h,R):0n;qHigh=R-qLow;
   // All R live blocks come first in the outer-open interval. If t>0,
   // this packs as many as possible under the partially deleted outer class.
   const lowStart=firstOpen,highStart=firstOpen+qLow,lowWeight=C-t,highWeight=C;
   aStart=(firstOpen+R)%limit;bStart=(firstOpen+R+u)%limit;
   prePartialUncovered=A*B*(qHigh*highWeight+qLow*lowWeight);
   const x=r*B,y=s*A,z=r*s, choices=[];
   function same(block,weight){choices.push({a:block,b:block,gain:weight*(x+y-z)});}
   function apart(a,wa,b,wb){choices.push({a,b,gain:wa*x+wb*y});}
   if(qHigh)same(highStart,highWeight);
   if(qLow)same(lowStart,lowWeight);
   if(qHigh>=2n)apart(highStart,highWeight,highStart+1n,highWeight);
   if(qLow>=2n)apart(lowStart,lowWeight,lowStart+1n,lowWeight);
   if(qHigh&&qLow){
     apart(highStart,highWeight,lowStart,lowWeight);
     apart(lowStart,lowWeight,highStart,highWeight);
   }
   let best=choices[0];for(const x of choices)if(x.gain>best.gain)best=x;
   if(!best)throw Error("missing live inner block");
   partialGain=best.gain;
   if(r)aPart=best.a;if(s)bPart=best.b;
 }
 const coveredInLeastPeriod=M-prePartialUncovered+partialGain;
 const compact=[
  {modulus:d[0],kind:"inner",fullStart:aStart,fullCount:u,partialBlock:aPart,partialCount:r},
  {modulus:d[1],kind:"inner",fullStart:bStart,fullCount:v,partialBlock:bPart,partialCount:s},
  {modulus:d[2],kind:"outer",fullStart:0n,fullCount:w,partialBlock:t?w:null,partialCount:t},
 ];
 return {...m,compact,complete,liveInnerBlocks:R,discountedLive:qLow,undiscountedLive:qHigh,
   prePartialUncovered,partialGain,coveredInLeastPeriod,
   covered:coveredInLeastPeriod*(m.period/M)};
}

function expandNestedWitness(solution,maxOutput=100000n){
 if(!solution||typeof solution!=="object")throw new TypeError("a compact result is required");
 const m=nestedModel(solution.d,solution.asked,{mode:solution.mode,distinct:solution.distinct,period:solution.period}),
 {g,h,A,B,C,d,asked,effective,mode,u,r,v,s,w,t}=m;
 const want=(mode==="exact"?asked:effective).reduce((x,y)=>x+y,0n);
 if(want>exactNat(maxOutput,"maxOutput",1n)||want>=4294967296n)throw new RangeError("explicit witness exceeds output limit");
 const compact=solution.compact,out=[], capacities=[A,B,C], counts=[u,v,w], part=[r,s,t];
 if(!Array.isArray(compact)||compact.length!==3)throw new RangeError("malformed compact plan");
 for(let i=0;i<3;i++){
   const inner=i<2,n=inner?g*h:g,x=compact[i];
   if(!x||x.modulus!==d[i]||x.kind!==(inner?"inner":"outer")||typeof x.fullStart!=="bigint"||
      x.fullStart<0n||x.fullStart>=n||x.fullCount!==counts[i]||x.partialCount!==part[i])throw new RangeError("malformed compact run");
   if(part[i]){
     const b=x.partialBlock;
     if(typeof b!=="bigint"||b<0n||b>=n||(b+n-x.fullStart)%n<x.fullCount)throw new RangeError("partial block overlaps a full run");
   }else if(x.partialBlock!==null)throw new RangeError("zero remainder has no partial block");
   const add=(block,count)=>{
     const residue=inner?block/h+g*(block%h):block, stride=inner?g*h:g;
     for(let j=0n;j<count;j++)out.push([d[i],residue+stride*j]);
   };
   for(let j=0n;j<x.fullCount;j++)add((x.fullStart+j)%n,capacities[i]);
   if(part[i])add(x.partialBlock,part[i]);
   if(mode==="exact")for(let j=effective[i];j<asked[i];j++)out.push([d[i],0n]);
 }
 return out;
}

module.exports={maxNestedOverlapCoverage,expandNestedWitness};
