# nested-overlap-residue-cover

Exact, dependency-free CommonJS for choosing congruence classes at three moduli in a uniform complete period. The first two moduli may share an extra factor; after dividing out the common gcd, the third must be coprime to both. The solver constructs an optimal compact witness without enumerating periods, blocks, or phases. No file, network, or process operations are performed.

```js
const { maxNestedOverlapCoverage, expandNestedWitness } =
  require('nested-overlap-residue-cover');

const result = maxNestedOverlapCoverage([8, 12, 10], [3, 2, 4]);
// result.covered === 103n in result.M === 120n.
const phases = expandNestedWitness(result);
// Each phase is a [modulus, residue] BigInt pair.
```

## API

`maxNestedOverlapCoverage(moduli, budgets, options?)` accepts three distinct positive moduli in the order `[a,b,c]` and three nonnegative budgets. Input integers may be BigInt or safe integer Number. Let `g` be the common gcd, with `a=g*h*A`, `b=g*h*B`, `c=g*C`, `gcd(A,B)=1`, and `gcd(C,h*A*B)=1`. Arrange the moduli so the extra-overlap pair, if present, comes first. The pairwise-coprime-normalized case `h=1` is also supported. Equal moduli must be combined outside this three-distinct-modulus interface.

`period` may be a positive multiple of `M=g*h*A*B*C`; it defaults to `M`. `covered` gives the optimum in that period; `coveredInLeastPeriod` gives the corresponding value in `M`. The return value includes the compact phase plan and the quantities used to compute the optimum.

- `mode: 'atMost'` (default) allows no more than the budget at each modulus.
- `mode: 'exact'` requests every phase count. `distinct: true` (default) rejects exact requests above the number of residues at any modulus. `distinct: false` allows extra requests to repeat a phase. Repetition adds no coverage.
- Distinctness applies within one modulus. Phases from the different families may overlap; the algorithm accounts for that overlap.
- `expandNestedWitness(result, maxOutput?)` expands actual phase pairs, default limit 100,000, and throws `RangeError` rather than enumerating an unbounded witness.

## Exact calculation

In each outer class modulo `g`, the first two families act on `h` separate `A` by `B` inner grids. A third-family phase removes one of `C` layers across every inner grid in its outer class.

Write the effective distinct counts as `U*A+r`, `V*B+s`, and `W*C+t`. Each family can be made optimal with whole blocks and at most one partial. If `U+V >= h*(g-W)`, full coverage is possible. Otherwise, after disjoint full blocks, `R=h*(g-W)-U-V` inner blocks are live. If `t>0`, put `min(h,R)` live blocks under the third partial, giving them layer weight `C-t`; other live blocks have weight `C`. If `t=0`, all live blocks have weight `C`.

An `a` partial gains `r*B` cells per remaining layer; a `b` partial gains `s*A`. In a common block subtract their intersection `r*s` before multiplying by its layer weight. In separate blocks weight each gain independently. Compare the feasible same-block and ordered separate-block choices over the two layer types; that determines the exact optimum. It is sometimes better to let the pair overlap in the heavier block than to put one partial in a discounted block.

The compact plan lists cyclic runs of fully selected outer or inner blocks and optional partial labels. An inner label `j*h+p` represents outer residue `j` and inner residue `p`, with phases `j+g*p+g*h*v`. An outer label `j` at the third modulus gives phases `j+g*v`. The compact calculation uses Euclidean gcd plus a fixed number of BigInt operations; expansion scales with its explicit output length. This does not claim to solve weighted, incomplete-period, or arbitrary three-way overlaps.

The included `node:test` suite uses direct literal subset unions and unrestricted block allocations as independent oracles, and checks constructive phases, repeated quotas, guards, and very large periods. No extra packages are needed.

MIT licensed.
