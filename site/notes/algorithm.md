---
id: algorithm
number: 4
title: Signed convex enclosure via max-plus matrix multiplication
project: signed-convex-enclosure
type: research-note
status: unreviewed
revised: '2026-12-19'
topics:
- computational-geometry
- algorithms
- matrix-multiplication
techniques:
- max-plus
- dynamic-programming
kind: Claim
formula: O(n^p)\ \text{time}
summary: Balancing slope classes by edge count transfers a square max-plus product bound to signed convex
  enclosure and largest convex subset without an extra logarithmic factor. The bound covers hull recovery.
statement: If square max-plus products take $O(n^p)$ time for fixed $2<p<3$, so do signed enclosure and largest convex subset.
proof:
  edges:
  - chains:split
  - split:count
  - count:products
  - statement:products
  group: Computation
  name: Max-plus products
  scope: Count running time, including recovery of a hull. Use exact geometric comparisons and assume a square
    max-plus product routine with exponent 2 < p < 3. Its operations need not form a max-plus circuit.
  steps:
  - - target: chains
      label: Two chains
      explanation: Split the hull at its extreme sites. Score the two chains separately while counting boundary
        sites correctly.
  - - target: split
      label: Slope split
      explanation: Split at the median edge in slope order, keeping equal slopes together. Each chain crosses a split at most once.
  - - target: count
      label: Count pairs
      explanation: Large blocks use only large rank subtrees. Count input and output pairs separately at each scale.
    - target: statement
      label: Product assumption
      explanation: Assume a square max-plus product of side h takes O(h^p) time for fixed 2 < p < 3.
  - - target: products
      label: Transfer the exponent
      explanation: Sum the product costs by shortest side. Geometric decay absorbs the logarithms for p > 2.
---

Given *n* planar points with signed weights, find a convex polygon maximizing the weight inside or on its boundary. There is no limit on the number of sides. A negative point on an edge counts, even when it is not a vertex.

The basic operation is to join a chain ending at *a* to one starting there. Maximizing over the join point looks like a max-plus matrix product:

$$
(A\star B)[s,t]=\max_a\{A[s,a]+B[a,t]\}.
$$

Only some joins are legal. Group them into blocks in which every join works. The largest blocks are the most expensive, but they occur near the top of the slope tree and use few labels. Counting pairs separately at each scale removes a logarithmic loss.

> **Conditional bound.** Fix $2<p<3$. Suppose square max-plus products of side *h* take $O(h^p)$ time. Then signed convex enclosure, including recovery of an optimal hull, takes $O(n^p)$ time. The same holds for finding a largest subset in strictly convex position. {#statement}

**Consequences for real weights.** Negating both inputs and the output turns a min-plus product into a max-plus product. The following times come from the cited product algorithms. The contribution here is the geometric reduction.

- [Essayag and Zabokritskiy, Theorem 1.1](cite:deterministic-apsp) give a deterministic $O(n^{2.9929729})$ bound.
- [Bringmann and Gorbachev, proof of Lemma D.1](cite:threshold-product) give Las Vegas expected time $n^{963/322+o(1)}$. Set each threshold to the sum of the corresponding row and column minima so that every candidate qualifies. Their exponent is $3-(3/46)/7$.
- **Conditional on [Liu’s preprint, Theorem 1.1](cite:sparse-listing)**, the bounds become $O(n^{2.8543})$ Las Vegas expected and $O(n^{2.8549})$ deterministic. For polynomially bounded integers, the same theorem gives deterministic $O(n^{2.8543})$. I have not independently verified the full product proof.

**Model.** For polynomially bounded integer weights, assume the product bound for entries of magnitude at most $h^c$ for every fixed positive *c*, with logarithmic words. For finite real weights, assume the bound on finite reals and exact unit-cost score addition, subtraction and comparison. Both models require unit-cost exact coordinate order, orientation and slope comparisons. Polynomially bounded integer coordinates need only a constant number of logarithmic words per predicate. Deterministic time transfers directly; a Las Vegas product gives an always-correct algorithm with the stated expected time. Only product values are needed.

## 1. Turn a hull into two independent chains {#chains}

Combine weights at coincident locations, keeping *n* as the original input size. For vertex counts keep one copy. Zero or one location is immediate. Order the rest lexicographically by *(x,y)*. This is horizontal order after a sufficiently small positive shear $x\gets x+\lambda y$. No numerical choice is needed: the shear has determinant one, so it preserves cross products comparing rightward directions, including ties. Below, *x* refers to the sheared coordinate.

For a rightward edge *ab* restrict attention to $x_a<x_q\le x_b$. Let $A_{\ge}(a,b)$ sum the weights of these points on or above the edge, and $A_{>}(a,b)$ sum those strictly above it.

- For the lower chain, maximize the sum of $A_{\ge}$ along rightward edges of strictly increasing slope. Call the best score from *s* to *t* $L[s,t]$.
- For the upper chain, maximize the sum of $-A_{>}$ along rightward edges of strictly decreasing slope. Call this $H[s,t]$.

For each endpoint pair the best enclosed weight is

$$
w(s)+L[s,t]+H[s,t].
$$

Take the maximum over rightward pairs, all singleton weights and zero.

**Proof.** The hull of all collected points lies inside the original polygon and collects exactly the same points. Delete collinear intermediate vertices without dropping their weights. The lower and upper hull chains now have the required strict turns. Conversely, two such chains with common endpoints bound a convex region: the lower graph is convex and below the endpoint chord, the upper graph concave and above it. Hence the chains can be optimized independently.

At every input abscissa after *s* through *t*, exactly one edge per chain owns that abscissa. Subtracting the weight strictly above the upper graph from the weight on or above the lower graph counts both boundaries correctly. Only *s* remains to add. Two direct edges give a segment. A point or segment can be thickened by a small square without reaching any other input, since the excluded set is finite. The empty solution is realized away from all points.

**Preprocessing.** For each start *a*, sort its rightward edges by slope and give tied slopes one rank. Insert the endpoints *b* in horizontal order into a balanced tree storing weight sums by rank. Just after inserting *b*, the inclusive and strict suffix sums at its rank are exactly the two charges: a point is above the line precisely when its slope from *a* is larger. This costs $O(n^2\log n)$ time in total.

**Vertex-count variant.** Give every edge on both chains score one and omit the start weight. A bent chain lies strictly to one side of the chord in its interior, and its first and last slopes strictly bracket the chord slope, a weighted average. Thus whenever either chain bends, the endpoint turns are strict too. The two edge counts sum to the number of vertices. Two direct edges count two points. Other input points inside or on this hull need not be selected.

## 2. Split the slope order {#split}

Run the computation separately for each chain direction. Sort all rightward edges into equal-slope classes in chain order. At a node spanning interval *C*, write $E_C$ for its edges and $D_C[s,t]$ for the best nonempty chain score using only these classes. A leaf holds one class and allows just direct edges, since turns are strict.

**Balance by edges.** Choose the class containing the median edge. Recursively process the classes strictly before and strictly after it. Merge the first interval with the median leaf, then merge the result with the last interval, skipping empty intervals. Neither recursive interval contains more than half the edges. Thus every internal descendant two levels down has at most half the original edge count, even if a single slope class contains most of the edges.

**Which entries exist?** Precisely the pairs in $E_C$. The direct edge suffices in one direction. For the other, let a chain have edge slopes $m_i$ and positive horizontal increments $\Delta_i$. Its chord has slope

$$
\frac{y_t-y_s}{x_t-x_s}=\frac{\sum_i\Delta_i m_i}{\sum_i\Delta_i}.
$$

This lies between the extreme slopes, so the chord belongs to the same interval. In particular every output pair of a join already has a slot in one child.

Let *I,J* be consecutive children in chain order. Copy their entries into the parent to cover chains staying in one child. For each triple with $sa\in E_I,\ at\in E_J$, offer the parent entry for *st* the value

$$
D_I[s,a]+D_J[a,t].
$$

Keep the largest offer or copied value. Every chain using both children crosses the split exactly once. Every such concatenation is legal because all slopes of the first child precede all slopes of the second. This proves the recurrence. The two root tables give *L* and *H*.

## 3. Group compatible pairs by two orders

At a split let $m=|E_I|+|E_J|$. The next construction uses $\widetilde O(m)$ time, where the tilde suppresses factors polynomial in $\log n$.

For either child *C*, let $\ell,u$ be its numerical minimum and maximum slopes, even when processing decreasing slopes. Sort just the incident points by each of

$$
y-\ell x,\qquad ux-y,
$$

breaking ties by increasing *x*. An edge *st* belongs to the child exactly when *s* precedes *t* in both orders. Indeed, the keys sum to $(u-\ell)x$, so simultaneous precedence implies rightward order when the bounds differ. For equal bounds the keys are opposites and both must tie, leaving the horizontal tie-break. For a rightward pair the two comparisons say exactly that its slope is between the bounds inclusively. Thus the orders can be implemented by comparing slopes with the boundaries, without computing sheared coordinates.

In each order place the ranks at the leaves of a complete binary tree, padding at the end. Label each edge by the pair of lowest common ancestors of its endpoints, one per tree. For a fixed label all sources lie in the two left subtrees and all targets in the two right subtrees. Every source can therefore be paired with every target, with exactly the same label. The labels partition the edges into complete bipartite graphs.

A point has only $O(\log n)$ ancestors per tree, hence participates in $O(\log^2 n)$ labels per side. Sort actual edges by label and deduplicate endpoint lists. Walking ancestor paths even separately per edge costs only logarithmic overhead. No empty graph is built.

## 4. Count three kinds of pairs {#count}

Write the two partitions as $X_i\times U_i$ and $V_j\times Z_j$. For each nonempty intersection build one block

$$
X_i\times Y_{ij}\times Z_j,\qquad Y_{ij}=U_i\cap V_j.
$$

At a middle point *a*, pair its incoming and outgoing label lists and emit a record *(i,j,a)* for each pair. There are $O(\log^4 n)$ records per incident point. Sort by label pair to form the intersections. Each legal triple occurs exactly once because its two edges have unique labels. Within a block all triples are legal.

For example, a block of sizes *3, 2, 3* has eighteen triples but only nine output pairs. Other blocks may improve those same outputs. To bound that repetition, write *x,y,z* for the three sizes in each block. Then at this split

$$
\sum_{\text{blocks}}(xy+yz+xz)=\widetilde O(m).
$$

- **First inputs, xy.** An edge *sa* fixes *i*. Its middle point belongs to only $O(\log^2 n)$ source lists of the second child, bounding the choices for *j*.
- **Second inputs, yz.** An edge *at* fixes *j*, and the same bound applies to the first child's target lists containing *a*.
- **Outputs, xz.** The chord argument puts each *st* in the parent's *m* edges. The source *s* allows only $O(\log^2 n)$ first labels, and the target *t* as many second labels. Each label pair contributes one block, regardless of how many middle points it contains.

This proves the sum bound. It pays for copying lists, extracting submatrices and looking up outputs in balanced dictionaries, even when many blocks reuse a list.

**Count large blocks more tightly.** Fix a power of two *b*. Consider only blocks with shortest side $h=\min(x,y,z)$ in $[b,2b)$. Write $L_b=\log_2(2n/b)$. Each label used by such a block has at least *b* sources and *b* targets. In each rank tree the corresponding ancestor must therefore have at least *b* leaves in each child. Only $O(L_b)$ ancestors on a rank path are that large.

In the three counts above each endpoint now has only $O(L_b^2)$ possible labels. The sum at this split is $O(mL_b^4)$. A split contributing even one such block has $m\ge b^2$, since the block already contains at least that many input edges. By edge balance, only the first $O(L_b)$ depths can contribute. At each depth the edge sets are disjoint. Hence, across both slope trees,

$$
\sum_{b\le h<2b}(xy+yz+xz)=O(n^2 L_b^5).
$$

## 5. Pay for square products {#products}

For a block $X\times Y\times Z$ we need the entries of $D_I[X,Y]\star D_J[Y,Z]$, maximized into the parent. Let $h=\min(x,y,z)$. Fix a rational $0<\epsilon<p-2$.

**Short side at most $n^\epsilon$.** Enumerate the triples. Since $xyz/h=\max(xy,yz,xz)$, the unrefined pair bound gives total time $\widetilde O(n^{2+\epsilon})$, which is $O(n^p)$.

**Longer short side.** Look up the two input arrays and the output slots once per block. Split each axis into groups of at most *h* elements. Pad each triple of groups to a square product of side *h* and maximize over middle groups. The shortest axis uses one group, and each of the other two uses at most twice its length divided by *h*. There are at most $4xyz/h^3$ products. Initialization and output scans take $O(h^2)$ per product. For $b\le h<2b$ the product cost per block is

$$
O\left(\frac{xyz}{h^3}h^p\right)
=O\left(\frac{xyz}{h}h^{p-2}\right)
=O\left((xy+yz+xz)b^{p-2}\right).
$$

**Finite padding.** Put $M=1+n+\sum_q|w(q)|$. A chain's half-open horizontal ranges are disjoint, so every legal chain score has magnitude below *M*, also for unit edge scores. Use *−5M* for padding. Any sum involving it falls below *−M* and can be discarded. For integer inputs *M* is polynomial in *n*. The cutoff matters: whenever we call a product, $n<h^{1/\epsilon}$, so even padded entries are polynomial in the actual product dimension.

**Total.** Summing the scale bound over powers of two gives

$$
O\left(n^2\sum_{b=1,2,4,\ldots\le n} b^{p-2}L_b^5\right)
=O\left(n^p\sum_{j\ge0}2^{-j(p-2)}(j+2)^5\right)
=O(n^p).
$$

Here $j=\lfloor\log_2 n\rfloor-\log_2 b$. The series converges because $p>2$. Preprocessing, dictionaries, padding, output scans and the final scan of endpoint pairs take $\widetilde O(n^2)$ in total. Expected costs add by linearity. If the product bound is only $h^{p+o(1)}$, the same argument with any fixed exponent slightly above *p* gives $n^{p+o(1)}$.

**Recover the hull.** Keep completed sparse tables, totaling $O(n^2\log n)$ entries besides product workspace. From the winning pair in each root, first test whether a copied child value attains the optimum. Otherwise scan all middle points for a sum equal to the stored value. Recurse on the nonempty parts until reaching direct edges. At each depth the visited parts contain disjoint nonempty portions of the recovered chain, so at most *n − 1* scans per chain suffice. This adds $\widetilde O(n^2)$ time and requires no maximizing indices from the product routine.

## Scope and checks

The reduction transfers an assumed exponent; it gives no lower bound for a single enclosure optimum. In particular, faster product routines may use operations beyond the [max-plus circuit model](circuits.html). Exact predicates are essential to the argument about slope ties.

The two-chain decomposition comes from the cubic [planar enclosure algorithm](cite:enclosure). [Jabal Ameli and Zarrabi-Zadeh](cite:maximum-triangle) previously used min-plus to maximize the point count inside a triangle. Here the number of hull vertices is unrestricted. A targeted literature check on December 19, 2026 found no matching transfer for either objective; priority remains open.

AI assisted in developing and checking the argument and drafting this note. The public checker tested weighted splits on 410 inputs: 39,372 joins, 75,796 blocks, 445,502 crossing triples and 796 hull objectives. It checks median balance and rank-subtree sizes and uses ordinary loops for products. It does not verify asymptotic running times. Liu’s numerical verifier also passed for 15 families and 42 profiles; this checks numerical inequalities, not the full proof. Independent human review is pending.

## References

- [Planar enclosure, Theorem 3.3 and Open Problem 1](cite:enclosure) — the two-chain approach and cubic baseline.
- [@deterministic-apsp] — Theorem 1.1, version 3.
- [@threshold-product] — Appendix D, version 1.
- [@sparse-listing] — Theorem 1.1 and Appendix F, Hexagon version 1.
- Earlier product bounds: [Majdoddin, Corollary D](cite:integer-product) for polynomial integers and [Alman and Vassilevska Williams, Theorem 35](cite:triangles) for reals.
- [@maximum-triangle] — min-plus reduction for three vertices.
