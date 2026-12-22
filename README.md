# An exact value in Erdős Problem 653: g(13) = 10

Draft by **nicogarrr**, 21 December 2026. Computer-assisted proof. This result does not settle the asymptotic question. For the separately audited finite result `g(12) = 9`, see the [order-12 proof, exact witness and replay](g12/README.md).

For an n-point set P in the Euclidean plane, let R(z) be the number of distinct distances from z to other points in P, and let g(n) be the largest possible cardinality of {R(z): z in P}. The published lower bound for n=13 is 10. The new part below excludes 11 distinct values for n=13 without a grid, floating point, random starts, or a cut on the size of a radius.

## 1. Two small distance counts determine the shape

Suppose a 13-point set gives at least 11 distinct values. If the value 1 occurred, at least one of 2 and 3 would occur: there can be at most one missing value from {1,...,12}. For points with distinct counts a,b, the other eleven points belong to intersections of a circles centered at the first point with b circles centered at the second, so 11 ≤ 2ab. This excludes both (1,2) and (1,3). The only possible spectrum is therefore {2,3,...,12}.

Choose p with R(p)=2 and q with R(q)=3 and normalize p=(0,0), q=(1,0). The squared radii about p are r=(1,u) and those about q are s=(1,v,w), with 0<v<w, u>0, and none of u,v,w equal to 1. The eleven other points occupy the six cells (i,j), the intersections of the circles of squared radii r_i and s_j. A cell contains at most two points. Each intersection has x-coordinate

    X_ij = (r_i - s_j + 1)/2,
    H_ij = r_i - X_ij^2,

and the two possible y-coordinates are ±sqrt(H_ij). Consequently five cells are full pairs and the remaining cell contributes one point. If the remaining point were on the axis, reflection in the axis would preserve the whole configuration, giving at most eight distinct counts (five mirror pairs plus p, q and the point on the axis). So all six cells have H_ij>0. Write J for the singleton cell. Let z be a point with R(z)=4 and write Z for its cell. Reflect if necessary so z has positive y-coordinate. If J≠Z, both signs for the singleton relative to z must be considered.

## 2. Exact equations from a four-distance observer

Write x=X_Z, a=r_row(Z), b=s_col(Z), and m=4H_Z. If z belongs to a complete pair, its four distance-square classes contain a,b,m; otherwise they contain a,b. These anchors can coincide. Call the four distinct positive squared distances d_0 through d_3, with no numerical ordering imposed on the labels.

For a full cell K=(i,j) other than Z, the two squared distances from z are

    a + r_i - 2x X_K ± 2 sqrt(H_Z H_K).

They are distinct because H_Z,H_K>0. If the unordered pair of bin labels is {l,t}, it follows that

    d_l + d_t = 2(a + r_i - 2x X_K),             (1)
    (d_l-d_t)^2 = 16 H_Z H_K.                     (2)

If J≠Z there is also a singleton condition: for at least one label l,

    (a + r_row(J) - 2x X_J - d_l)^2 = 4 H_Z H_J. (3)

Using the squared equation here is safe as a necessary condition and admits both signs. Both resulting actual spectra are checked.

We enumerate every J,Z (six choices each), every equality pattern among the anchors, and every unordered pair of distinct labels for each full cell other than Z. Anchor names are assigned in order of first occurrence (a first, b next if new, m next if new). The names of unused labels are interchangeable. We retain at least one representative of each relabeling orbit by requiring new labels to appear in numerical order when first encountered among the pairs. If two cells in the same row use the same pair of labels, (1) gives 2x(s_j-s_j')=0, so that repetition is only allowed at x=0. If two cells in the same column do so, (1) similarly gives 2(1-x)(r_i-r_i')=0, so the repetition is only allowed at x=1. The enumeration handles x=0 and x=1 separately with those repetitions allowed. These are the only layout reductions.

## 3. Eliminating all real parameters

At a formal value x, equation (1), the anchor equations, and X_Z=x are linear in u,v,w,d_0,...,d_3 over Q(x). This is also true for the anchor m because m=4a-4x^2.

* **Generic x:** perform Gaussian elimination in Q(x). Record every nonconstant pivot numerator and the numerator of any nonzero contradiction row. Outside their roots all divisions are legitimate and the row ranks are unchanged. Every generic layout in the run was inconsistent, forced an invalid radius equality, or uniquely determined all seven variables as rational functions of x. For a determined layout, substitute the functions into (2) and, when needed, into the four options of (3). Intersect the roots of the numerators from (2) using their gcd; for (3) use the union of intersections for the four options. The final gcd is constant in every remaining case, giving no solution. A possible positive-dimensional generic layout would fail the replay check rather than being discarded.
* **Exceptional x other than 0 and 1:** factor the recorded polynomials over Q. For each irreducible factor f having relevant real roots, recompute the original linear system in Q[x]/(f), then use (2) in the remaining free variables. A forced zero height or bin, a negative rational quantity required to be positive, a constant nonzero equation, a constant univariate gcd, or a unit Gröbner basis excludes a branch. In the remaining branches the real feasibility queries include f(x)=0 if the field is not Q, all strict radius, bin and height conditions, and (3) if present. They use an exact solver for quantifier-free nonlinear real arithmetic. No `unknown`, timeout, or model cap counts as a closed branch.
* **x=0 and x=1:** use the same exact specialization, but regenerate the layouts with the row or column repetition permitted as appropriate. There is no need to assume either value arises as a recorded pivot root.

The generic pass checks 74,376 layouts: 74,078 inconsistent generic systems, 4 identities forcing invalid radius equalities, and 294 constant-gcd exclusions. The exceptional and special passes leave only one normalized radius triple, at J=(0,0), Z=(1,0), x=3/2:

    u=3,  v=(9-sqrt(33))/6,  w=(9+sqrt(33))/6.

The exact coordinates are in `coordinates.json`. For the singleton above the axis, the R vector in that file's point order is (2,3,8,11,11,11,11,5,4,11,11,11,11). Reversing the singleton's sign exchanges the counts of the two points in each complete mirror pair. In either case the spectrum is {2,3,4,5,8,11}, not {2,...,12}. This contradicts the extremal hypothesis and proves g(13)≤10.

## 4. Lower bound and reproduction

The lower bound is the n=13 example in jartox11's [certificados.json and write-up](https://github.com/jartox11/erdos-mining/tree/main/problems/653), reported in [submission KT2UVQ](https://erdosproblemaday.com/submission/kt2uvq). Its exact spectrum, independently verified here, is {3,4,5,6,7,8,9,10,11,12}. Thus g(13)=10. [Submission JCEUMC](https://erdosproblemaday.com/submission/jceumc) treats g(11); its finite search for n=13 was evidence, not an upper-bound proof. The latest comparison here does not assert priority beyond the sources checked. The full problem statement is at [Erdős Problem 653](https://www.erdosproblems.com/653).

From this directory:

```sh
python -m pip install -r requirements.txt
python verify_distances.py
python replay.py --saved-logs
python replay.py
```

The first verification script uses only Python's standard library, never reads the search logs, and computes all 78 squared distances in each coordinate list with exact integer coefficients in the basis 1, sqrt(3), sqrt(11), sqrt(33). The replay runs the exact case checker from scratch and checks that all positions and both special abscissas closed. `--saved-logs` checks the supplied run's summaries, not a new proof computation. Typical full replay takes a few minutes. The upper bound is computer-assisted and depends on the exact symbolic and real-algebraic arithmetic used in that replay; no formal proof assistant certification is claimed.
