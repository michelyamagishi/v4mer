# What the Klein group buys a k-mer counter

The reference is Michel Eduardo Beleza Yamagishi,
[Expanding the Grammar of Biology](https://link.springer.com/chapter/10.1007/978-3-319-62689-5_3),
chapter 3 of *Mathematical Grammar of Biology* (2017). Sections 3.3–3.4
define the word partition, generating sets and the Math Table. The formulas
below explain the implementation and the additional character output.

## Representatives and fixed words

Write R for reversal and C for basewise complementation. They commute and
each squares to the identity, so the four operators form the Klein group.
For a nonempty word w, choose the smallest string in its orbit under the
alphabet order A < C < G < T.

    g = min(w, Rw, Cw, RCw)

This selects one generating word per class. C fixes no word. A word can be
fixed by R or by RC, never by both, since their product is C. The only
orbit sizes are therefore four and two. Examples include AC with four
members, AA fixed by R and AT fixed by RC.

The number of classes given in chapter 3, p. 42, follows from Burnside's
lemma. The identity fixes all 4^k strings. R fixes 4^ceil(k/2) strings.
RC fixes 4^(k/2) strings for even k and none for odd k because no middle
letter equals its own complement. Thus for every k ≥ 1,

    |Fix(R)| + |Fix(RC)| = 2^(k+1)
    number of V4 orbits = (4^k + 2^(k+1)) / 4 = 4^(k-1) + 2^(k-1).

For k = 10 this gives 262,656 possible classes among 1,048,576 strings.
The planner caps the estimated number of distinct classes at this bound.
The hash table still needs free slots and room for uneven shard sizes.
The bound says little about sparse, long words when the input is much
smaller than the possible word space.

## Two output keys without a second comparison

Since complement reverses alphabet order, it also reverses lexicographic
order for equal-length words. Minimality gives g ≤ RCg. Applying C yields
Cg ≥ Rg. Therefore the two reverse-complement representatives are exactly

    min(g, RCg) = g
    min(Rg, Cg) = Rg.

The subgroup H = {I, RC} has two cosets. With transform labels
I = 00, R = 01, C = 10, RC = 11, the XOR of the two bits is zero on H
and one on {R, C}. In canonical mode each observation goes straight into
that counter. The two channels hold exactly the two sums the output needs.
A single orbit total would lose the split.

| Orbit type | Example | Canonical rows with positive counts |
|---|---|---|
| Four members | AC | AC gets AC + GT. CA gets CA + TG. |
| R fixes g | AA | AA gets AA + TT. |
| RC fixes g | AT | AT and TA each keep their own counts. |

Tie order I, RC, C, R puts both R-fixed observations in the first coset
and leaves the other counter empty. For an RC-fixed class, ties use I and C.
This distinction prevents duplicate rows and double counting.

## Combining observations before updating the table

Addition commutes with projection onto the two canonical counts. For a
four-member orbit, let x and y be the counts from two batches, in the order
I, RC, C, R. Write P(x) = (x₁ + x₂, x₃ + x₄). Then

    P(x + y) = P(x) + P(y).

In repetitive input, a worker can therefore combine observations sharing
the same orbit key and canonical channel before it locks the shard. For
example, adjacent updates for AC and GT can become one increment of two.
An update for CA belongs to the other channel. The tie convention above
keeps the same identity valid for two-member orbits. Math Table and spectrum
use all four channels because they need the individual member counts.

## Ordering packed keys

In the rolling window, the first base decides whether a string or its
complement wins. The two normalized orientations need only one lexicographic
comparison. Packing the first base in the low bits requires comparing the
first *differing base* in sequence order. During output
the first base moves to the high bits so ordinary unsigned comparisons sort
whole words. Rg needs only reversed word order and a padding adjustment.

One leading byte encodes four letters. Grouping output records by this
byte puts every group in its final relative order. On large groups a second
byte extends the prefix to eight letters. Comparing complete keys within
each final group resolves long common prefixes and preserves the exact
ordering of a full sort. The partition uses the existing record array.

## Counts, character sums and inversion

The Math Table follows Definition 3.13 and reports counts in the column
order g, RCg, Cg, Rg. Only observed orbits are emitted. A zero is an
unobserved member and a dash is a redundant column. Divide each numeric
cell by the number of valid windows in the input to obtain frequencies.

For a four-member orbit let a, b, c, d denote these four counts in that
order. The spectrum is the unnormalized Fourier transform on V4. Its
columns are the total and three signed contrasts.

| Column | Signs on (R, C) | Formula |
|---|---|---|
| T | (+, +) | a + b + c + d |
| D_R | (−, +) | a − b + c − d |
| D_C | (+, −) | a − b − c + d |
| D_RC | (−, −) | a + b − c − d |

In particular D_RC is the difference between the two canonical pair
totals. The within-pair differences are a − b = (D_R + D_C)/2 and
c − d = (D_R − D_C)/2. The four counts can be recovered exactly by
multiplying the spectrum by the transposed sign matrix and dividing by four.

When the stabilizer S of g has two elements, use the quotient V4/S.
A character that changes sign on S cancels. With a and c the two distinct
counts, the special rows are

| Stabilizer | T | D_R | D_C | D_RC |
|---|---|---|---|---|
| {I, R} | a + c | 0 | a − c | 0 |
| {I, RC} | a + c | 0 | 0 | a − c |

The inverse uses (T ± surviving contrast)/2. Treating a dash as an ordinary
zero in the four-member formula would create false contrasts. More generally,
let x be any transform. The count of xg equals the sum of each coefficient
times its character at x, divided by the number of distinct orbit members.

The algebra organizes observations. It imposes no empirical equality of
frequencies. A signed contrast depends on the chosen representative. The
lexicographic convention fixes that choice across runs. For comparisons
independent of the generating word, absolute contrasts or squares remove
the sign ambiguity. A nonzero contrast alone is no test of statistical
significance.
