# Exactly three short starts fail the coprime-cut test

[Original question / 原题](https://oeis.org/A402161)

**Theorem.** Let n≥2 and 1≤k<n. The consecutive integers k,…,k+n−1 can be split into a nonempty prefix and suffix with relatively prime sums, except for (n,k)=(5,4),(8,7),(20,19). In particular the only n for which 0<a(n)<n in A402161 are 5,8,20. Alper Ferudun recorded this pattern up to n=813. His notes prove eventual superpolynomial growth of the positive a(n). We give an effective cutoff and rule out all additional exceptions. [Original question](https://oeis.org/A402161) · [Author's notes](https://oeis.org/A402161/a402161.txt)

Let S=n(2k+n−1)/2 and P(q)=q(2k+q−1)/2. The required condition is gcd(S,P(q))=1. The inequality k<n gives S<3n²/2. We will use just the cuts q=4t+2 in [1,n−1]; these have P(q) odd. For every odd prime p dividing S, at most two residue classes of t modulo p must be excluded, from the factors q and 2k+q−1. If the two classes coincide, discard an arbitrary second class as well. A survivor still gives a coprime cut. There are L=⌊(n+1)/4⌋ consecutive candidates t starting with 0.

**All n≥2³⁶.** Let r be the number of odd primes dividing S. By inclusion-exclusion the number of survivors is at least

    L · ∏(1−2/p) − 3^r.

Indeed, for each subset J of the primes there are 2^|J| disjoint residue classes modulo their product by the Chinese remainder theorem, and the count in each class differs from its interval length divided by the modulus by less than one. The sum of these error bounds is 3^r. In increasing order, p_j≥2j+1. Thus the density product is at least 1/(2r+1) by telescoping. If r≤18, then n≥2³⁶>4·37·3¹⁸+3, which gives L>(2r+1)3^r.

If r≥19, put B_r=3·5·…·(2r+1). We have n>√(2B_r/3). At r=19 a direct integer comparison gives √(2B_r/3)>5(2r+1)3^r. This inequality persists by induction: the left side grows by √(2r+3), the right side by 3(2r+3)/(2r+1); the former is larger for every r≥19. Again L>(2r+1)3^r. In all cases at least one candidate survives.

**The interval 2¹⁰≤n<2³⁶.** Consider a dyadic range 2^i≤n≤N=2^(i+1)−1, and use its first L₀=2^(i−2) candidates. For each of the 16 possibilities for the set D of actual prime divisors of S in {3,5,7,11}, write m=∏_(p∈D) p. We compute exact lower and upper bounds l_D(h),u_D(h) for the number of survivors of these small primes among h consecutive positions, for every possible choice of two forbidden classes at each prime.

Translate one forbidden class to 0 simultaneously at all primes by the Chinese remainder theorem. Their second forbidden classes are the reductions of a single unit d modulo m. Enumerate d and each of the m possible starting residues. A complete period has exactly ∏_(p∈D)(p−2) survivors; two periods suffice to check any partial period by prefix sums. For D empty, take m=1 and every position survives. The same upper bound u_D applies along every arithmetic progression of step coprime to m, since reindexing it gives two forbidden classes again.

Let p₁,p₂,… denote the increasing primes beginning at 13. Let h be the greatest index such that m p₁⋯p_h≤3N²/2 (h=0 is allowed). There are at most h actual prime divisors of S above 11, and their j-th member is at least p_j. Either forbidden class of that member contributes at most u_D(⌈L₀/p_j⌉) small-prime survivors, by the progression observation and monotonicity of the maximum count in an interval. A lower bound including all primes is therefore

    l_D(L₀) − 2 ∑_(j=1)^h u_D(⌈L₀/p_j⌉).

The companion program compares these integers for i=10,…,35 and every D. The minima for i=10,11,12,13 are respectively 2,12,49,93, and the minimum over all 26 ranges is 2. This finite certificate does not enumerate individual large n or assume any density heuristic.

**Small cases.** For 2≤n≤1023 the program tries every k<n and the exact prefix gcd until a successful cut is found or all are exhausted. Of 522,753 pairs, the only failures are the three in the theorem. Run `python batch2-coprime-cuts-check.py` with NumPy installed to reproduce both finite parts and the base inequalities. Independent direct addition of the prefix terms gave the same three pairs.

The finite observations and the original asymptotic growth proof are Ferudun's. This AI-assisted proof of the exact exceptional set is for independent review.


## Reproduce

- `python batch2-coprime-cuts-check.py` (NumPy)
