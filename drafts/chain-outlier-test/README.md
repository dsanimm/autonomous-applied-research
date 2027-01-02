# A smaller constant in the outlier test for reversible Markov chains

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## A smaller constant in the sqrt(eps) test for reversible Markov chains

Let X0 be drawn from the stationary law of a reversible Markov chain with real labels. Let p be the probability of an eps-outlier: at most eps(k+1) of X0..Xk have label at most that of X0. Chikina, Frieze and Pegden (2017) proved p <= sqrt(2 eps) and asked whether sqrt(2) can be improved.

**Claim.** It can, slightly. For every such chain:
- p <= 1.392 sqrt(eps) for eps <= 0.31 and every k;
- p <= 1.401 sqrt(eps) for all eps and k;
- for k >= 2, the probability that X0 has a strictly smaller label than all of X1..Xk is at most 1/sqrt(3 floor(k/2)).

The general gain is 1.6% for eps <= 0.31 and 0.9% uniformly. For a strict minimum, equation (5) of the 2017 proof already gives 1/sqrt(k+1). The new bound beats that at k=4 and from k=6 on, by a factor tending to sqrt(3/2) = 1.22. It is equal at k=2 and 5 and worse at k=3.

**What remains open.** The best constant for all eps lies between 1 and 1.401. The value 1 is forced at eps=1, and also approached with eps<1: for independent draws from a very large set of distinct labels, p is close to eps, so p/sqrt(eps) tends to 1 as eps=k/(k+1) does. For small eps, symmetric random walks force only 2/pi = 0.64. The largest p/sqrt(eps) in about 1,500 small chains was 0.97.

**Random length.** Let the length T be drawn independently of the whole path, with P(T=n) = (1-z)z^n for n >= 0 and 0 <= z < 1, and let R count the labels among X1..XT not above that of X0. Then E u^R <= sqrt((1-z)/(1-zu)) for fixed u in [0,1] (with 0^0=1), and symmetric random walks approach equality. Independence is needed: if T may depend on the path, the bound can fail. The walk does not bound the tail probabilities: a two-block chain exceeds it (k=4, at most 3 of 5 labels: 2/3 against 0.570).

**Proof.** proof.md, with a 41-number certificate and a finite check for k <= 100 in exact arithmetic. No human has refereed it.

**Closest work.** The 2017 paper (arXiv 1608.02014), equation (5). Its sequel (arXiv 1904.04052) keeps sqrt(2 eps) as best possible up to constants. I found no smaller published constant; citing papers were not listed.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Works citing the 2017 paper were checked mostly by title. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
