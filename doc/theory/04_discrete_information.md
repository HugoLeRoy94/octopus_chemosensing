## 4. Information Produced by an Array of Receptors

We now consider an array of $N$ receptors, and write the activity of this array as $\mathcal{A} = (a_1, \cdots , a_N)$. The goal of this section is to design an algorithm to optimize the the mutual information between the activity of the array and ligand's identity and/or concentration for a given environment:
$$
I(\mathcal{A};(c,\ell)) = H(\mathcal{A}) - H(\mathcal{A} | (c,\ell)),
$$
For a deterministic, noiseless binary mapping, $H(A | (c,\ell)) = 0$.
Only in that limit can we instead maximize
$$
H(\mathcal{A}) = -\sum_\mathcal{A} p(\mathcal{A}) \log[p(\mathcal{A})] = -\mathbb{E}\left[ \log[p(\mathcal{A})] \right].
$$

### Stochastic binary responses (implemented with `mi='kt'`)

Write $X$ for the complete sampled input and $Y\in\{0,1\}^C$ for the output
array. `activity[b,c]` is $a_c(x_b)=P(Y_c=1\mid X=x_b)$, not an observed analog
current. Assuming independent output noise **conditional on X**,

$$P(Y=y\mid X=x)=\prod_c a_c(x)^{y_c}[1-a_c(x)]^{1-y_c},$$
$$H(Y\mid X)=\mathbb E_X\sum_c h_2(a_c(X)),\qquad
I(Y;X)=H(Y)-H(Y\mid X).$$

The conditional term is analytic for each input; no repeated response draws are
needed to train. `KTMutualInformationLoss` optimizes the KT lower bound on this MI
directly (`opt_bin_resp/doc/pipeline.md`). Soft sigmoids are allowed at the endpoint. Identical response
probabilities across all inputs give zero MI, including probabilities of 0.5.
This removes the entropy-only incentive to produce noise, but does not guarantee
faster convergence or prevent saturation and vanishing gradients.

Here X includes concentration and any sampled coordinate/observation-noise
realization. If the intended target is a **clean** stimulus S before that noise,
the required channel is $P(Y\mid S)=\mathbb E_{X\mid S}P(Y\mid X)$.
Shared input noise can correlate cells conditional on S, so subtracting the sum
of binary entropies at each noisy input would give $I(Y;X)$, not $I(Y;S)$.
Likewise, MI about the full sniff is distinct from MI about ligand identity alone.

### Final evaluation by output counting

Two counting estimators, one per setting. Both count the observed output symbols
and report plug-in and Miller–Madow (MM) entropy estimates. This avoids enumerating
the alphabet and avoids KT's pairwise cost.

- **Receptors**, `codeword_entropy`: thresholds $a_c>0.5$ and estimates the entropy
  of that deterministic code. At the low final temperature almost every sniff is
  saturated, so $H(Y\mid X)\approx0$ and this is the MI.
- **Cells**, `grouped_counting`: cell outputs are genuinely stochastic. It draws the
  group counts $K_j\sim\mathrm{Bin}(n_j,p_j)$ and subtracts the analytic
  $H(\mathbf K\mid X)$ (grouping below). With all cells distinct it is the plain
  count of joint Bernoulli outputs.

Counting estimates are not certified bounds or confidence intervals. They can
be negative after subtraction because of finite-sample bias; values are retained
without clipping. The **Good-Turing missing mass** $f_1/N$, the fraction of
observations that are the only sighting of their symbol, is saved as the coverage
diagnostic: it estimates the probability mass never sampled, so it states directly
whether $N$ was large enough for the frequencies to mean anything. The distinct-code
fraction $U/N$ is also saved, but counts every distinct symbol rather than the
once-only ones, so it overstates coverage loss and has no corresponding theory.
Miller–Madow cannot repair a mostly unseen output alphabet: it corrects by the
symbols SEEN, which is itself an underestimate when most of the alphabet is missing.
Increase the evaluation budget and check stability, especially when response
noise spreads mass over many codes. KT bounds apply to the empirical input
mixture, not automatically to the population channel.

### Exact grouping of identical cells (`mi='shannon', grouped=True`)

Let group $j$ contain $n_j$ cells with the same abundance row $w_{c,:}$ (the readout
$A_{bc}=\sum_r w_{cr}p_{br}$ has no free parameters). Their probabilities $p_j(x)$ are identical for every
input, and their binary draws remain independent conditional on $X$. Grouping
is structural, not a clustering of approximately similar sampled responses.
Define $K_j$ as the number of active cells in group $j$:

$$P(K_j=k\mid x)=\binom{n_j}{k}p_j(x)^k[1-p_j(x)]^{n_j-k},$$
$$P(\mathbf K=\mathbf k\mid x)=\prod_j P(K_j=k_j\mid x).$$

Groups need not be independent after averaging over inputs. The estimator
therefore enumerates the **joint** count alphabet, of size
$S=\prod_j(n_j+1)$, and averages its probabilities over the input batch.
It computes $I(X;\mathbf K)=H(\mathbf K)-H(\mathbf K\mid X)$ analytically;
there are no sampled output bits and no Miller–Madow correction. This is exact
for the empirical input mixture, not an exact integration over the population
of environmental inputs. Like any $B$-component empirical-input MI, it cannot
exceed $\log_2 B$.

**Entropy is not invariant under grouping; MI is.** Given a count vector, all
$\prod_j\binom{n_j}{K_j}$ labeled response patterns are equally likely, independent
of $X$. With
$$D=\mathbb E_{\mathbf K}\sum_j\log_2\binom{n_j}{K_j},$$
$$H(Y)=H(\mathbf K)+D,\qquad H(Y\mid X)=H(\mathbf K\mid X)+D,$$
$$I(X;Y)=I(X;\mathbf K).$$

`GroupedCellMutualInformationLoss.compute_entropy` returns reconstructed **full
labeled-response entropy** $H(Y)$; its forward loss is $-I(X;\mathbf K)$.
`grouped_count_entropy` and `grouped_count_conditional_entropy` explicitly refer
to counts. `response_entropy_grouped` and
`conditional_entropy_response_grouped` include $D$. No existing receptor entropy
API is redefined, and `Config` rejects grouped mode (and grouped measurements) for receptor-only configs.
The same `[1e-6, 1-1e-6]` probability clamp as KT/counting is used.

Grouping itself does not require enumeration. `estimate/grouping.py::CellGrouping`
provides the shared structural partition and group probabilities for exact, KT,
and sampled-count estimators. The mixture is over inputs:
$P(K)=\mathbb E_X\prod_j\mathrm{Binomial}(K_j;n_j,p_j(X))$; groups are
independent conditional on the full input, not generally marginally independent.

For two input-conditioned binomials with the same multiplicity $n$, the binomial
theorem gives their Bhattacharyya coefficient as
$[\sqrt{pq}+\sqrt{(1-p)(1-q)}]^n$. Their KL divergence is also $n$ times the
Bernoulli KL. Thus weighted group columns give exactly the same KT MI bounds as
the full binary array. `mi='kt', grouped=True` uses this identity; its native
entropy remains the KT lower bound on **labeled** $H(Y)$.

`grouped_counting` instead draws $K_j\sim\mathrm{Binomial}(n_j,p_j(x))$ and
counts observed integer vectors. It estimates $H(K)$ by plug-in and Miller–Madow
frequencies and subtracts analytical $\mathbb E_X\sum_j H(K_j\mid X)$.
Individual binomial supports have $\sum_j(n_j+1)=C+J$ entries; the joint alphabet
is never allocated. Reconstruction adds
$D=H(Y\mid X)-H(K\mid X)$ to count entropy. Count and labeled estimates have
distinct metric names (`opt_bin_resp/doc/cells.md`). Negative MI estimates are retained; Miller–Madow
is a bias correction, not a guarantee when many outcomes remain unseen.

For two identical cells and equally likely stimuli giving $p=0$ and $p=1/2$,
the unclamped labeled probabilities are $(5/8,1/8,1/8,1/8)$ and count probabilities
are $(5/8,1/4,1/8)$. Thus $H(Y)=1.548795$, $H(\mathbf K)=1.298795$,
$H(Y\mid X)=1$, $H(\mathbf K\mid X)=0.75$, and both MI values equal
$0.548795$ bits. The discarded $D=0.25$ bits describe which equivalent cell fired.
The numerical clamp introduces a tiny endpoint difference in the implementation.

See §08.7 for cell entropy bounds and `opt_bin_resp/doc/cells.md` for configuration and measurements.

## 5. Threshold-Based Activation and Discrete Information

In many sensory systems, downstream neural processing relies on highly thresholded, binned, or even binary signals (e.g., a neuron firing an action potential or remaining silent). Optimizing a receptor array for continuous outputs (differential entropy) yields a fundamentally different geometry than optimizing for discrete, thresholded outputs (Shannon entropy).

### 5.1 Simplifying the Heteromer $EC_{50}$

Building on the adimensional activation curve from Section 2.4, we operate in the limit where the activation of a heteromeric receptor is strictly governed by its $EC_{50}$.
The half-activation concentration for a heteromer is the geometric mean of its individual pocket affinities:

$$EC_{50}^{(r,\ell)} = \left( \prod_{u=1}^{k_\text{sub}} \tilde{K}_o^{(u,\ell)} \right)^{1/k_\text{sub}}$$

By taking the natural logarithm and substituting our energy formulation $\tilde{K}_o = \exp(E_o)$, we find that the activation threshold of a heteromer in energy space is simply the arithmetic average of its pockets' open-state energies (§3.1):

$$\ln(EC_{50}^{(r,\ell)}) = \frac{1}{k_\text{sub}} \sum_{u=1}^{k_\text{sub}} E_o^{(u,\ell)}$$

This vastly simplifies the biophysics: we can completely bypass the calculation of closed-state energies ($E_c$) and evaluate the array strictly on the open-state geometry.

### 5.2 Continuous Relaxation of Discrete Activation

A true discrete sensor acts as a Heaviside step function: it fires if $\ln(c) > \ln(EC_{50})$ and remains silent otherwise. Because step functions have zero gradients, we cannot optimize them directly using backpropagation. Instead, we use a temperature-scaled Sigmoid as a continuous relaxation:

$$p_r = \sigma\left( \frac{1}{T}\ln\sum_\ell \frac{c_\ell}{EC_{50}^{(r,\ell)}} \right)$$

(§2.6), with $T$ annealed toward a small target (§2.5). As $T \to 0$, this function approaches a perfect step function. Crucially, we change our interpretation of this value: $p_r$ is no longer a "continuous physical current", but rather the **probability that the thresholded receptor fires**.

## 6. Exact Joint Entropy and Disentangling Information

For small arrays the joint entropy can be computed exactly, and the objective `mi='shannon'` maximises the exact $I=H(\mathcal A)-H(\mathcal A\mid X)$.

### 6.1 Exact State Enumeration
Because individual receptors are conditionally independent given the input $x_b$ (one sniff), the probability of the entire array expressing a specific binary state $\mathcal{A} = (s_1, \dots, s_N)$ is
$$P(\mathcal{A}) = \frac{1}{B} \sum_{b=1}^B \prod_{r=1}^N P(a_r(x_b) = s_r),$$
with $B$ the batch size. The joint entropy is $H(\mathcal{A}) = -\sum_{\mathcal{A}} P(\mathcal{A}) \log_2 P(\mathcal{A})$, and $H(\mathcal A\mid X)=\frac1B\sum_b\sum_r h_2(p_r(x_b))$ with $h_2$ the binary entropy.
*(Note: Because this requires evaluating all $2^R$ states, it scales exponentially and strictly exceeds GPU memory for arrays where $R > 15$).*

### 6.2 Disentangling Ligand vs. Concentration

For hard codewords ($T\to0$), one family, one ligand per sniff, no observation noise and a shared $E_{\text{base}}$, `estimate/exact.py` splits the information between the ligand position $l$ and the log-concentration $s=\ln c\sim\mathcal N(\mu_c,\sigma_c^2)$:
$$I(\mathcal A;l)=H(\mathcal A)-H(\mathcal A\mid l),\qquad I(\mathcal A;s)=H(\mathcal A)-H(\mathcal A\mid s).$$
At fixed $l$, sort the receptor thresholds $\theta_{(1)}\le\dots\le\theta_{(R)}$ ($\theta_r=\ln EC_{50}^{(r)}(l)$). Exactly the $k$ lowest fire when $\theta_{(k)}<s<\theta_{(k+1)}$, so
$$P(k\mid l)=\Phi\Big(\frac{\theta_{(k+1)}-\mu_c}{\sigma_c}\Big)-\Phi\Big(\frac{\theta_{(k)}-\mu_c}{\sigma_c}\Big),$$
with $\Phi$ the standard normal cumulative distribution, $\theta_{(0)}=-\infty$, $\theta_{(R+1)}=+\infty$. $H(\mathcal A)$ and $H(\mathcal A\mid s)$ integrate the codeword probability over the ligand cloud by subset simulation.
