## 3. Generating Ligand/Unit interactions : The Environment

In previous iterations, the interaction energies between receptors and ligand families were modeled using independent parameter matrices ($\bar{\Sigma}$ and $\bar{M}$). The current implementation abstracts these interactions into a **Chemical Latent Space**, which naturally captures the cross-correlations between families and units by relying on geometric distances.

### 3.1 Chemical Latent Space, Pockets and Affinities

We assume that the receptor array is designed for sensing a large number of ligands categorized into broad chemical families. Instead of building independent microscopic interactions, ligands and binding pockets are embedded in a $D$-dimensional latent space. A smaller distance means stronger binding (lower open-state energy).

**Pockets (interface model).** A ligand binds at the pocket between two adjacent subunits of the ring, not on one subunit. Each unit $u$ has two faces, $+$ and $-$, each with a learnable position $\mathbf{v}^\pm_u\in\mathbb{R}^D$ and a learnable base energy $E^\pm_{\text{base},u}$. A receptor is a ring $(u_1,\dots,u_{k_\text{sub}})$, rotations identified and reflections distinct (the $\pm$ asymmetry breaks mirror symmetry). Pocket $p_i$ joins the $+$ face of $u_i$ and the $-$ face of $u_{i+1}$ (indices mod $k_\text{sub}$):
$$\mathbf{v}_{p_i}=\tfrac12(\mathbf{v}^+_{u_i}+\mathbf{v}^-_{u_{i+1}}),\qquad E_{\text{base}}^{(p_i)}=\tfrac12(E^+_{\text{base},u_i}+E^-_{\text{base},u_{i+1}}).$$
A homomer of gene $u$ has $k_\text{sub}$ identical pockets at $\tfrac12(\mathbf{v}^+_u+\mathbf{v}^-_u)$. Each ligand $\ell$ has a fixed base coordinate $\mathbf{v}_\ell\in\mathbb{R}^D$ (§3.2).

**Open-State Energy — Saturating Affinity Kernel.** The open-state energy of observed ligand $\ell$ at pocket $p$ (the per-subunit $\tilde{E}_o^{(u,\ell)}$ of §2.7, carried by the pocket) is

$$\boxed{E_o^{(p,\ell)} = E_{\text{base}}^{(p)} + E_{\text{max}} \left(1 - \exp\!\left(-\frac{\|\mathbf{v}_p - \mathbf{v}_{\text{obs},\ell}\|^2}{\lambda^2}\right)\right)}$$

and the EC50 of receptor $r$ is the geometric mean over its pockets (§2.4):

$$\ln EC_{50}^{(r,\ell)} = \frac{1}{k_\text{sub}} \sum_{i=1}^{k_\text{sub}} E_o^{(p_i,\ell)}.$$

| Parameter | Type | Physical meaning |
|---|---|---|
| $E_{\text{base}}^{(p)}$ | **learned**, per face, or one scalar shared by all faces (`shared_unit_energies`) | Open-state energy at the **optimal** ligand ($\mathbf{v}_\ell = \mathbf{v}_p$). Equals $\Delta E_o^{(\text{opt})} - \epsilon$ from the MWC derivation (§2.7). The EC50 at the perfectly matched ligand is $\exp[E_{\text{base}}^{(p)}]$. |
| $E_{\text{max}}$ | global, **fixed hyperparameter** (`max_energy`, never optimised) | Maximum extra energy cost for a fully mismatched ligand. As $\|\mathbf{v}_p - \mathbf{v}_\ell\| \to \infty$, $E_o \to E_{\text{base}}^{(p)} + E_{\text{max}}$. Sets the selectivity ceiling. |
| $\lambda$ | global, **fixed hyperparameter** | Affinity length scale: the distance beyond which a ligand is fully rejected. Smaller $\lambda$ means sharper selectivity. |

**Why the saturating form?**

The previous model used a pure quadratic $E_o = E_{\text{base}} + \|\mathbf{v}_u - \mathbf{v}_\ell\|^2$, which grows without bound. A ligand that is far off in chemical space would accumulate an arbitrarily large energy — biophysically wrong, since a non-docking ligand simply contributes ~0 extra cost (the pocket never engages it). The saturating kernel has four key properties:

1. **Correct limiting behavior:** as distance $\to \infty$, the energy saturates at $E_{\text{base}} + E_{\text{max}}$ rather than diverging.
2. **Local quadratic recovery:** near the optimum ($\|\mathbf{v}_p - \mathbf{v}_\ell\| \ll \lambda$), a Taylor expansion gives $E_o \approx E_{\text{base}} + \frac{E_{\text{max}}}{\lambda^2}\|\mathbf{v}_p - \mathbf{v}_\ell\|^2$, recovering the harmonic approximation. Gradients and local geometry are therefore unchanged.
3. **Clean parameter meanings:** $E_{\text{base}}$ is unambiguously the EC50 at the optimal ligand; $E_{\text{max}}$ is unambiguously the selectivity ceiling. They enter additively and have distinct physical meanings, avoiding the sloppy-mode degeneracy identified in the JPCB 2017 MWC paper (supplementary, p. S25).
4. **$\lambda$ decouples breadth from peak depth:** $\lambda$ appears only in the exponent alongside the distance, never multiplying or adding to $E_{\text{base}}$. This is consistent with the Cleland et al. 2021 (odorsampling) convention where the analogous $\sigma$ parameter is normalized out.

**Shared-energy mode.** $E^\pm_{\text{base},u}$ are learned per face by default. `Config.shared_unit_energies` replaces them by one learnable scalar common to all faces, so only the positions stay per unit. With it, the only learned energy is the shared $E_{\text{base}}$. This is the parameterisation the closed-form analysis in `analytic/homomer_array_mi.tex` assumes, and the one used by the homomer tasks.

**Parameter initialization:**

* $\mathbf{v}^\pm_u\sim\mathcal{N}(0, I_D)$.
* $E^\pm_{\text{base},u}$ is initialized to $\overline{\ln c}=\ln 10\cdot\frac{1}{N_\text{ligands}}\sum_\ell\mu_{c,\ell}$, the expected log-concentration averaged over all ligands ($\mu_{c,\ell}$ in $\log_{10}$, §3.3), so each receptor's EC50 matches the expected concentration at the start of optimization.

*(Crucial Note: Because we operate in the threshold limit defined in Section 2, the receptor activation is strictly governed by $EC_{50}$. This means we can completely bypass the calculation of closed-state energies in the current loss functions, and evaluate the array strictly on the open-state geometry).*

### 3.2 The Fixed World vs. Dynamic Mixtures

Instead of generating completely random new chemicals at every step, the environment operates on a two-tier paradigm: a fixed "world" of specific ligands initialized once, and dynamic, noisy "sniffs" (mixtures) of those ligands sampled during optimization.

#### 3.2.1 Fixed Initialization (The Ligand Pool)
During the environment setup, $N_{\text{ligands}}$ specific ligands are instantiated. For each ligand $\ell$, the following parameters are drawn once and permanently fixed:
* **Family Assignment:** The ligand is assigned to a broad family $f$, uniformly at random by default, or with probabilities `Config.family_weights` (one entry per family) when set.
* **Family centres ($v_f$):** uniform in a $D$-ball whose radius is set so that the mean distance between two centres is `average_family_distance`.
* **Base Coordinate ($v_\ell$):** Drawn from the family's spatial distribution: $v_\ell \sim \mathcal{N}(v_f, \sigma_{\text{shape}}^2 I_D)$ (default `gaussian`). Alternatives: uniform in the ball of radius $\sigma_{\text{shape}}$ (`uniform`), or uniform direction with radius uniform in $[0,\sigma_{\text{shape}}]$ (`shell`).
* **Concentration Parameters:** A mean and standard deviation $(\mu_{c,\ell},\sigma_{c,\ell})$ of $\log_{10}c_\ell$, per ligand or shared. With `block_shared_conc_mean`, $\mu_{c,\ell}$ is replaced by its average over the ligands of the same presence block.
* **Source Assignment:** Each ligand belongs to one fixed presence block, assigned independently of its chemical family. Presence is sampled hierarchically as described below, rather than by independent per-ligand Bernoulli draws.

#### 3.2.2 Dynamic Sampling (Batch Optimization)
Every time a batch of sensory events is sampled, the environment dynamically generates a unique *mixture* of these existing ligands:

1. **The Mixture Mask:** Draw a positive source count from a zero-truncated Poisson law, additionally truncated at the number of source blocks. Select that many blocks uniformly without replacement. Within each selected block, draw a positive ligand count from the similarly truncated law and choose those ligands uniformly without replacement. The resulting multi-hot mask $M$ is never empty. The rate parameters are `mu_sources` and `mu_ligands_per_source`; after truncation they are not the mean counts. The truncated law is $P(n)=\frac{\mu^n/n!}{\sum_{j=1}^{n_\text{max}}\mu^j/j!}$ for $n=1,\dots,n_\text{max}$, with $(\mu,n_\text{max})$ the rate and the number of blocks (sources) or of ligands in the block.
2. **Concentrations:** A specific concentration $c_\ell$ is sampled for every ligand from its assigned distribution. It is then multiplied by $M_\ell$ so absent ligands have a concentration of $0$.
3. **Observation Noise:** While the ligands have fixed base coordinates, they don't dock in the exact mathematical orientation every time. To simulate docking variance or thermal fluctuations, a small Gaussian noise is added to the base coordinate to create the final observed coordinate:
   $$v_{\text{obs},\ell} \sim \mathcal{N}(v_\ell, \sigma_{\text{noise}}^2 I_D),$$
   drawn fresh per sniff and ligand, and shared by all pockets.
   *(Note: $\sigma_{\text{noise}} \ll \sigma_{\text{shape}}$)*

The instantaneous interaction energies $E_o^{(p,\ell)}$ are then computed using these noisy observed coordinates for all ligands currently present in the mixture.

The implementation stores selected ligands in a padded sparse table. Its width
`s_upper` is a high-water mark, not a limit on the sampled mixture: it starts at 1 and
whenever a sniff exceeds it the table widens and keeps the larger width, so it converges
to the tightest width that never discards a selected ligand. Presence labels and concentrations used by receptor physics therefore describe
the same mixture, including rare large draws.

### 3.3 Concentration Models

Concentration spans orders of magnitude, so it is log-normal:
$$\log_{10}(c_\ell) \sim \mathcal{N}(\mu_{c,\ell}, \sigma_{c,\ell}^2),$$
drawn independently per sniff and ligand. Energies are in natural-log units, so they compare to $\ln c_\ell = \ln 10\cdot\log_{10}c_\ell$.
