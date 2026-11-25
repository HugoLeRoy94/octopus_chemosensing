## 2. Single Receptor Characteristics

### 2.1 MWC Model

Each receptor is made of $k_\text{sub}$ sub-units among $n_\text{unit}$ possible units.
We denote $\textbf{r} = (r_0 \cdots r_{k_\text{sub}}) \in \mathbb{R}^{n_\text{unit} \times k_\text{sub}}$ the identity of a receptor characterized by the identity of each of the units that composes it. 
The response of a receptor $\textbf{r}$ to a ligand $\ell$ at concentration $c$ can be written using the MWC model for ion channel opening:
$$
p_o^r(c,\ell) = \frac{\prod_{u\in \mathcal{U}} (1+c/K_o^{(u,\ell)})}{\prod_{u\in \mathcal{U}} (1+c/K_o^{(u,\ell)}) + e^{-\epsilon_\mathcal{U}}\prod_{u\in \mathcal{U}}(1+c/K_c^{(u,\ell)})}
$$

Where the $K$'s are called the affinities.

### 2.2 Microscopic model of a receptor
To make the link between the dissociation constant, we consider the chemical reactions:
$$
\begin{aligned}
&C_o + L \rightarrow C_o L\\
&C_c + L \rightarrow C_c L,
\end{aligned}
$$
where $C_o$ and $C_c$ are respectively the channel in the open and closed state, $L$ is the ligand, and $C_oL$ and $C_cL$ are the ligand-channel dimers.
The the dissociation constants reads :
$$
\begin{aligned}
K_o &= \frac{[C_o][L]}{[C_oL]}\\
K_c &= \frac{[C_c][L]}{[C_cL]},
\end{aligned}
$$
where $[C_o]$ and $[C_c]$ are respectively the concentration of open and closed channel, whereas, $[L]$ is the concentration of ligand in solution. From a statistical mechanics point of view, we can write for any specie $\alpha$ $[\alpha] \propto p(\alpha) = 1/Z e^{-\beta E_\alpha}$. Where $Z$ is the partition function of the system. As a result, we write the dissociation constants as:
$$
K_o^{(r,\ell)} = \exp\left[ \Delta E_o^{r,\ell} \right]
$$
$$
K_c^{(r,\ell)} = \exp\left[ \Delta E_c^{r,\ell} \right],
$$
with:
$$
\begin{aligned}
\Delta E_o^{(r,\ell)} &= E(C_oL) - E(C_o) - E(L) \\
\Delta E_c^{(r,\ell)} &= E(C_cL) - E(C_c) - E(L)
\end{aligned}
$$
Notice that a good ion channel has $K_c > K_o$ (greater dissociation when closed). With that convention that means $\Delta E_c > \Delta E_o$.

Each affinity correspond to the response of a sub-unit to a ligand.
$\epsilon_\mathcal{U}$ is the energy difference between the closed and opened state of the channel when there are no ligands, it is thus independent of $\ell$.
We write it as the simple sum of the contribution of each individual unit:
$$
\epsilon_\mathcal{U} = \sum_u \epsilon_u
$$
$$
\epsilon_u = E_u(\text{closed}) - E_u(\text{open})
$$
### 2.3 Parameters Degeneracy

in [http://dx.doi.org/10.1021/acs.jpcb.6b12672] supplementary material, p.S25, they look at the hessian matrix:
$$
H_{i,j} = \frac{\partial p_o}{\partial x_i \partial x_j}
$$,
where $x = \beta (\epsilon, \Delta E_o, \Delta E_c)$. They find that the Hessian has three eigenvalues : $\{2\times 10^{-2}, 9\times  10^{-4}, 2\times 10^{-7} \}$. The last eigen value has a eigen vector $(2,1,0)$, and is sensitively smaller than the two others, highlighting a sloopy mode. in the $(2,1,0)$ the parameter $e^{-\beta \epsilon/2}K_o$ is constant. As a result, we can rewrite the opening probability assuming that:
$\left(e^{\beta \epsilon/2} + e^{\beta \epsilon/2} \frac{c}{K_o}\right)^2+\left(1+\frac{c}{K_c}\right)^2\approx\left(e^{\beta \epsilon/2}\frac{c}{K_o}\right)^2$
$$
p_o^{(r,l)}(c) = \frac{\prod_u \left(\frac{c}{\tilde{K}_o^{u,l}}\right)}{\prod_u\left(\frac{c}{\tilde{K}_o^{(u,l)}} \right) + \prod_u\left(1+\frac{c}{K_c^{(u,l)}} \right)},
$$
where $\tilde{K}_o^{(u,\ell)} = K_o^{(u,\ell)} e^{- \beta \epsilon_\mathcal{U} / k_\text{sub}}$.

### 2.4 Half-Activation Concentration ($EC_{50}$) Limit

In many sensory systems, downstream neural processing relies on highly thresholded signals (e.g., binned or binary). We focus on the limit where the activation of a heteromeric receptor is strictly governed by its $EC_{50}$, which is the ligand concentration that yields a 50% opening probability. 

Remarkably, the half-activation concentration for a heteromer is simply the geometric mean of its individual subunits' effective affinities:
$$EC_{50}^{(r,\ell)} = \left( \prod_{u=1}^{k_\text{sub}} \tilde{K}_o^{(u,\ell)} \right)^{1/k_\text{sub}}$$

As a result, a receptor's response to a ligand is fully defined by a single set of parameters: the effective open-state dissociation constants of its individual subunits. This effectively allows us to mathematically bypass modeling the closed states ($K_c$) in downstream algorithms.

### 2.5 Smooth Threshold Approximation

Once the response is governed solely by its $EC_{50}$ (section 2.4), the full MWC curve can be replaced by a sigmoid centered at $\ln EC_{50}$ in log-concentration space:

$$p(r \mid c, \ell) = \sigma\!\left(\frac{\ln c - \ln EC_{50}^{(r,\ell)}}{T}\right)$$

The argument $\ln(c / EC_{50})$ is the log-ratio of the applied concentration to the half-activation threshold. Concentrations span orders of magnitude, so this log-ratio is the natural measure of "how far the receptor is from its threshold". The three limiting cases are:

- $c = EC_{50}$: argument $= 0$, $p = 0.5$ — consistent with the definition of $EC_{50}$.
- $c \gg EC_{50}$: large positive argument, $p \to 1$.
- $c \ll EC_{50}$: large negative argument, $p \to 0$.

The temperature $T$ controls the sharpness of the transition. At $T \to 0$ the sigmoid collapses to a Heaviside step function (binary activation at exactly $EC_{50}$). At $T = 1$ the response is smooth over roughly one decade of concentration. Large $T$ spreads the transition over many decades, making the receptor sensitive to a wide range of concentrations but in an ambiguous, graded way. In practice $T$ is annealed during optimization, keeping gradients alive early in training while recovering a sharp threshold at convergence:
$$T(t)=T_\text{end}+(T_0-T_\text{end})\big(1-\min(1,\,t/(0.8\,n_\text{epochs}))\big),$$
with $t$ the epoch, $n_\text{epochs}$ the number of epochs and $T_\text{end}$ the target. $T_0$ is given, or by default set to the standard deviation of the sigmoid argument $\ln\sum_\ell c_\ell/EC_{50}^{(r,\ell)}$ over receptors and sniffs at initialisation.

### 2.6 Mixture Activation

In a natural environment a receptor is exposed to a mixture of ligands simultaneously. Assuming all ligands compete for the same binding site (competitive binding), the contribution of ligand $\ell$ at concentration $c_\ell$ is proportional to its individual occupancy ratio $c_\ell / EC_{50}^{(r,\ell)}$. The total drive to activate the receptor is therefore the sum of these ratios:

$$\text{drive}(r,\{c_\ell\}) = \sum_\ell \frac{c_\ell}{EC_{50}^{(r,\ell)}}$$

Half-activation is reached exactly when this sum equals 1, which consistently generalizes the single-ligand rule ($p = 0.5$ at $c = EC_{50}$). The full activation probability in the threshold model becomes:

$$p\!\left(r \,\middle|\, \{c_\ell\}\right) = \sigma\!\left(\frac{\ln \displaystyle\sum_\ell \frac{c_\ell}{EC_{50}^{(r,\ell)}}}{T}\right) = \sigma\!\left(\frac{\displaystyle\ln\!\sum_\ell \exp\!\left(\ln c_\ell - \ln EC_{50}^{(r,\ell)}\right)}{T}\right)$$

The second form rewrites the argument as a logsumexp over log-ratios, which is the numerically stable implementation used in practice. The logarithm is taken before the sigmoid because concentrations span orders of magnitude: what drives activation is not the absolute excess above EC50 but its log-ratio. With this convention the sigmoid is centered at drive = 1 ($\ln(\text{drive}) = 0$), consistent with the single-ligand limit.

### 2.7 Interaction energies

In term of interaction energy, we can write the dissociation constant as :
$$
\Delta E_o^{(u,\ell)} = E(u_oL) - E(u_o) - E(L)
$$
with $\epsilon_u = E_u(\text{closed}) - E_u(\text{open})$, we get
$$
\begin{aligned}
EC_{50}^{(r,\ell)} &= \exp \left[ \frac{1}{k_\text{sub}} \sum_{u=1}^{k_\text{sub}}E(u_oL) - E(u_o) - E(L) - E(u_c) + E(u_o) \right]\\
&= \exp \left[ \frac{1}{k_\text{sub}} \sum_{u=1}^{k_\text{sub}}\tilde{E}_o^{(u,\ell)} \right ]
\end{aligned}
$$
where $\tilde{E}_o^{(u,\ell)} = E(u_oL) - E(L) - E(u_c) = \Delta E_o^{(u,\ell)} - \epsilon_u$ is the effective open-state energy. The specific functional form used to parameterize $\tilde{E}_o^{(u,\ell)}$ in the latent space is described in Section 3.1; in the implementation the $k_\text{sub}$ terms of the sum are the inter-subunit pockets $p$ of the ring, each with $\tilde{E}_o^{(p,\ell)} = E_{\text{base}}^{(p)} + E_{\text{max}}(1 - e^{-\|\mathbf{v}_p - \mathbf{v}_{\text{obs},\ell}\|^2/\lambda^2})$, where $E_{\text{base}}^{(p)}$ is the value at the optimally matched ligand and $E_{\text{max}}$ is fixed.

### 2.8 Several units in one receptor vs several receptors in one cell

A cell expressing several genes can combine them at two levels, and the two levels use different rules.

**Units inside one receptor (heteromer).** By §2.7 the pocket energies are averaged before the single nonlinearity,
$$\ln EC_{50}^{(r,\ell)} = \frac{1}{k_\text{sub}}\sum_{p\in r}\tilde{E}_o^{(p,\ell)},$$
which is the geometric mean of the pocket $EC_{50}$'s. One poorly matched pocket raises the average and spoils the receptor, so this is a soft AND: the heteromer is a new receptive field, centred on the ligands that all its subunits accept.

**Ligands on one receptor.** By §2.6 the ligands enter through an additive drive, a logsumexp, which is close to a max over ligands: any sufficient ligand opens the receptor (soft OR). The additivity comes from competitive binding at a shared site.

**Receptors inside one cell (coexpression).** The receptors of a cell are separate proteins, so competitive binding does not link them, and their combination is a modelling choice. We use the abundance-weighted mean open probability
$$A_c = \sum_r w_{cr}\, p_r ,$$
where $p_r$ is the open probability of receptor type $r$ (§2.6), $w_{cr}$ is the fraction of cell $c$'s receptors that are of type $r$ ($\sum_r w_{cr}=1$), and $A_c$ is read as the firing probability of a stochastic binary cell. With one receptor type per cell it reduces to the receptor model. By default subunits assemble at random, so $w_{cr}$ is proportional to the number of ordered subunit words that give $r$ (`multinomial`), which suppresses homomers. The alternative is equal abundance of every type the cell can make (`uniform`), also used for explicit repertoires.

Alternatives:

- **Pooled drive, one threshold.** Sum the drives of all receptors (current summation at the soma) and apply one sigmoid, $A_c = \sigma\big(\frac{1}{T}\ln\sum_r\sum_\ell c_\ell/EC_{50}^{(r,\ell)}\big)$. At small $T$ this is a max over receptors and ligands, a soft OR that broadens the cell's tuning.
- **Threshold on the mean.** $A_c = \sigma\big((\sum_r w_{cr}p_r - \theta)/T_\text{cell}\big)$, with $\theta$ a firing threshold and $T_\text{cell}$ its sharpness.
- **Noisy-OR.** The cell fires if any of its $n_c$ receptors opens, independently, $A_c = 1-\prod_r (1-p_r)^{n_c w_{cr}}$. It saturates toward 1 for a large repertoire.

We use the mean because it is more stable for the optimizer than a threshold or a noisy-OR. Its cost is dilution: a cell holding many receptor types averages their contributions toward the mean.
