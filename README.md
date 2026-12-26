# Flux vacua in the $2^6 \times 0$ Gepner model

Supplementary data for **No-go and go for complete moduli stabilisation in SUSY vacua of Gepner models** by Katrin Becker, Mariana Graña, Miguel Morros and Qi You.

[`Two6Fluxes.wl`](Two6Fluxes.wl) contains **200,159 inequivalent quantised flux configurations** for the undressed $\sigma_0$ orientifold at the Fermat point with $\tau=i$. Each configuration gives a supersymmetric Minkowski vacuum with covering-space flux charge $N_{\mathrm{flux}}=28$. The holomorphic Hessian of the flux superpotential has rank $91$, so all $90$ complex-structure moduli and the axiodilaton are massive at quadratic order.

## Load the catalogue

Save a Mathematica notebook in the same directory as `Two6Fluxes.wl` and evaluate the following cell. The file is self-contained and returns a single Wolfram Language list.

```wolfram
allFluxes = Get[FileNameJoin[{NotebookDirectory[], "Two6Fluxes.wl"}]];
Length[allFluxes]                 (* 200159 *)

row = allFluxes[[3905]];          (* Eq. (5.5) of the paper *)
Length[row]                       (* 10 nonzero components *)
First[row]                        (* {{1, 1, 1, 1, 3, 3}, (1 + I)/32} *)
```

For a standalone kernel, use `Get["/absolute/path/to/Two6Fluxes.wl"]`.

## Data format

Each entry `allFluxes[[r]]` is a sparse list of nonzero flux components, ordered lexicographically by label. Row numbers start at 1.

```wolfram
{
  {{l1, l2, l3, l4, l5, l6}, A},
  ...
}
```

- **Label** — The six integers $\boldsymbol{\ell}=(\ell_1,\ldots,\ell_6)$ satisfy $\ell_j\in\{1,2,3\}$ and $\sum_j\ell_j=10$. The corresponding Landau–Ginzburg monomial is $\prod_j x_j^{\ell_j-1}$. The trivial level-zero factor is omitted.
- **Coefficient** — `A` is the exact complex coefficient $A_{\boldsymbol{\ell}}\in\mathbb Q(i)$, with `I` denoting the imaginary unit. Every omitted label has coefficient zero.

There are 90 possible labels. Each row contains between 10 and 28 nonzero components. To save space, the file stores repeated pairs once in a local table named `terms`. The integer lists in the source select entries from this table. `Get` expands them automatically.

## Normalisation conventions

**Use the stored coefficients directly.** In the basis of Eq. (2.19) of the paper, the flux at $\tau=i$ is

$$
G=F-iH=\sum_{\boldsymbol{\ell}} A_{\boldsymbol{\ell}}\,\chi_{\boldsymbol{\ell}},
\qquad
\int_{\Gamma_{\mathbf n}}\chi_{\boldsymbol{\ell}}
=i^{\mathbf n\cdot\boldsymbol{\ell}}\prod_{j=1}^{6}(1-i^{\ell_j}).
$$

Section 5.2 factors out a common prefactor. The file already includes this prefactor, so the conversion is

$$
A_{\boldsymbol{\ell}}=\frac{1+i}{128}\,c_{\boldsymbol{\ell}},
\qquad
c_{\boldsymbol{\ell}}=\frac{128}{1+i}\,A_{\boldsymbol{\ell}}.
$$

For example, row **3905** reproduces Eq. (5.5), including its overall phase. Its first pair gives $A_{111133}=(1+i)/32$, hence $c_{111133}=4$. To recover all ten coefficients inside the brackets of Eq. (5.5), evaluate

```wolfram
cRow = Function[{ell, a}, {ell, 128 a/(1 + I)}] @@@ row;
cRow[[All, 2]]                    (* {4, -I, -I, 2, 2, -I, -1, 1 + I, 2, -2} *)
```

### Flux charge

For the full catalogue, compute the charge from the stored coefficients using

$$
N_{\mathrm{flux}}=2^{12}\sum_{\boldsymbol{\ell}}
w_{\boldsymbol{\ell}}\,|A_{\boldsymbol{\ell}}|^2.
$$

| Label up to permutation | Number of labels | Weight |
| --- | ---: | ---: |
| `111133` | 15 | 1 |
| `111223` | 60 | 2 |
| `112222` | 15 | 4 |

The weights enter only in the charge formula. The two examples in Section 5 use only the first and third types. The full catalogue also contains the second type. For the general formula, see [Becker et al., JHEP 10 (2024) 021](https://arxiv.org/abs/2407.16758), Eq. (3.22) in the published version.

## Check a configuration

At $\tau=i$, flux quantisation requires each period of $G$ to lie in $\mathbb Z[i]$. The following code checks the charge and all $3^6=729$ periods of row 3905 using exact arithmetic. Replace `row` with any other entry to repeat the check.

```wolfram
fluxCharge[flux_List] := 2^12 Total[
  Function[{ell, a}, 2^(Count[ell, 2]/2) Abs[a]^2] @@@ flux
];

fluxPeriod[flux_List, n_List] := Total[
  Function[{ell, a}, a I^(n . ell) (Times @@ (1 - I^ell))] @@@ flux
];

fluxCharge[row]                              (* 28 *)
fluxPeriod[row, {0, 0, 0, 0, 0, 0}]          (* -I *)

periods = fluxPeriod[row, #] & /@ Tuples[Range[0, 2], 6];
AllTrue[periods, IntegerQ[Re[#]] && IntegerQ[Im[#]] &]   (* True *)
```

## Equivalence and scope

The catalogue contains one representative of each orbit found in the search under the combined action of

- permutations of the six Landau–Ginzburg variables,
- independent phase rotations $x_j\mapsto i^{m_j}x_j$ with $m_j\in\{0,1,2,3\}$, and
- the $SL(2,\mathbb Z)$ stabiliser of $\tau=i$, acting on the flux by powers of $G\mapsto iG$.

Complex conjugation is not imposed as an additional identification. The search is not claimed to be exhaustive.
