# Lithium ground state: second-order perturbation channel, variational integrals, and radial densities

Scripts accompanying the article *"Ground-State Energy of the Lithium Atom: Perturbation Theory and the Variational Method"* (revised version). The scripts use atomic units internally (Hartree, Bohr radius) and convert energies to eV with 1 E_h = 27.211386 eV. They treat the lithium atom (Z = 3, 1s² 2s), with the zeroth-order Hamiltonian H₀ built from bare-nucleus hydrogenic orbitals.

```bash
pip install -r requirements.txt
mkdir -p figures
```

## Scripts

| Script | Purpose | Main result |
|---|---|---|
| `Jprime_and_Kprime_iterations.py` | Original script (first version of the article). Computes J′, K′ and E⁽²⁾ for 2s → 3s…6s with `scipy.integrate.dblquad`. | −4.347 eV (n = 3–6) |
| `pt2_convergence.py` | Convergence study of the bound 2s → ns channel up to n = 100, with an n⁻³ tail estimate. Writes `pt2_convergence.dat` (columns: n, J′, K′, ΔE, E⁽²⁾ₙ, cumulative sum, in eV). Its values for n = 3–6 agree with the original script. | −4.683 eV (all bound ns) |
| `pt2_complete_s_channel.py` | Complete 2s → s channel, bound states **and continuum**. The radial s-wave hydrogenic Hamiltonian is diagonalized by finite differences in a large box; the pseudo-states form a complete set. Usage: `python pt2_complete_s_channel.py L h Ecut` (defaults: 150 0.004 300). | −6.989 eV (continuum: −2.31 eV) |
| `first_order_2s_orbital.py` | First-order perturbed valence orbital φ₂ₛ + Σ cₖ φₖ, with cₖ = (2J′ − K′)/(E₀ − Eₖ). It is computed for the 3s–6s admixture and for the complete s channel, and the script prints ⟨r⟩ for each orbital. Produces `figures/prob-density.png` (Fig. 2). Replaces `Radial_Probability_Densities.py`. | ⟨r⟩₂ₛ: 2.00 → 2.91 (3s–6s), 2.81 (complete) a₀ |
| `twoparam_integrals.py` | Symbolic derivation (sympy) of all integrals of the two-parameter variational wave function (S, T₁ₛ₂ₛ, V_N1s2s, V₁₁₁₂, J₁ₛ₂ₛ, K₁ₛ₂ₛ), followed by a check of the article's formulas and minimization of E(ζ₁, ζ₂). | ζ₁ = 2.6797, ζ₂ = 1.8683, E = −201.19 eV |
| `make_figures.py` | Energy comparison figures (Figs. 1 and 3) and the convergence figure (Fig. 4, which reads `pt2_convergence.dat`). | |

## Physics notes

- **Scope of the second-order calculation.** Only the single excitations of the valence electron into s orbitals are evaluated. Single excitations into l ≠ 0 orbitals vanish, because the ground state has L = 0. Not included are the core single excitations 1s → ns and all double excitations (1s² → nl n′l and 1s 2s → nl n′l, including p², d², …). The complete second-order coefficient of the 1/Z expansion is E⁽²⁾ = −0.408166 E_h = −11.11 eV (Z.-C. Yan, M. Tambasco, G. W. F. Drake, Phys. Rev. A 57, 1652 (1998)). The 2s → s channel computed here accounts for about 63 % of it.
- **Bound states vs. continuum.** The bound hydrogenic ns states are not a complete set. Summing over them converges (as n⁻³) to −4.68 eV, but the continuum adds another −2.31 eV.
- **Screening vs. correlation.** Because H₀ is the bare-nucleus Hamiltonian, the second-order correction contains screening and orbital relaxation as well as electron correlation. The variational energies (−198.35 eV and −201.19 eV) lie above the Hartree–Fock limit (−202.26 eV), so they contain no electron correlation.

## Reproducing the article's numbers

```bash
python pt2_convergence.py            # Table I, pt2_convergence.dat
python pt2_complete_s_channel.py     # complete channel / continuum
python pt2_complete_s_channel.py 250 0.003 600   # box-size check (slow)
python first_order_2s_orbital.py     # Fig. 2 and <r> values
python twoparam_integrals.py         # two-parameter integrals and minimum
python make_figures.py               # Figs. 1, 3, 4
```
