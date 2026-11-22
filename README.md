# Exact Computation of Merrifield–Simmons Indices for Polygonal Chains (Table 1)

This repository provides the reference Python implementation for computing exact Merrifield–Simmons indices $\sigma(G)$ (number of independent vertex sets) for regular hexagonal chains ($m = 6$), reproducing **Table 1** of the paper:

> **"Independent sets on $n$-polygonal regular arrays"**  
> *MATCH Communications in Mathematical and in Computer Chemistry*

The implementation distinguishes between:
- **Zig-zag phenacenes** ($Z_n$, edge distance $r = 1$, alternating orientation)
- **Linear polyacenes** ($L_n$, edge distance $r = 2$, uniform orientation)

scaling up to 20-ring graphene nanoribbons ($\mathrm{C}_{82}\mathrm{H}_{44}$).

---

## Background & Significance

The Merrifield–Simmons index $\sigma(G)$ counts the total number of independent vertex subsets in a graph $G$. In chemical graph theory, $\sigma(G)$ correlates with thermodynamic stability, boiling points, and $\pi$-electron energy.

Because independent-set counting is **#P-complete** on general graphs, naive enumeration requires checking $2^{|V|}$ subsets:
- For $n = 5$ rings ($\mathrm{C}_{22}\mathrm{H}_{14}$): $|V| = 22 \implies 2^{22} \approx 4.2 \times 10^6$ subsets.
- For $n = 20$ rings ($\mathrm{C}_{82}\mathrm{H}_{44}$): $|V| = 82 \implies 2^{82} \approx 4.8 \times 10^{24}$ subsets (completely intractable by brute force).

Our mathematical framework bypasses combinatorial enumeration by providing exact closed forms and recurrences via the **Formal Argument (3 Steps)**:

1. **Step 1 (Toeplitz Formulation & Inversion):** Represents the boundary-edge recurrence as an $(n - 1) \times (n - 1)$ upper-triangular Toeplitz system $T_r \mathbf{H} = \mathbf{b}$ and solves it via nilpotent matrix inversion.
2. **Step 2 ($2 \times 2$ Resolvent & Generating Function):** Evaluates the generating function $H(t) = B(t)/D(t)$ by summing the lag series $D(t) = 1 - s_1 t - t^2 \mathbf{c}^T (I - tK)^{-1}\mathbf{g}$. Applying the Schur-complement identity collapses the denominator to $Q(t) = \det(I - t\widetilde{M}_r)$ of degree $\le 3$.
3. **Step 3 ($O(\log n)$ Companion Matrix Exponentiation):** Evaluates $H_n$ via binary exponentiation of the $3 \times 3$ companion matrix in $O(\log n)$ arithmetic operations.

The script verifies that Step 1 and Step 3 produce identical integer values across all $n$.

---

## Table 1 Results

| $n$ | Chemical Formula | $r = 1$ Phenacene ($Z_n$) | $r = 2$ Polyacene ($L_n$) | Verified $\sigma(Z_n) < \sigma(L_n)$ |
|---:|:---|---:|---:|:---:|
| $1$ | $\mathrm{C}_6\mathrm{H}_6$ | $18$ | $18$ | Base case |
| $2$ | $\mathrm{C}_{10}\mathrm{H}_8$ | $114$ | $114$ | Base case |
| $3$ | $\mathrm{C}_{14}\mathrm{H}_{10}$ | Phenanthrene: $717$ | Anthracene: $726$ | $\checkmark$ |
| $4$ | $\mathrm{C}_{18}\mathrm{H}_{12}$ | Chrysene: $4{,}509$ | Tetracene: $4{,}626$ | $\checkmark$ |
| $5$ | $\mathrm{C}_{22}\mathrm{H}_{14}$ | Picene: $28{,}353$ | Pentacene: $29{,}478$ | $\checkmark$ |
| $10$ | $\mathrm{C}_{42}\mathrm{H}_{24}$ | $278{,}715{,}177$ | $309{,}722{,}274$ | $\checkmark$ |
| $20$ | $\mathrm{C}_{82}\mathrm{H}_{44}$ | $26{,}932{,}738{,}811{,}315{,}424$ | $34{,}191{,}790{,}744{,}806{,}546$ | $\checkmark$ |

These results corroborate the classical extremal theorems of Gutman (1993) and Zhang (1998), establishing that zig-zag chains minimize while linear chains maximize $\sigma$ among all unbranched catacondensed hexagonal systems of length $n \ge 3$.

---

## Requirements

- Python 3.8 or higher.
- Standard library only (**no external third-party dependencies required**).

---

## Usage

### 1. Default Plain Text Table
```bash
python3 chemical_example_3steps.py
```

### 2. Output Markdown Table
```bash
python3 chemical_example_3steps.py --markdown
```

### 3. Output LaTeX Booktabs Table
```bash
python3 chemical_example_3steps.py --latex
```

### 4. Updating Markdown Documents
To automatically replace a marked block in a Markdown draft:
```bash
python3 chemical_example_3steps.py --update-md /path/to/paper.md
```
*(Requires markers `<!-- BEGIN:CHEM_TABLE -->` and `<!-- END:CHEM_TABLE -->` in the file)*.

---

## Running Tests

Run the test suite via Python's built-in `unittest`:
```bash
python3 -m unittest test_table1.py -v
```

The test suite validates:
- Fibonacci generation.
- Transfer matrix construction ($M_1$ and $M_2$).
- Algebraic identity between Step 1 (Toeplitz inversion) and Step 3 ($O(\log n)$ matrix exponentiation).
- Exact match with all published values in Table 1 up to $n = 20$.
- Monotonicity and Gutman–Zhang extremal inequality $\sigma(Z_n) < \sigma(L_n)$ for $n \ge 3$.
- CLI execution flags (`--markdown`, `--latex`).

---

## Citation & References

```bibtex
@article{HernandezServin2026,
  author  = {Hern{\'a}ndez-Serv{\'\i}n, J. A. and collaborators},
  title   = {Independent sets on $n$-polygonal regular arrays},
  journal = {MATCH Commun. Math. Comput. Chem.},
  year    = {2026}
}
```

- **Gutman, I.** (1993). *Independent vertex sets in phenylene-like molecules*. J. Serb. Chem. Soc., 58, 745–750.
- **Zhang, L.** (1998). *Extremal hexagonal chains with respect to the Merrifield–Simmons index*. J. Math. Chem., 24, 219–225.
- **Merrifield, R. E., & Simmons, H. E.** (1989). *Topological Methods in Chemistry*. John Wiley & Sons, New York.

---

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
