"""Compute Merrifield-Simmons indices for the Chemical Example (m = 6, r = 1, 2)
using the Formal Argument (3 Steps) transforming Theorem 3 into Theorem 2.
"""


def fib(k: int) -> int:
    """Return the k-th Fibonacci number with F_0 = 0, F_1 = F_2 = 1."""
    if k <= 0:
        return 0
    a, b = 0, 1
    for _ in range(k):
        a, b = b, a + b
    return a


def build_M_tilde(m: int, r: int, alternating: bool) -> list[list[int]]:
    """Build M_r (uniform) or S * M_r (alternating) for m-gon arrays at distance r."""
    M = [
        [fib(r + 1) * fib(m - r - 1), fib(r) * fib(m - r - 1), fib(r + 1) * fib(m - r - 2)],
        [fib(r) * fib(m - r - 1), fib(r - 1) * fib(m - r - 1), fib(r) * fib(m - r - 2)],
        [fib(r + 1) * fib(m - r - 2), fib(r) * fib(m - r - 2), fib(r + 1) * fib(m - r - 3)],
    ]
    if alternating:
        # Swap rows 2 and 3 (indices 1 and 2) via S
        return [M[0], M[2], M[1]]
    return M


def formal_argument_3_steps(M_tilde: list[list[int]], m: int, n: int) -> tuple[int, int]:
    """Return (H_n_step3_fast, H_n_step1_toeplitz) using the Formal Argument (3 Steps)."""
    u1 = [fib(m - 1), fib(m - 1)]
    H1 = fib(m) + 2 * fib(m - 1)
    if n == 1:
        return H1, H1

    # --- Step 1: Theorem 3 Toeplitz lag coefficients d_j and RHS b_k ---
    s = [sum(M_tilde[i][j] for i in range(3)) for j in range(3)]
    c = [s[1] - s[0], s[2] - s[0]]
    g = [M_tilde[1][0], M_tilde[2][0]]
    K = [
        [M_tilde[1][1] - M_tilde[1][0], M_tilde[1][2] - M_tilde[1][0]],
        [M_tilde[2][1] - M_tilde[2][0], M_tilde[2][2] - M_tilde[2][0]],
    ]

    def mv2(A: list[list[int]], v: list[int]) -> list[int]:
        return [A[0][0] * v[0] + A[0][1] * v[1], A[1][0] * v[0] + A[1][1] * v[1]]

    def dot2(a: list[int], b: list[int]) -> int:
        return a[0] * b[0] + a[1] * b[1]

    Ku = [u1]
    Kg = [g]
    for _ in range(n):
        Ku.append(mv2(K, Ku[-1]))
        Kg.append(mv2(K, Kg[-1]))

    def d_coeff(j: int) -> int:
        if j == 0:
            return 1
        if j == 1:
            return -s[0]
        return -dot2(c, Kg[j - 2])

    b_vec = [dot2(c, Ku[0]) + s[0] * H1]
    for k in range(2, n):
        b_vec.append(dot2(c, Ku[k - 1]) + dot2(c, Kg[k - 2]) * H1)

    # Direct Toeplitz inversion (Theorem 3, Eq. 21)
    N = n - 1
    b_rev = b_vec[::-1]
    Tu = [[(d_coeff(j - i) if j > i else 0) for j in range(N)] for i in range(N)]
    H_vec = b_rev[:]
    cur = b_rev[:]
    for _ in range(1, N):
        cur = [-sum(Tu[i][j] * cur[j] for j in range(i + 1, N)) for i in range(N)]
        for i in range(N):
            H_vec[i] += cur[i]
    H_toeplitz = H_vec[0]

    # --- Step 2: Collapse D(t) via 2x2 resolvent (I - tK)^{-1} ---
    # det(I - tK) = 1 - tr(K) t + det(K) t^2
    trK = K[0][0] + K[1][1]
    detK = K[0][0] * K[1][1] - K[0][1] * K[1][0]
    # adj(I - tK) = I + t * adj_1, where adj_1 = [[-K11, K01], [K10, -K00]]
    adj1 = [[-K[1][1], K[0][1]], [K[1][0], -K[0][0]]]
    c_dot_g = dot2(c, g)
    c_dot_adj1_g = dot2(c, mv2(adj1, g))
    # Q(t) = det(I - tK)(1 - s1 t) - t^2 (c^T adj(I - tK) g) = 1 - tau1 t + tau2 t^2 - tau3 t^3
    tau1 = s[0] + trK
    tau2 = s[0] * trK + detK - c_dot_g
    tau3 = s[0] * detK + c_dot_adj1_g

    # --- Step 3: O(log n) 3x3 companion / state-space binary exponentiation ---
    # Compute H_2, H_3 from the first two steps of the recurrence
    H2 = b_vec[0]
    H3 = s[0] * H2 + b_vec[1] if n >= 3 else 0
    if n == 2:
        return H2, H_toeplitz
    if n == 3:
        return H3, H_toeplitz

    C = [
        [tau1, -tau2, tau3],
        [1, 0, 0],
        [0, 1, 0],
    ]

    def matmul3(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
        return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    def matpow3(A: list[list[int]], exp: int) -> list[list[int]]:
        res = [[1 if i == j else 0 for j in range(3)] for i in range(3)]
        base = A
        while exp > 0:
            if exp & 1:
                res = matmul3(res, base)
            base = matmul3(base, base)
            exp >>= 1
        return res

    Cn = matpow3(C, n - 3)
    H_fast = Cn[0][0] * H3 + Cn[0][1] * H2 + Cn[0][2] * H1
    return H_fast, H_toeplitz


if __name__ == "__main__":
    import argparse
    import pathlib
    import re

    parser = argparse.ArgumentParser(description="Compute Chemical Example table via 3-Step Formal Argument.")
    parser.add_argument("--markdown", action="store_true", help="Print Markdown table.")
    parser.add_argument("--latex", action="store_true", help="Print LaTeX booktabs table.")
    parser.add_argument("--update-md", type=str, metavar="FILE", help="Update table in Markdown file between markers.")
    args = parser.parse_args()

    m = 6
    M1_alt = build_M_tilde(m=6, r=1, alternating=True)
    M2_uni = build_M_tilde(m=6, r=2, alternating=False)
    ns = [3, 4, 5, 10, 20]
    names_r1 = {3: "Phenanthrene", 4: "Chrysene", 5: "Picene"}
    names_r2 = {3: "Anthracene", 4: "Tetracene", 5: "Pentacene"}

    rows = []
    for n in ns:
        h1_fast, h1_toep = formal_argument_3_steps(M1_alt, m, n)
        h2_fast, h2_toep = formal_argument_3_steps(M2_uni, m, n)
        assert h1_fast == h1_toep, f"Mismatch r=1 at n={n}"
        assert h2_fast == h2_toep, f"Mismatch r=2 at n={n}"
        rows.append((n, h1_fast, h2_fast))

    def fmt_num_md(val: int) -> str:
        return f"${val:,}$".replace(",", "{,}")

    def build_markdown() -> str:
        lines = [
            "| $n$ | Formula | $r = 1$ Phenacene ($\\sigma$) | $r = 2$ Polyacene ($\\sigma$) |",
            "|---:|:---|---:|---:|",
        ]
        for n, h1, h2 in rows:
            s1 = f"{names_r1[n]}: {fmt_num_md(h1)}" if n in names_r1 else fmt_num_md(h1)
            s2 = f"{names_r2[n]}: {fmt_num_md(h2)}" if n in names_r2 else fmt_num_md(h2)
            lines.append(f"| ${n}$ | $\\mathrm{{C}}_{{{4*n+2}}}\\mathrm{{H}}_{{{2*n+4}}}$ | {s1} | {s2} |")
        return "\n".join(lines)

    def build_latex() -> str:
        lines = [
            r"\begin{tabular}{r l r r}",
            r"\toprule",
            r"$n$ & Formula & $r = 1$ Phenacene ($\sigma$) & $r = 2$ Polyacene ($\sigma$) \\",
            r"\midrule",
        ]
        for n, h1, h2 in rows:
            s1 = f"{names_r1[n]}: {fmt_num_md(h1)}" if n in names_r1 else fmt_num_md(h1)
            s2 = f"{names_r2[n]}: {fmt_num_md(h2)}" if n in names_r2 else fmt_num_md(h2)
            lines.append(f"${n}$ & $\\mathrm{{C}}_{{{4*n+2}}}\\mathrm{{H}}_{{{2*n+4}}}$ & {s1} & {s2} \\\\")
        lines.extend([r"\bottomrule", r"\end{tabular}"])
        return "\n".join(lines)

    if args.update_md:
        path = pathlib.Path(args.update_md)
        text = path.read_text(encoding="utf-8")
        md_table = build_markdown()
        pattern = re.compile(r"(<!-- BEGIN:CHEM_TABLE -->\n).*?(\n<!-- END:CHEM_TABLE -->)", re.DOTALL)
        if not pattern.search(text):
            raise SystemExit("Markers <!-- BEGIN:CHEM_TABLE --> ... <!-- END:CHEM_TABLE --> not found.")
        path.write_text(pattern.sub(lambda m: m.group(1) + md_table + m.group(2), text), encoding="utf-8")
        print(f"Updated table in {path}")
    elif args.markdown:
        print(build_markdown())
    elif args.latex:
        print(build_latex())
    else:
        print(f"{'n':>3} | {'Formula':<10} | {'r=1 Phenacene':>22} | {'r=2 Polyacene':>22} | {'Exact Match'}")
        print("-" * 80)
        for n in [1, 2] + ns:
            h1_fast, h1_toep = formal_argument_3_steps(M1_alt, m, n)
            h2_fast, h2_toep = formal_argument_3_steps(M2_uni, m, n)
            assert h1_fast == h1_toep and h2_fast == h2_toep
            print(f"{n:>3} | C_{4*n+2}H_{2*n+4:<5} | {h1_fast:>22,} | {h2_fast:>22,} | OK")
