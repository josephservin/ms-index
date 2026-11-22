import subprocess
import sys
import unittest
from chemical_example_3steps import (
    build_M_tilde,
    fib,
    formal_argument_3_steps,
)


class TestMerrifieldSimmonsTable1(unittest.TestCase):
    def test_fibonacci(self):
        # F_0=0, F_1=1, F_2=1, F_3=2, F_4=3, F_5=5, F_6=8, F_7=13
        expected = [0, 1, 1, 2, 3, 5, 8, 13, 21]
        for k, v in enumerate(expected):
            self.assertEqual(fib(k), v, f"Fibonacci({k}) mismatch")

    def test_matrix_construction(self):
        # For m = 6:
        # r = 1, alternating: S * M_1
        # M_1 = [[3, 3, 2], [3, 0, 2], [2, 2, 1]]
        # S swaps rows 1 and 2 (0-indexed: row 1 <-> row 2)
        # S * M_1 = [[3, 3, 2], [2, 2, 1], [3, 0, 2]]
        M1_alt = build_M_tilde(m=6, r=1, alternating=True)
        self.assertEqual(M1_alt, [[3, 3, 2], [2, 2, 1], [3, 0, 2]])

        # r = 2, uniform: M_2
        # M_2 = [[4, 2, 2], [2, 2, 1], [2, 1, 2]]
        M2_uni = build_M_tilde(m=6, r=2, alternating=False)
        self.assertEqual(M2_uni, [[4, 2, 2], [2, 2, 1], [2, 1, 2]])

    def test_table1_exact_values_and_formal_argument_equivalence(self):
        # Exact values from Table 1 of the paper:
        # n: (r=1 phenacene, r=2 polyacene)
        expected_table = {
            1: (18, 18),
            2: (114, 114),
            3: (717, 726),
            4: (4509, 4626),
            5: (28353, 29478),
            10: (278715177, 309722274),
            20: (26932738811315424, 34191790744806546),
        }
        M1_alt = build_M_tilde(m=6, r=1, alternating=True)
        M2_uni = build_M_tilde(m=6, r=2, alternating=False)

        for n, (exp_r1, exp_r2) in expected_table.items():
            h1_fast, h1_toep = formal_argument_3_steps(M1_alt, 6, n)
            h2_fast, h2_toep = formal_argument_3_steps(M2_uni, 6, n)

            # Equivalence of Step 3 (O(log n) exponentiation) and Step 1 (Toeplitz inversion)
            self.assertEqual(h1_fast, h1_toep, f"r=1: fast != Toeplitz at n={n}")
            self.assertEqual(h2_fast, h2_toep, f"r=2: fast != Toeplitz at n={n}")

            # Exact Table 1 values
            self.assertEqual(h1_fast, exp_r1, f"Mismatch r=1 at n={n}")
            self.assertEqual(h2_fast, exp_r2, f"Mismatch r=2 at n={n}")

    def test_gutman_zhang_extremal_inequality(self):
        # Gutman (1993) and Zhang (1998): sigma(Z_n) < sigma(L_n) for all n >= 3
        M1_alt = build_M_tilde(m=6, r=1, alternating=True)
        M2_uni = build_M_tilde(m=6, r=2, alternating=False)
        for n in [3, 4, 5, 6, 7, 8, 9, 10, 15, 20]:
            h1, _ = formal_argument_3_steps(M1_alt, 6, n)
            h2, _ = formal_argument_3_steps(M2_uni, 6, n)
            self.assertLess(h1, h2, f"Expected sigma(Z_{n}) < sigma(L_{n})")

    def test_cli_execution(self):
        # Verify default execution
        res_default = subprocess.run([sys.executable, "chemical_example_3steps.py"], capture_output=True, text=True, check=True)
        self.assertIn("26,932,738,811,315,424", res_default.stdout)
        self.assertIn("34,191,790,744,806,546", res_default.stdout)

        # Verify markdown execution
        res_md = subprocess.run([sys.executable, "chemical_example_3steps.py", "--markdown"], capture_output=True, text=True, check=True)
        self.assertIn("Phenanthrene", res_md.stdout)
        self.assertIn("Anthracene", res_md.stdout)

        # Verify latex execution
        res_tex = subprocess.run([sys.executable, "chemical_example_3steps.py", "--latex"], capture_output=True, text=True, check=True)
        self.assertIn(r"\begin{tabular}", res_tex.stdout)
        self.assertIn("Chrysene", res_tex.stdout)


if __name__ == "__main__":
    unittest.main()
