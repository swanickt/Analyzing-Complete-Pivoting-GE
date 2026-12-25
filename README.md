# How much does pivoting matter in Gaussian elimination?

Partial pivoting searches one column for a pivot. Complete pivoting searches the whole remaining submatrix. I wanted to see when that extra search makes a difference to the computed solution.

In a run on 26 random systems, both methods gave relative errors below $10^{-11}$. On one specially constructed system, partial pivoting returned **446 zeros in a solution that should have been all ones**. Complete pivoting recovered all 500 entries exactly.

## Three ways to choose a pivot

| Method | Pivot selection |
| --- | --- |
| [No pivoting](gaussian_elimination_no_pivoting.py) | Use the diagonal entry and stop if it is zero. |
| [Partial pivoting](gaussian_elimination_partial_pivoting.py) | Search the active column for the entry with the largest absolute value. Reorder rows. |
| [Complete pivoting](gaussian_elimination_complete_pivoting.py) | Search the entire remaining submatrix. Reorder both rows and columns. |

I implemented all three methods with nested Python lists to keep the elimination and back substitution steps visible. The [combined implementation](all_gaussian_elimination_algorithms.py) includes a 3 × 3 example you can check by hand. NumPy generates the random matrices, forms the right-hand sides and measures the errors.

## A matrix that exposes the difference

[This experiment](breaking_partial_pivoting.py) uses a 500 × 500 [Wilkinson growth matrix](https://nhigham.com/2020/07/14/what-is-the-growth-factor-for-gaussian-elimination/). Here is the same pattern at size 5.

```math
A_5 = \begin{bmatrix}
 1 &  0 &  0 &  0 & 1 \\
-1 &  1 &  0 &  0 & 1 \\
-1 & -1 &  1 &  0 & 1 \\
-1 & -1 & -1 &  1 & 1 \\
-1 & -1 & -1 & -1 & 1
\end{bmatrix}
```

I set $b = Ax$ with every component of $x$ equal to one.

| Method | Relative solution error | Entries recovered exactly |
| --- | ---: | ---: |
| Partial pivoting | 0.94446 | 54 of 500 |
| Complete pivoting | 0 | 500 of 500 |

**Why does partial pivoting lose so many entries?** Before the last step, each active column has a 1 on the diagonal and −1 in every position below it. The code breaks ties in absolute value by keeping the first entry, so it never swaps rows. Each elimination step adds the pivot row to the rows below it. The entries in the last column below the pivot double at each step. The final pivot reaches $2^{499}$.

The first lost unit occurs in row 54. In exact arithmetic, the reduced equation would be

$$
x_{54} + 2^{53} x_{500} = 2^{53} + 1.
$$

In double precision, $2^{53}+1$ rounds to $2^{53}$. Once back substitution gives $x_{500}=1$, the subtraction leaves zero for $x_{54}$. The same thing happens through row 499. That accounts for the observed relative error of $\sqrt{446/500}$.

Complete pivoting chooses a 2 from the last column at the second step. The remaining rows also have a 2 in that column, so elimination subtracts the pivot row and cancels those entries. No coefficient grows beyond 2 in magnitude. For this matrix and right-hand side, the method recovers every entry exactly.

## Random systems

[The comparison script](accuracy_comparisons.py) draws one matrix for each size from 5 to 505 in steps of 20. Entries are sampled uniformly from $[-30, 30]$. I use the alternating vector $x = (1,-1,1,-1,\ldots)$ to form $b = Ax$ and give all three solvers the same system.

For a computed solution $\hat{x}$, I measure two quantities.

- **Relative solution error** $\lVert \hat{x}-x\rVert_2 / \lVert x\rVert_2$ measures how close the answer is to the reference solution.
- **Residual norm** $\lVert b-A\hat{x}\rVert_2$ measures how closely the answer satisfies the equations.

![Relative solution errors and residual norms for 26 systems. Both pivoting methods beat no pivoting on both measures in this run.](images/pivoting_results.png)

In this run, complete pivoting gave the smaller residual on all 26 systems, but partial pivoting gave the smaller relative error on eight. The two measures rank the methods differently at $n=325$, for example.

| Method | Residual norm | Relative solution error |
| --- | ---: | ---: |
| No pivoting | 6.24 × 10⁻⁹ | 3.16 × 10⁻¹² |
| Partial pivoting | 5.69 × 10⁻¹¹ | 6.27 × 10⁻¹⁴ |
| Complete pivoting | 2.39 × 10⁻¹¹ | 1.05 × 10⁻¹³ |

With one draw per size, these results illustrate individual cases. Estimating typical accuracy would require repeated trials at each size. The scripts do not measure runtime.

## Run the examples

From the repository root, with Python and NumPy installed, run any of the following commands.

```bash
python all_gaussian_elimination_algorithms.py
python breaking_partial_pivoting.py
python accuracy_comparisons.py
```

The reference run used Python 3.12.16 and NumPy 2.3.5 on Linux x86-64 with one OpenBLAS thread. The random script sets the seed to 0 once before the loop. Run the full loop to reproduce the sequence of matrices. Floating-point results may vary across platforms and numerical libraries.
