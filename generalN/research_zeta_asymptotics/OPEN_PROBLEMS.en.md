# Open problems in order of priority

**English** · [日本語](OPEN_PROBLEMS.md) · [Appendix index](../../APPENDICES.md) · [Offline HTML](report.en.html)

1. **Remainder after the third correction.** The proved result reaches $`o(n^{-(1-2\beta)})`$. Near $`\beta_*`$ the gap between $`2-6\beta`$ and $`1-2\beta`$ is only $`1-4\beta`$. Estimate the normalization product $`D_{4\beta}D_{2\beta}`$ and terms from the endpoint expansion of $`w/m^2`$ to the same accuracy to determine cancellation with the solution shift and the presence of logarithms. Numerical residuals alone cannot establish the next term.
2. **Practical finite-size bounds.** The bound $`25000n^{-(1-2\beta)}`$ gives a sufficient condition. Minimizing constants and starting sizes and finding an explicit $`N_0`$ guaranteeing local uniqueness of $`\beta_c(N)`$ remain open. Eventual monotonicity in $`N`$ requires a separate estimate of differences at adjacent sizes.
3. **Degeneracy of the third coefficient.** At $`\beta_3`$, at what order does the third nonzero term appear? Are there other zeros of $`A_3`$ on $`0.23<\beta<1/4`$? The uniqueness check here covers only $`0<\beta\le0.23`$.
4. **Uniform expansion near the pole.** [04 §5](04_critical_sign.en.md) reaches the constant term across $`1/4`$. The next tasks are an explicit rate for $`o(1)`$ in (P) and a uniform bound where the correction orders coalesce at $`\beta\to0`$.
5. **Wider exponent range.** For $`\beta\ge1/2`$ the normalization of $`A`$ also changes. Classifying all zeros to the right of the first one at fixed size and determining whether parity enters at higher orders remain open.
6. **Independent verification.** Outstanding tasks include a second implementation of residual enclosures, replacing the earlier IEEE 754 dependent part with integer arithmetic, and examining whether existing operator approximation theory directly yields all coefficients. The literature survey alone establishes no priority.

For general couplings there are [examples with prescribed signs even at the critical exponent of regular variation](../general_coupling/oscillation.en.md).
Studying corrections in that case requires further information such as the rate at which the local exponent approaches criticality.
