# Audit of the heat-current calculation

## Physical model and limits

The sum is taken over hot baths only and divided by the number of all sites. Summing over hot and cold baths together gives zero in the steady state. With unit mass and Boltzmann constant, the input from a hot Langevin bath is γ(T_H−⟨v²⟩). The analytic comparison allows any hot fraction. The heat input observable is defined for repetitions of a fixed finite word before any comparison of periods.

The nonnegative real-space kernel follows by exciting only one noise source on a ring, then taking a Riemann sum limit. Sending the ring size to infinity while keeping the word fixed leaves only finitely many temperature modes. This avoids a uniform-in-period approximation of a finite ring by a continuous integral. All comparisons of different words refer to the infinite repetition limits.

In a diagnostic with second-neighbor stiffness 2 and the word ++−+−−, a ring of 72 sites differed from the continuum power by about 2.14 × 10^(−9). Directly comparing the finite covariance calculation with the modes of the same ring, then comparing the doubled ring to the continuum approximation, brings all 30 tests in each comparison within 10^(−12). These floating-point checks have no role in certification.

## Analytic checks

For weak springs, expanding the exact rational function in a symbolic scale confirms both mixed coefficients in Section 4. Initially the quadratic terms alone leave many ties at the crossover. The third- and fourth-neighbor response terms resolve that ambiguity. The tail starting at five requires cubic angular factors on both sides. Uniform complex neighborhoods are needed to differentiate the resulting estimate in the stiffness ratio.

The direct parity tests cover every cyclic bond sequence through length 12. This includes some that require doubling the period to realize a cyclic temperature word. The graph proof weights the two mixed prefixes by the same score B since their frequencies agree. Their reference mismatches can differ locally. Offsets n greater than the memory are accounted for by a moment bound multiplied by a local violation indicator. Dropping them without the penalty would change the optimization problem.

## Integer and interval checks

The response table, normalizations and allowances are derived in Sections 6–8. Angles are in radians. The fixed-point scale is 262144, with signed 64-bit matrix arithmetic for the contractions. For example, the largest possible absolute numerator 52 Q³ is less than 2^60. The remainders cover rounding down for negative intermediate results as well. Potentials are small exact integers.

The checker considers closed parameter cells, including their shared endpoints. It bounds the linear part of the local inequality from above at the two endpoints with the interpolation allowance. Candidate losses use the positive part of a lower bound on the score difference, which can vanish at a switch. The proof uses only the supplied potential differences, so termination or performance of the search procedure is immaterial. Individual edge terms may be positive.

The independent higher-order ball calculation checks the signs and derivative on the unresolved central cells. A separate numerical integral at the printed location checks for a transcription error. Only the first method is used to bound the root.

The analytic and computer-assisted results are proposed for review. No assertion is made about absence of longer optimal words at arbitrary damping, pinning and stiffness.
