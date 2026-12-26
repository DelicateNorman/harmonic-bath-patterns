# Development notes, 26 December 2026

OpenAI Codex (gpt-6.3-astra high) assisted with derivations, search, proofs, independent checks, graphics and writing. [Selected excerpts](actions.jsonl) are twenty timestamped sections of technical inputs. Multiple excerpts can refer to the same action. Environment details, unrelated tasks and complete return streams are excluded.

1. Checked the response-matrix method of Bonetto, Lebowitz and Lukkarinen, and the heat input convention of Kalantar, Agarwalla and Segal. Set the comparison for binary periodic temperatures with no reservoir self-consistency condition.
2. Explored short words, including periods through 16, across multiple spring and damping regimes. A bounded word search gives no general guarantee. Attempted a simple trigonometric envelope and found parameter regions where it failed.
3. Replaced the spectral envelope by a two-bond reference and a third-offset identity. The analytic small-coupling expansion then resolves the near-degeneracy of alternating and paired assignments.
4. For stronger coupling, retained ten bonds and used the second moment to control all further offsets. Built potentials on the graph of binary windows. Added the strip, fixed-point, interpolation and crossing checks.
5. Reviewed the thermodynamic limit, integer bounds and mixed-prefix convention independently. The captured covariance excerpt predates the finite-ring correction explained in the audit. The final scripts test both the finite mode sum and a doubled-size continuum comparison.
