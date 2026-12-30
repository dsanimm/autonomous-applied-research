[← Applied research](../../README.md) · [Report index](../README.md)

# When doubling test items still fails

**Repeating selected questions can leave two error rates impossible to distinguish.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Four labeled items. Learning spaces checked 485, Generic failures 12. The 12 failures are relabelings of one learning space"></picture>

An invertible change of coordinates reduces the response Jacobian to a small matrix indexed by gaps in the list of possible knowledge states. In a four-item example, mastering x requires b or c. Duplicating just a and x leaves the careless-error rates of b and c unidentified throughout the interior.

## Limits

This is about local identification for a known state structure with positive probabilities and invertible item matrices. An augmented rule also doubles every item that no other item strictly requires. Its guarantee is generic for at least two items. A single twinned item still fails.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
