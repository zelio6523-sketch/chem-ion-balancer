# Chem Ion Balancer

A zero-dependency Python tool that balances neutral, parenthesized, and **ionic** chemical equations using **exact rational arithmetic** (`fractions.Fraction`) and **Gauss-Jordan elimination** over combined atom-conservation and charge-conservation matrices.

Built for high-school chemistry students to verify stoichiometry and ionic charge conservation cleanly—without floating-point rounding drift or heavy third-party dependencies.

## Features

- **Atom + Charge Conservation**: Solves neutral equations and complex redox ionic equations in one unified linear system.
- **Exact Rational Arithmetic**: Uses Python's standard `fractions.Fraction` + `math.lcm` / `math.gcd` for guaranteed exact integer coefficients.
- **Flexible Input**: Accepts both ASCII (`Fe^2+ + MnO4^- + H^+ -> Fe^3+ + Mn^2+ + H2O`) and Unicode (`Fe²⁺ + MnO₄⁻ + H⁺ → Fe³⁺ + Mn²⁺ + H₂O`).
- **Bracket Expansion**: Handles parenthesized polyatomic groups and multi-digit subscripts (e.g., `Ca₁₀(PO₄)₆(OH)₂`).
- **Strict Validation**: Checks all 118 IUPAC element symbols, equation delimiters, and conservation feasibility before returning results.
- **Textbook Unicode Output**: Formats balanced equations with proper subscripts and ionic superscripts.

## Quick Start

Requires **Python 3.10+** (standard library only, no `pip install` needed).

```bash
python balancer.py
```

Or import directly in Python:

```python
from balancer import balance

print(balance("Fe²⁺ + MnO₄⁻ + H⁺ = Fe³⁺ + Mn²⁺ + H₂O"))
# 5Fe²⁺ + MnO₄⁻ + 8H⁺ = 5Fe³⁺ + Mn²⁺ + 4H₂O
```

## Example Outputs

| Input | Balanced Output |
|---|---|
| `Fe²⁺ + MnO₄⁻ + H⁺ = Fe³⁺ + Mn²⁺ + H₂O` | `5Fe²⁺ + MnO₄⁻ + 8H⁺ = 5Fe³⁺ + Mn²⁺ + 4H₂O` |
| `Cr₂O₇²⁻ + Fe²⁺ + H⁺ = Cr³⁺ + Fe³⁺ + H₂O` | `Cr₂O₇²⁻ + 6Fe²⁺ + 14H⁺ = 2Cr³⁺ + 6Fe³⁺ + 7H₂O` |
| `MnO₄⁻ + C₂O₄²⁻ + H⁺ = Mn²⁺ + CO₂ + H₂O` | `2MnO₄⁻ + 5C₂O₄²⁻ + 16H⁺ = 2Mn²⁺ + 10CO₂ + 8H₂O` |
| `As₂S₃ + NO₃⁻ + H⁺ + H₂O = H₃AsO₄ + SO₄²⁻ + NO` | `3As₂S₃ + 28NO₃⁻ + 10H⁺ + 4H₂O = 6H₃AsO₄ + 9SO₄²⁻ + 28NO` |
| `P₄ + OH⁻ + H₂O = PH₃ + H₂PO₂⁻` | `P₄ + 3OH⁻ + 3H₂O = PH₃ + 3H₂PO₂⁻` |
| `Ca₁₀(PO₄)₆(OH)₂ + H₃PO₄ = Ca(H₂PO₄)₂ + H₂O` | `Ca₁₀(PO₄)₆(OH)₂ + 14H₃PO₄ = 10Ca(H₂PO₄)₂ + 2H₂O` |

## Roadmap

- [x] Stage 1–6: Input normalization, ionic charge parsing, bracket expansion, atom counting, 118-element validation, and exact Gauss-Jordan solver
- [x] Clean CLI & importable Python API with Unicode formatting
- [ ] Lightweight `tkinter` desktop GUI & automated unit test suite

## License

[MIT](LICENSE)
