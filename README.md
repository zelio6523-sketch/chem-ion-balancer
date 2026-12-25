# ChemIon Balancer 2.0

A lightweight, zero-dependency Python desktop and CLI tool that balances chemical and ionic equations using **exact rational linear algebra (`fractions.Fraction`)**, built for high-school and introductory chemistry students.

## Why I Built This

When studying ionic redox reactions in high-school chemistry (such as `Fe²⁺ + MnO₄⁻ + H⁺ → Fe³⁺ + Mn²⁺ + H₂O`), it is easy to balance the atoms by hand and accidentally forget that **total electrical charge must also balance**. Many beginner equation balancers ignore charges or rely on floating-point libraries that introduce rounding artifacts.

ChemIon Balancer 2.0 puts **both atom conservation and charge conservation into a single homogeneous linear system**, solves it exactly with Python's built-in `fractions.Fraction` Gauss-Jordan elimination (RREF), and adds two safety checks so students immediately see *why* a broken equation fails.

## How the Math Works

1. **Formula Parsing**: Normalizes Unicode subscripts/superscripts (`Fe²⁺`, `MnO₄⁻`), reaction arrows (`→`, `->`, `⇌`), nested brackets (`Ca₁₀(PO₄)₆(OH)₂`, `K₄[Fe(CN)₆]`), and hydrates (`CuSO₄·5H₂O`) into element counts and integer charges.
2. **Exact Rational Matrix (`solve_rref`)**:
   - Each column represents one chemical species (reactants positive, products negative).
   - Top rows enforce **atom conservation** for every element (sorted deterministically).
   - The bottom row enforces **charge conservation** across all ions.
   - Full Gauss-Jordan elimination (`RREF`) using exact `Fraction` arithmetic finds the nullspace without floating-point error.
   - If the nullspace dimension is `1`, the unique positive solution is scaled by the LCM of denominators and reduced by the GCD to simplest whole-number coefficients.
   - If the nullspace dimension is `>= 2` (underdetermined, e.g. two combined independent reactions), the tool refuses to pick an arbitrary ratio and explains why.
3. **Post-Solve Verification**:
   - **Independent Conservation Ledger**: Re-sums every element and total charge on both sides after solving (`0` false balances).
   - **Lightweight Valence Sanity Check**: Flags common student typos such as missing ionic charges (`SO₄` instead of `SO₄²⁻`, `MnO₄` instead of `MnO₄⁻`) and impossible bare monoatomic ions (`Fe⁶⁺`, `Na²⁺`, `Mn⁷⁺`).

## Quick Start

Requires **Python 3.10+** (standard library only — zero `pip install` needed).

```bash
# Launch Desktop GUI (tkinter)
python app.py

# Launch Interactive CLI
python balancer.py

# Run Automated Test Suite
python -m unittest discover -s tests -v
```

## Example Inputs

| Type | Input | Output / Behavior |
|---|---|---|
| Ionic Redox | `Fe²⁺ + MnO₄⁻ + H⁺ → Fe³⁺ + Mn²⁺ + H₂O` | `5Fe²⁺ + MnO₄⁻ + 8H⁺ = 5Fe³⁺ + Mn²⁺ + 4H₂O` |
| Dichromate Redox | `Cr2O7^2- + Fe^2+ + H^+ = Cr^3+ + Fe^3+ + H2O` | `Cr₂O₇²⁻ + 6Fe²⁺ + 14H⁺ = 2Cr³⁺ + 6Fe³⁺ + 7H₂O` |
| Complex Salt | `K4[Fe(CN)6] + KMnO4 + H2SO4 = KHSO4 + Fe2(SO4)3 + MnSO4 + HNO3 + CO2 + H2O` | Balanced (`[10, 122, 299, 162, 5, 122, 60, 60, 188]`) |
| Hydrate | `CuSO4·5H2O = CuSO4 + H2O` | `CuSO₄·5H₂O = CuSO₄ + 5H₂O` |
| Missing Charge (Caught) | `SO4 + H2O = H2SO4` | Rejected (`invalid_valence`: suggests `SO4^2-`) |
| Invalid Bare Ion (Caught) | `Fe^6+ + H2O = Fe^3+ + O2 + H^+` | Rejected (`invalid_valence`: `Fe` does not form standalone `+6` ion) |
| Underdetermined (Caught) | `H2O2 + MnO4^- + H^+ = Mn^2+ + O2 + H2O` | Rejected (`underdetermined`: 2 degrees of freedom) |

## Known Limitations & Scope

This project intentionally stays focused on **high-school and introductory chemistry** rather than building a full research chemistry database:

1. **Arithmetic Valence Check, Not a Compound-Existence Database**: The valence gate checks common oxidation-state arithmetic, standalone ion charges, and common uncharged radicals. It does **not** verify whether an arbitrary or exotic formula actually exists in nature (e.g., unusual binary/adduct combinations like `FeO₃`, `Fe₃O₇`, `FeO₃·SO₃`, non-standard allotropes like `H₃`, or oversaturated organic strings like `C₂H₈`).
2. **Advanced Coordination & Peroxo-Acid Chemistry Out of Scope**: Exotic peroxo-anions such as peroxodisulfate (`S₂O₈²⁻`), multi-iron coordination polymers (Prussian blue family), and superheavy elements (`Z >= 104`, `Rf–Og`) are outside the built-in oxidation-state table.
3. **No Redox Electron-Flow Decomposition**: The app focuses on stoichiometric balancing, atom/charge conservation proof, and basic valence error detection rather than multi-site oxidation-state electron-transfer tracking.
4. **No Thermodynamic Feasibility Check**: A balanced equation guarantees mathematical conservation of atoms and charge, not that the reaction proceeds spontaneously without heat, light, or a catalyst.
5. **Input Format**: Enter bare chemical formulas without leading stoichiometric coefficients (`H2 + O2 = H2O`, not `2H2 + O2 = 2H2O`). Safety caps limit input length (`2000` chars), species per side (`32`), subscript digits (`4`), and simultaneous variable-valence elements (`5`).

## Project Layout

```text
chem-ion-balancer/
├── balancer.py            # Parser, exact Fraction RREF solver, conservation & valence gates
├── chem_data.py           # Pure reference tables (118 elements, common oxidation states, radicals)
├── app.py                 # Zero-dependency Tkinter desktop GUI with two diagnostic ledgers
├── tests/
│   └── test_balancer.py   # Automated unit, regression, safety, and determinism tests
├── LICENSE
└── README.md
```

## AI Assistance Disclosure

The core balancing pipeline (input cleaning, ionic charge splitting, bracket parsing, homogeneous atom+charge matrix construction, and exact `Fraction` Gauss-Jordan elimination) was designed and implemented step by step as a student project. AI coding tools were used to help audit edge cases (such as hash-seed determinism, overdetermined charge rows, and malformed-input bounds), clean up the Tkinter UI layout, and expand unit tests.

## License

MIT License.
