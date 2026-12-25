"""Zero-dependency chemical and ionic equation balancer using exact rational Gaussian elimination.

Pipeline:
1. clean_input          -- normalize spaces, reaction arrows, and Unicode subscripts/superscripts
2. split_equation_sides -- split reactants and products without breaking ionic '+' charges
3. parse_charge_token   -- separate formula body from signed integer charge
4. parse_formula_atoms  -- parse nested ()/[] brackets and '·' hydrates into element counts
5. solve_rref           -- build atom + charge matrix and solve via exact Fraction RREF
6. verify_conservation  -- independently re-check atom and charge balance after solving
7. check_species_valence-- lightweight high-school oxidation-state sanity check
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
import math
import re
from typing import Dict, List, Optional, Set, Tuple

from chem_data import (
    ELEMENTS_118,
    HOMONUCLEAR_POLY_IONS,
    INERT_NOBLE_GASES,
    MONOATOMIC_ION_CHARGES,
    NONMETALS_FOR_H,
    PEROXIDE_PARTNERS,
    REQUIRED_CHARGED_RADICALS,
    SUB_MAP,
    SUP_MAP,
    SUPER_OXIDE_METALS,
    TO_SUB,
    TO_SUP,
    VALENCE_DICT,
)

# Safety bounds so malformed or huge inputs fail fast with clean errors
MAX_INPUT_LEN = 2000
MAX_SPECIES_PER_SIDE = 32
MAX_SUBSCRIPT_DIGITS = 4
MAX_ATOM_COUNT = 2000
MAX_CHARGE_MAGNITUDE = 20
MAX_VARIABLE_ELEMENTS = 5


class EquationError(ValueError):
    """Raised when an equation has invalid syntax, brackets, charges, or element symbols."""


@dataclass
class ParsedSpecies:
    raw: str
    body: str
    charge: int
    charge_str: str
    atoms: Dict[str, int]
    side: int  # +1 for reactant, -1 for product

    @property
    def pretty(self) -> str:
        """Render formula with Unicode subscripts and superscripts (preserving hydrate multipliers)."""
        parts = re.split(r"([·.])", self.body)
        formatted: List[str] = []
        for idx, part in enumerate(parts):
            if part in ("·", "."):
                formatted.append("·")
                continue
            if idx > 0 and parts[idx - 1] in ("·", "."):
                m = re.match(r"^(\d+)(.*)$", part)
                if m:
                    formatted.append(m.group(1) + "".join(TO_SUB.get(ch, ch) for ch in m.group(2)))
                    continue
            formatted.append("".join(TO_SUB.get(ch, ch) for ch in part))
        sub_body = "".join(formatted)
        if self.charge == 0:
            return sub_body
        sup_charge = "".join(TO_SUP.get(ch, ch) for ch in self.charge_str)
        return sub_body + sup_charge


@dataclass
class ValenceInfo:
    species: str
    pretty: str
    side: int
    coeff: int
    ok: bool
    note: str


@dataclass
class BalanceResult:
    ok: bool
    status: str  # balanced | error | conservation_failed | underdetermined | invalid_valence
    raw_input: str
    balanced_unicode: str = ""
    balanced_ascii: str = ""
    coefficients: List[int] = field(default_factory=list)
    atom_ledger: List[Tuple[str, int, int]] = field(default_factory=list)
    charge_ledger: Tuple[int, int] = (0, 0)
    valence_ledger: List[ValenceInfo] = field(default_factory=list)
    error_message: str = ""
    hint: str = ""


def _safe_int(digits: str, max_digits: int, max_value: int, label: str, token: str) -> int:
    if not digits or not digits.isdigit():
        raise EquationError(f"Invalid {label} '{digits}' in '{token}'.")
    if len(digits) > max_digits:
        raise EquationError(f"{label.capitalize()} in '{token}' exceeds {max_digits} digits.")
    val = int(digits)
    if val <= 0 or val > max_value:
        raise EquationError(f"{label.capitalize()} {val} in '{token}' is out of allowed range (1..{max_value}).")
    return val


# ---------------------------------------------------------------------------
# Stage 1-4: Input Cleaning & Chemical Formula Parsing
# ---------------------------------------------------------------------------

def clean_input(raw_text: str) -> str:
    """Normalize whitespace, invisible characters, arrows, minus signs, and Unicode scripts."""
    if not isinstance(raw_text, str):
        raise EquationError("Input must be a text string.")

    text = raw_text
    for ch in ("\u200b", "\u200c", "\u200d", "\ufeff"):
        text = text.replace(ch, "")
    for minus in ("−", "–", "—"):
        text = text.replace(minus, "-")
    for arrow in ("⟶", "→", "⇌", "<=>", "-->", "->", "=="):
        text = text.replace(arrow, "=")
    text = text.replace("•", "·").replace("*", "·")
    text = "".join(text.split())

    if not text:
        raise EquationError("Empty input. Please enter a chemical or ionic equation.")
    if len(text) > MAX_INPUT_LEN:
        raise EquationError(f"Input is too long ({len(text)} chars; maximum is {MAX_INPUT_LEN}).")

    if any(ch in SUP_MAP or ch in SUB_MAP for ch in text):
        out: List[str] = []
        in_sup = False
        for ch in text:
            if ch in SUP_MAP:
                if not in_sup:
                    out.append("^")
                    in_sup = True
                out.append(SUP_MAP[ch])
            elif ch in SUB_MAP:
                in_sup = False
                out.append(SUB_MAP[ch])
            else:
                in_sup = False
                out.append(ch)
        text = "".join(out)

    return text


def split_equation_sides(eq: str) -> Tuple[List[str], List[str]]:
    """Split normalized equation into reactant and product species without cutting ionic '+' charges."""
    if eq.count("=") != 1:
        raise EquationError("Equation must contain exactly one '=' or reaction arrow ('->' / '→').")

    left_raw, right_raw = eq.split("=", 1)
    if not left_raw or not right_raw:
        raise EquationError("Both sides of the equation must contain at least one species.")

    def split_side(side_str: str, side_name: str) -> List[str]:
        parts: List[str] = []
        buf: List[str] = []
        n = len(side_str)
        for i, ch in enumerate(side_str):
            if ch == "+":
                next_ch = side_str[i + 1] if i + 1 < n else ""
                is_charge_plus = False
                if "^" in buf:
                    caret_pos = len(buf) - 1 - buf[::-1].index("^")
                    tail = "".join(buf[caret_pos + 1:])
                    if tail == "" and (next_ch == "" or next_ch == "+" or next_ch.isdigit()):
                        is_charge_plus = True
                    elif tail.isdigit() and (next_ch == "" or next_ch == "+"):
                        is_charge_plus = True
                if is_charge_plus:
                    buf.append(ch)
                    continue
                if not buf:
                    raise EquationError(f"Unexpected '+' on the {side_name} side.")
                parts.append("".join(buf))
                buf = []
            else:
                buf.append(ch)
        if not buf:
            raise EquationError(f"Trailing '+' with missing species on the {side_name} side.")
        parts.append("".join(buf))
        if len(parts) > MAX_SPECIES_PER_SIDE:
            raise EquationError(f"Too many species on the {side_name} side (maximum {MAX_SPECIES_PER_SIDE}).")
        return parts

    return split_side(left_raw, "reactant"), split_side(right_raw, "product")


def parse_charge_token(token: str) -> Tuple[str, int, str]:
    """Split a species token into (formula_body, signed_int_charge, canonical_charge_str)."""
    caret_count = token.count("^")
    if caret_count == 0:
        return token, 0, ""
    if caret_count > 1:
        raise EquationError(f"Species '{token}' contains multiple '^' charge markers.")

    body, raw_chg = token.split("^", 1)
    if not body:
        raise EquationError(f"Missing formula before '^' in '{token}'.")
    if not raw_chg:
        raise EquationError(f"Missing charge after '^' in '{token}' (e.g., Fe^2+ or Cl^-).")
    if raw_chg.isdigit():
        raise EquationError(f"Missing '+' or '-' sign after '^{raw_chg}' in '{token}'.")

    m_suffix = re.fullmatch(r"([1-9]\d*)?([+-])", raw_chg)
    m_prefix = re.fullmatch(r"([+-])([1-9]\d*)", raw_chg)
    if m_suffix:
        mag = _safe_int(m_suffix.group(1), 2, MAX_CHARGE_MAGNITUDE, "charge", token) if m_suffix.group(1) else 1
        sign = 1 if m_suffix.group(2) == "+" else -1
    elif m_prefix:
        sign = 1 if m_prefix.group(1) == "+" else -1
        mag = _safe_int(m_prefix.group(2), 2, MAX_CHARGE_MAGNITUDE, "charge", token)
    else:
        raise EquationError(f"Invalid charge syntax '^{raw_chg}' in '{token}'. Use ^+, ^-, ^2+, ^2-.")

    charge = sign * mag
    sign_ch = "+" if sign > 0 else "-"
    canonical = sign_ch if mag == 1 else f"{mag}{sign_ch}"
    return body, charge, canonical


def _add_atom_count(target: Dict[str, int], elem: str, delta: int, token: str) -> None:
    new_val = target.get(elem, 0) + delta
    if new_val > MAX_ATOM_COUNT:
        raise EquationError(f"Atom count for '{elem}' in '{token}' exceeds limit ({MAX_ATOM_COUNT}).")
    target[elem] = new_val


def _parse_segment_atoms(segment: str, token: str) -> Dict[str, int]:
    """Stack-based parser supporting arbitrary nested () and [] brackets."""
    if not segment:
        raise EquationError(f"Empty formula segment in '{token}'.")

    stack: List[Tuple[Optional[str], Dict[str, int]]] = [(None, {})]
    pairs = {")": "(", "]": "["}
    i, n = 0, len(segment)

    while i < n:
        ch = segment[i]
        if ch in ("(", "["):
            stack.append((ch, {}))
            i += 1
        elif ch in (")", "]"):
            if len(stack) == 1 or stack[-1][0] != pairs[ch]:
                raise EquationError(f"Unmatched bracket '{ch}' in '{token}'.")
            _, group_atoms = stack.pop()
            if not group_atoms:
                raise EquationError(f"Empty brackets in '{token}'.")
            i += 1
            num_start = i
            while i < n and segment[i].isdigit():
                i += 1
            mult = _safe_int(segment[num_start:i], MAX_SUBSCRIPT_DIGITS, MAX_ATOM_COUNT, "multiplier", token) if i > num_start else 1
            for elem, cnt in group_atoms.items():
                _add_atom_count(stack[-1][1], elem, cnt * mult, token)
        elif ch.isupper():
            start = i
            i += 1
            while i < n and segment[i].islower():
                i += 1
            elem = segment[start:i]
            if elem not in ELEMENTS_118:
                raise EquationError(f"Unknown chemical element '{elem}' in '{token}'.")
            num_start = i
            while i < n and segment[i].isdigit():
                i += 1
            cnt = _safe_int(segment[num_start:i], MAX_SUBSCRIPT_DIGITS, MAX_ATOM_COUNT, "subscript", token) if i > num_start else 1
            _add_atom_count(stack[-1][1], elem, cnt, token)
        elif ch.isdigit():
            raise EquationError(f"Unexpected leading coefficient in '{token}'. Enter bare formulas (e.g., H2 instead of 2H2).")
        else:
            raise EquationError(f"Illegal character '{ch}' in '{token}'.")

    if len(stack) != 1:
        raise EquationError(f"Unclosed bracket '{stack[-1][0]}' in '{token}'.")
    if not stack[0][1]:
        raise EquationError(f"No elements found in '{token}'.")
    return stack[0][1]


def parse_formula_atoms(body: str, token: str) -> Dict[str, int]:
    """Parse a formula body (including hydrates separated by '·' or '.') into atom counts."""
    total: Dict[str, int] = {}
    for seg_idx, seg in enumerate(re.split(r"[·.]", body)):
        if not seg:
            raise EquationError(f"Empty hydrate segment in '{token}'.")
        seg_mult = 1
        if seg_idx > 0 and seg[0].isdigit():
            m = re.match(r"^(\d+)(.+)$", seg)
            if not m:
                raise EquationError(f"Invalid hydrate multiplier in '{token}'.")
            seg_mult = _safe_int(m.group(1), MAX_SUBSCRIPT_DIGITS, MAX_ATOM_COUNT, "hydrate multiplier", token)
            seg = m.group(2)
        for elem, cnt in _parse_segment_atoms(seg, token).items():
            _add_atom_count(total, elem, cnt * seg_mult, token)
    return total


def parse_equation(raw_text: str) -> List[ParsedSpecies]:
    """Parse raw equation text into validated species and verify matching elements on both sides."""
    cleaned = clean_input(raw_text)
    left_tokens, right_tokens = split_equation_sides(cleaned)

    species_list: List[ParsedSpecies] = []
    for side_val, tokens in ((1, left_tokens), (-1, right_tokens)):
        for tok in tokens:
            body, charge, charge_str = parse_charge_token(tok)
            atoms = parse_formula_atoms(body, tok)
            species_list.append(
                ParsedSpecies(raw=tok, body=body, charge=charge, charge_str=charge_str, atoms=atoms, side=side_val)
            )

    left_elems = {e for sp in species_list if sp.side == 1 for e in sp.atoms}
    right_elems = {e for sp in species_list if sp.side == -1 for e in sp.atoms}
    if left_elems != right_elems:
        missing_r = sorted(left_elems - right_elems)
        missing_l = sorted(right_elems - left_elems)
        parts = []
        if missing_r:
            parts.append(f"missing on product side: {', '.join(missing_r)}")
        if missing_l:
            parts.append(f"missing on reactant side: {', '.join(missing_l)}")
        raise EquationError("Element mismatch between sides (" + "; ".join(parts) + ").")

    return species_list


# ---------------------------------------------------------------------------
# Stage 5: Core Math — Exact Rational Gauss-Jordan RREF (Atoms + Charge)
# ---------------------------------------------------------------------------

def solve_rref(species_list: List[ParsedSpecies]) -> Tuple[str, List[int], int]:
    """Solve homogeneous linear system (one row per element + one charge-conservation row).

    Uses Python's exact fractions.Fraction and sorted element rows so results are
    exact (zero floating-point drift) and 100% deterministic across hash seeds.
    """
    elements = sorted({e for sp in species_list for e in sp.atoms})
    num_cols = len(species_list)

    # Reactants use +count / +charge; products use -count / -charge
    matrix: List[List[Fraction]] = [
        [Fraction(sp.side * sp.atoms.get(elem, 0)) for sp in species_list]
        for elem in elements
    ]
    charge_row = [Fraction(sp.side * sp.charge) for sp in species_list]
    if any(v != 0 for v in charge_row):
        matrix.append(charge_row)

    # Full Gauss-Jordan elimination to Reduced Row Echelon Form (RREF)
    num_rows = len(matrix)
    pivot_cols: List[int] = []
    pivot_row = 0

    for col in range(num_cols):
        if pivot_row >= num_rows:
            break
        found = next((r for r in range(pivot_row, num_rows) if matrix[r][col] != 0), None)
        if found is None:
            continue
        matrix[pivot_row], matrix[found] = matrix[found], matrix[pivot_row]
        piv = matrix[pivot_row][col]
        matrix[pivot_row] = [val / piv for val in matrix[pivot_row]]
        for r in range(num_rows):
            if r != pivot_row and matrix[r][col] != 0:
                factor = matrix[r][col]
                matrix[r] = [matrix[r][c] - factor * matrix[pivot_row][c] for c in range(num_cols)]
        pivot_cols.append(col)
        pivot_row += 1

    pivot_set = set(pivot_cols)
    free_cols = [c for c in range(num_cols) if c not in pivot_set]
    nullity = len(free_cols)

    if nullity == 0:
        return "no_positive_solution", [], 0
    if nullity > 1:
        return "underdetermined", [], nullity

    # Back-substitute with the single free variable set to 1
    free_c = free_cols[0]
    vec = [Fraction(0)] * num_cols
    vec[free_c] = Fraction(1)
    for r_idx, p_col in enumerate(pivot_cols):
        vec[p_col] = -matrix[r_idx][free_c]

    if all(v < 0 for v in vec):
        vec = [-v for v in vec]
    if any(v <= 0 for v in vec):
        return "no_positive_solution", [], 1

    # Clear denominators with LCM and reduce to simplest positive integers via GCD
    lcm_den = math.lcm(*(v.denominator for v in vec))
    ints = [int(v * lcm_den) for v in vec]
    g = math.gcd(*ints)
    return "unique", [x // g for x in ints], 1


# ---------------------------------------------------------------------------
# Stage 6-7: Post-Solve Independent Conservation & Lightweight Valence Check
# ---------------------------------------------------------------------------

def verify_conservation(
    species_list: List[ParsedSpecies], coeffs: List[int]
) -> Tuple[bool, List[Tuple[str, int, int]], Tuple[int, int]]:
    """Independently re-sum atoms and ionic charge on both sides to guarantee zero false balances."""
    if not coeffs or len(coeffs) != len(species_list) or any(k <= 0 for k in coeffs):
        return False, [], (0, 0)

    elements = sorted({e for sp in species_list for e in sp.atoms})
    left_atoms = {e: 0 for e in elements}
    right_atoms = {e: 0 for e in elements}
    left_charge = right_charge = 0

    for sp, k in zip(species_list, coeffs):
        if sp.side == 1:
            left_charge += k * sp.charge
            for e, cnt in sp.atoms.items():
                left_atoms[e] += k * cnt
        else:
            right_charge += k * sp.charge
            for e, cnt in sp.atoms.items():
                right_atoms[e] += k * cnt

    atom_ledger = [(e, left_atoms[e], right_atoms[e]) for e in elements]
    charge_ledger = (left_charge, right_charge)
    ok = (left_charge == right_charge) and all(l == r for _, l, r in atom_ledger)
    return ok, atom_ledger, charge_ledger


def check_species_valence(atoms: Dict[str, int], charge: int) -> Tuple[bool, str]:
    """Lightweight high-school oxidation-state sanity check for a single species."""
    if not atoms:
        return False, "Empty chemical formula"

    for elem in atoms:
        if elem not in VALENCE_DICT:
            return False, f"Element '{elem}' (Z >= 104) is outside supported valence table"

    # 1. Catch common radicals entered without ionic charge (e.g., SO4, OH, NH4, MnO4)
    key_atoms = frozenset(atoms.items())
    if charge == 0 and key_atoms in REQUIRED_CHARGED_RADICALS:
        return False, f"Missing ionic charge (did you mean {REQUIRED_CHARGED_RADICALS[key_atoms]}?)"

    # 2. Pure element (single element, neutral)
    if len(atoms) == 1 and charge == 0:
        return True, "elemental substance (0)"

    # 3. Monoatomic or homonuclear polyatomic ion
    if len(atoms) == 1 and charge != 0:
        elem, cnt = next(iter(atoms.items()))
        if cnt == 1:
            allowed = MONOATOMIC_ION_CHARGES.get(elem, VALENCE_DICT[elem] - {0})
            if charge in allowed:
                return True, f"monoatomic ion ({charge:+d})"
            return False, f"Standalone ion {elem} does not commonly form {charge:+d} charge"
        if (elem, cnt, charge) in HOMONUCLEAR_POLY_IONS:
            return True, "homonuclear polyatomic ion"
        if charge % cnt == 0 and (charge // cnt) in (VALENCE_DICT[elem] - {0}):
            return True, "homonuclear polyatomic ion"
        return False, f"Homonuclear ion {elem}{cnt} does not support {charge:+d} charge"

    # 4. Binary superoxides (KO2, NaO2)
    elem_set = set(atoms.keys())
    if len(atoms) == 2 and charge == 0 and atoms.get("O") == 2:
        partner = next(e for e in atoms if e != "O")
        if partner in SUPER_OXIDE_METALS and atoms[partner] == 1:
            return True, "superoxide"

    # 5. Anchor fixed-valence elements (H, O, alkali/alkaline-earth metals) and test remaining combinations
    remain_charge = charge
    var_elems: List[Tuple[str, int, List[int]]] = []

    for elem, cnt in atoms.items():
        if elem in INERT_NOBLE_GASES:
            return False, f"Inert noble gas '{elem}' does not form standard compounds"

        if elem == "H":
            vals = [-1, 1] if (elem_set - {"H"}).isdisjoint(NONMETALS_FOR_H) else [1]
        elif elem == "O":
            if "F" in elem_set:
                vals = [1, 2]
            elif len(atoms) == 2 and cnt >= 2 and (elem_set - {"O"}).issubset(PEROXIDE_PARTNERS):
                vals = [-2, -1]
            else:
                vals = [-2]
        else:
            vals = sorted(VALENCE_DICT[elem])

        if len(vals) == 1:
            remain_charge -= cnt * vals[0]
        else:
            var_elems.append((elem, cnt, vals))

    if not var_elems:
        if remain_charge == 0:
            return True, "oxidation states matched"
        return False, "Fixed oxidation states do not sum to stated charge"

    if len(var_elems) > MAX_VARIABLE_ELEMENTS:
        return False, f"Too many variable-valence elements ({len(var_elems)} > {MAX_VARIABLE_ELEMENTS})"

    # Simple dynamic-set sum check across variable-valence elements
    possible_sums: Set[int] = {0}
    for _, cnt, vals in var_elems:
        possible_sums = {acc + cnt * v for acc in possible_sums for v in vals}
    if remain_charge in possible_sums:
        return True, "oxidation states matched"

    # 6. Mixed-valence / organic carbon-chain support when only 1 variable element has >= 2 atoms
    #    (covers Fe3O4, Pb3O4, NH4NO3, S2O3^2-, S4O6^2-, C3H8, CH3COOH, C6H12O6)
    if len(var_elems) == 1 and var_elems[0][1] >= 2:
        elem, cnt, vals = var_elems[0]
        lo, hi = min(vals) * cnt, max(vals) * cnt
        if elem == "C" and lo <= remain_charge <= hi:
            return True, "organic carbon chain"
        if cnt <= 12 and lo <= remain_charge <= hi:
            mixed: Set[int] = {0}
            for _ in range(cnt):
                mixed = {acc + v for acc in mixed for v in vals}
            if remain_charge in mixed:
                return True, "mixed-valence species"

    return False, "No valid combination of common oxidation states matches stated charge"


# ---------------------------------------------------------------------------
# End-to-End Pipeline & Formatting
# ---------------------------------------------------------------------------

def format_balanced(species_list: List[ParsedSpecies], coeffs: List[int]) -> Tuple[str, str]:
    u_left, u_right, a_left, a_right = [], [], [], []
    for sp, k in zip(species_list, coeffs):
        prefix = "" if k == 1 else str(k)
        u_term = f"{prefix}{sp.pretty}"
        a_body = sp.body if sp.charge == 0 else f"{sp.body}^{sp.charge_str}"
        a_term = f"{prefix}{a_body}"
        if sp.side == 1:
            u_left.append(u_term)
            a_left.append(a_term)
        else:
            u_right.append(u_term)
            a_right.append(a_term)
    return " + ".join(u_left) + " = " + " + ".join(u_right), " + ".join(a_left) + " = " + " + ".join(a_right)


def analyze_equation(raw_text: str) -> BalanceResult:
    """Parse, balance via exact Fraction RREF, verify conservation, and run valence sanity checks."""
    try:
        species_list = parse_equation(raw_text)
    except (EquationError, ValueError, OverflowError) as exc:
        return BalanceResult(
            ok=False,
            status="error",
            raw_input=raw_text if isinstance(raw_text, str) else str(raw_text),
            error_message=str(exc),
            hint="Check element capitalization (e.g., Fe not fe), brackets, charge signs (Fe^2+ / Fe²⁺), and no leading numbers.",
        )

    solve_status, coeffs, nullity = solve_rref(species_list)

    def run_valence_check(active_coeffs: List[int]) -> Tuple[bool, Optional[ValenceInfo], List[ValenceInfo]]:
        ledger: List[ValenceInfo] = []
        first_bad: Optional[ValenceInfo] = None
        for idx, sp in enumerate(species_list):
            ok, note = check_species_valence(sp.atoms, sp.charge)
            info = ValenceInfo(
                species=sp.raw,
                pretty=sp.pretty,
                side=sp.side,
                coeff=active_coeffs[idx] if idx < len(active_coeffs) else 0,
                ok=ok,
                note=note,
            )
            ledger.append(info)
            if not ok and first_bad is None:
                first_bad = info
        return first_bad is None, first_bad, ledger

    if solve_status == "underdetermined":
        v_ok, bad_sp, v_ledger = run_valence_check([])
        if not v_ok and bad_sp is not None:
            return BalanceResult(
                ok=False, status="invalid_valence", raw_input=raw_text, valence_ledger=v_ledger,
                error_message=f"Invalid valence/charge for '{bad_sp.pretty}': {bad_sp.note}.",
                hint="Fix the species formula or ionic charge first.",
            )
        return BalanceResult(
            ok=False, status="underdetermined", raw_input=raw_text, valence_ledger=v_ledger,
            error_message=f"Underdetermined equation ({nullity} degrees of freedom): infinitely many valid ratios exist.",
            hint="This usually combines two independent reactions. Split them into separate equations.",
        )

    if solve_status != "unique":
        v_ok, bad_sp, v_ledger = run_valence_check([])
        if not v_ok and bad_sp is not None:
            return BalanceResult(
                ok=False, status="invalid_valence", raw_input=raw_text, valence_ledger=v_ledger,
                error_message=f"Cannot balance: '{bad_sp.pretty}' failed valence check ({bad_sp.note}).",
                hint="Check whether a charge sign was omitted (e.g., SO4^2- instead of SO4).",
            )
        return BalanceResult(
            ok=False, status="conservation_failed", raw_input=raw_text, valence_ledger=v_ledger,
            error_message="Cannot balance with positive integer coefficients (atom or charge conservation cannot be met).",
            hint="Check that all species (e.g., H+, OH-, H2O) and ionic charges are present on both sides.",
        )

    # Post-solve independent verification of atom & charge conservation
    cons_ok, atom_ledger, charge_ledger = verify_conservation(species_list, coeffs)
    if not cons_ok:
        return BalanceResult(
            ok=False, status="conservation_failed", raw_input=raw_text,
            atom_ledger=atom_ledger, charge_ledger=charge_ledger,
            error_message="Post-solve conservation check failed (atom or charge mismatch).",
        )

    # Lightweight oxidation-state sanity gate
    v_ok, bad_sp, v_ledger = run_valence_check(coeffs)
    if not v_ok and bad_sp is not None:
        return BalanceResult(
            ok=False, status="invalid_valence", raw_input=raw_text,
            atom_ledger=atom_ledger, charge_ledger=charge_ledger, valence_ledger=v_ledger,
            error_message=f"Valence check rejected '{bad_sp.pretty}': {bad_sp.note}.",
            hint="Coefficients balance mathematically, but this species has an invalid ionic charge or oxidation state.",
        )

    u_eq, a_eq = format_balanced(species_list, coeffs)
    return BalanceResult(
        ok=True,
        status="balanced",
        raw_input=raw_text,
        balanced_unicode=u_eq,
        balanced_ascii=a_eq,
        coefficients=coeffs,
        atom_ledger=atom_ledger,
        charge_ledger=charge_ledger,
        valence_ledger=v_ledger,
    )


def balance(raw_text: str) -> str:
    """Single-string convenience API."""
    res = analyze_equation(raw_text)
    return res.balanced_unicode if res.ok else res.error_message


if __name__ == "__main__":
    print("ChemIon Balancer 2.0 (enter 'q' to quit)")
    while True:
        try:
            raw = input("\nEquation > ").strip()
        except EOFError:
            break
        if not raw or raw.lower() in {"q", "quit", "exit"}:
            break
        result = analyze_equation(raw)
        if result.ok:
            print("Balanced :", result.balanced_unicode)
            print("ASCII    :", result.balanced_ascii)
            atoms_str = ", ".join(f"{e}: {l}={r}" for e, l, r in result.atom_ledger)
            print(f"Atoms    : {atoms_str}")
            print(f"Charge   : {result.charge_ledger[0]:+d} = {result.charge_ledger[1]:+d}")
        else:
            print(f"Error [{result.status}]: {result.error_message}")
            if result.hint:
                print("Hint :", result.hint)
