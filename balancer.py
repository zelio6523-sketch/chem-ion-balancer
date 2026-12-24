"""Zero-dependency chemical and ionic equation balancer using exact rational arithmetic."""

from fractions import Fraction
import math

SUP_MAP = {
    "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4",
    "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9",
    "⁺": "+", "⁻": "-",
}

SUB_MAP = {
    "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4",
    "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9",
}

ELEMENTS_118 = {
    "H", "He",
    "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
    "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr",
    "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
}


def clean_input(raw_equation: str) -> str:
    """Strip whitespace/invisible chars, unify reaction arrows to '=', and normalize Unicode scripts."""
    cleaned = raw_equation.replace("\u200b", "").replace("\ufeff", "")
    cleaned = cleaned.replace("→", "=").replace("->", "=").replace("==", "=")
    cleaned = "".join(cleaned.split())

    normalized = ""
    in_superscript = False

    if any(char in SUP_MAP or char in SUB_MAP for char in cleaned):
        for char in cleaned:
            if char in SUP_MAP:
                if not in_superscript:
                    normalized += "^"
                    in_superscript = True
                normalized += SUP_MAP[char]
            elif char in SUB_MAP:
                in_superscript = False
                normalized += SUB_MAP[char]
            else:
                in_superscript = False
                normalized += char
    else:
        normalized = cleaned
    return normalized


def split_equation(equation: str) -> list[str]:
    """Split a normalized equation into formula tokens and '=' without breaking ionic '+' charges."""
    current_formula = ""
    tokens: list[str] = []

    for idx in range(len(equation)):
        if (
            idx + 1 < len(equation)
            and equation[idx] == "+"
            and (equation[idx + 1].isupper() or equation[idx + 1] == "(")
        ):
            if current_formula:
                tokens.append(current_formula)
            current_formula = ""
        elif equation[idx] == "=":
            if current_formula:
                tokens.append(current_formula)
            tokens.append("=")
            current_formula = ""
        else:
            current_formula += equation[idx]

    tokens.append(current_formula)
    return tokens


def split_charge(tokens: list[str]) -> list[list]:
    """Separate each formula token into [formula_body, signed_charge_int], keeping ['=']."""
    current_entry: list = []
    buffer = ""
    parsed_entries: list[list] = []
    in_charge = False

    for token in tokens:
        if "^" in token:
            for char in token:
                if char == "^":
                    current_entry.append(buffer)
                    in_charge = True
                    buffer = ""
                if in_charge:
                    if char.isdigit():
                        buffer += char
                    elif char == "-":
                        current_entry.append(-int(buffer) if buffer else -1)
                        buffer = ""
                    elif char == "+":
                        current_entry.append(int(buffer) if buffer else 1)
                        buffer = ""
                else:
                    buffer += char
        elif token != "=":
            current_entry.append(token)
            current_entry.append(0)
        elif token == "=":
            current_entry.append(token)

        if current_entry:
            parsed_entries.append(current_entry)
            current_entry = []
            in_charge = False

    return parsed_entries


def expand_brackets(entries: list[list]) -> list[list]:
    """Expand parenthesized functional groups (e.g. Fe2(SO4)3 -> Fe2SO4SO4SO4) while preserving charges."""
    group_buf = ""
    mult_buf = ""
    expanded_body = ""
    expanded_entries: list[list] = []
    in_brackets = False

    for entry in entries:
        for char in entry[0]:
            if char == "(":
                in_brackets = True
                if group_buf:
                    repeat_count = int(mult_buf) if mult_buf else 1
                    expanded_body += group_buf * repeat_count
                    group_buf = ""
                    mult_buf = ""
                continue
            if char == ")":
                in_brackets = False
                continue

            if in_brackets:
                group_buf += char
            elif group_buf:
                if char.isdigit():
                    mult_buf += char
                else:
                    repeat_count = int(mult_buf) if mult_buf else 1
                    expanded_body += group_buf * repeat_count
                    group_buf = ""
                    mult_buf = ""
                    expanded_body += char
            else:
                expanded_body += char

        if group_buf:
            repeat_count = int(mult_buf) if mult_buf else 1
            expanded_body += group_buf * repeat_count
            group_buf = ""
            mult_buf = ""

        if entry == ["="]:
            expanded_entries.append(["="])
        else:
            expanded_entries.append([expanded_body, entry[1]])
        expanded_body = ""

    return expanded_entries


def count_atoms(entries: list[list]) -> list:
    """Count atoms per element for each expanded formula, returning [atom_dict, charge] entries and '='."""
    atom_counts: dict[str, int] = {}
    parsed_equation: list = []
    count_buf = ""
    elem_buf = ""

    for entry in entries:
        if entry != ["="]:
            formula_body = entry[0]
            for idx in range(len(formula_body)):
                char = formula_body[idx]
                if char.isdigit() and (
                    idx == len(formula_body)
                    or (idx + 1 < len(formula_body) and formula_body[idx + 1].isupper())
                ):
                    count_buf += char
                    amount = int(count_buf) if count_buf else 1
                    atom_counts[elem_buf] = atom_counts.get(elem_buf, 0) + amount
                    count_buf = ""
                    elem_buf = ""
                elif char.isdigit():
                    count_buf += char
                elif char.isupper():
                    if elem_buf:
                        atom_counts[elem_buf] = atom_counts.get(elem_buf, 0) + 1
                        count_buf = ""
                        elem_buf = char
                    elif not count_buf:
                        elem_buf += char
                elif char.islower():
                    elem_buf += char

            amount = int(count_buf) if count_buf else 1
            atom_counts[elem_buf] = atom_counts.get(elem_buf, 0) + amount

            parsed_equation.append([atom_counts, entry[1]])
            count_buf = ""
            elem_buf = ""
            atom_counts = {}
        else:
            parsed_equation.append("=")

    return parsed_equation


def validate_elements(parsed_equation: list) -> bool:
    """Verify single '=', valid IUPAC 118 element symbols, and identical element sets on both sides."""
    current_side_elements: set[str] = set()
    reactant_elements: set[str] = set()
    is_valid = True
    seen_equals = False

    for item in parsed_equation:
        if item == "=":
            if not seen_equals:
                seen_equals = True
                reactant_elements = current_side_elements
                current_side_elements = set()
                continue
            is_valid = False
            break

        for element in item[0]:
            if element in ELEMENTS_118:
                current_side_elements.add(element)
            else:
                is_valid = False
                break

    if current_side_elements == reactant_elements and current_side_elements:
        return is_valid
    return False


def solve_balance(parsed_equation: list) -> list[int]:
    """Solve atom + charge conservation matrix via exact Fraction Gauss-Jordan elimination."""
    row_buf: list[Fraction] = []
    charge_row: list[Fraction] = []
    elements: set[str] = set()
    matrix: list[list[Fraction]] = []
    is_product = False

    for item in parsed_equation:
        if item != "=":
            for element in item[0]:
                if element in ELEMENTS_118:
                    elements.add(element)
        else:
            is_product = True
            continue

        charge_val = Fraction(-item[1]) if is_product else Fraction(item[1])
        charge_row.append(charge_val)

    is_product = False
    for element in elements:
        for item in parsed_equation:
            if item == "=":
                is_product = True
                continue
            atom_val = item[0].get(element, 0)
            row_buf.append(Fraction(-atom_val) if is_product else Fraction(atom_val))
        matrix.append(row_buf)
        row_buf = []
        is_product = False

    matrix.append(charge_row)

    # Gauss-Jordan elimination to reduced row echelon form
    pivot_row = 0
    num_cols = len(matrix[0])
    num_rows = len(matrix)

    for col in range(num_cols - 1):
        for row in range(pivot_row, num_rows):
            if matrix[row][col] != 0:
                matrix[row], matrix[pivot_row] = matrix[pivot_row], matrix[row]
                pivot_val = matrix[pivot_row][col]
                for k in range(num_cols):
                    matrix[pivot_row][k] /= pivot_val
                for other_row in range(num_rows):
                    if matrix[other_row][col] != 0 and other_row != pivot_row:
                        factor = matrix[other_row][col]
                        for k in range(num_cols):
                            matrix[other_row][k] -= factor * matrix[pivot_row][k]
                pivot_row += 1
                break
        if pivot_row == num_rows:
            break

    # Back-substitute with the last substance fixed to Fraction(1)
    frac_coeffs = [-matrix[row][-1] for row in range(num_cols - 1)]
    frac_coeffs.append(Fraction(1))

    # Scale rational solution to smallest positive integer coefficients
    denominators = [val.denominator for val in frac_coeffs]
    common_mult = math.lcm(*denominators)
    int_coeffs = [int(val * common_mult) for val in frac_coeffs]
    common_div = math.gcd(*int_coeffs)
    return [val // common_div for val in int_coeffs]


def balance(raw_equation: str) -> str:
    """Run the full parsing, validation, solving, and Unicode formatting pipeline."""
    cleaned = clean_input(raw_equation)
    tokens = split_equation(cleaned)
    charge_split = split_charge(tokens)
    expanded = expand_brackets(charge_split)
    parsed = count_atoms(expanded)

    if not validate_elements(parsed):
        return "Invalid equation format or element symbols. Please check your input."

    try:
        coeffs = solve_balance(parsed)
    except (IndexError, ZeroDivisionError):
        return "Unable to balance this equation uniquely."

    if not coeffs or any(c <= 0 for c in coeffs):
        return "Unable to balance this equation (for ions, mark charges with ^ or superscripts, e.g. Fe^2+ or Fe²⁺)."

    to_sup = {v: k for k, v in SUP_MAP.items()}
    to_sub = {v: k for k, v in SUB_MAP.items()}

    left_terms: list[str] = []
    right_terms: list[str] = []
    coeff_idx = 0
    is_product = False

    for token in tokens:
        if token == "=":
            is_product = True
            continue

        coeff = coeffs[coeff_idx]
        coeff_idx += 1

        if "^" in token:
            body, charge_str = token.split("^", 1)
            pretty = (
                "".join(to_sub.get(ch, ch) for ch in body)
                + "".join(to_sup.get(ch, ch) for ch in charge_str)
            )
        else:
            pretty = "".join(to_sub.get(ch, ch) for ch in token)

        term = pretty if coeff == 1 else f"{coeff}{pretty}"
        if not is_product:
            left_terms.append(term)
        else:
            right_terms.append(term)

    return " + ".join(left_terms) + " = " + " + ".join(right_terms)


if __name__ == "__main__":
    user_input = input("Enter a chemical or ionic equation: ").strip()
    print(balance(user_input))
