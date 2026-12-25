"""Reference lookup tables for ChemIon Balancer 2.0 (high-school & intro chemistry scope)."""

from __future__ import annotations

from typing import Dict, Set, Tuple

SUP_MAP: Dict[str, str] = {
    "⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4",
    "⁵": "5", "⁶": "6", "⁷": "7", "⁸": "8", "⁹": "9",
    "⁺": "+", "⁻": "-",
}

SUB_MAP: Dict[str, str] = {
    "₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4",
    "₅": "5", "₆": "6", "₇": "7", "₈": "8", "₉": "9",
}

TO_SUP: Dict[str, str] = {v: k for k, v in SUP_MAP.items()}
TO_SUB: Dict[str, str] = {v: k for k, v in SUB_MAP.items()}

# Standard 118 IUPAC chemical element symbols
ELEMENTS_118: Set[str] = {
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

# Common oxidation states in compounds/ions for elements 1..103 (pure elements use 0; Z >= 104 omitted)
VALENCE_DICT: Dict[str, Set[int]] = {
    "H": {-1, 1}, "He": {0},
    "Li": {1}, "Be": {2}, "B": {3},
    "C": {-4, -3, -2, -1, 0, 1, 2, 3, 4},
    "N": {-3, -2, -1, 0, 1, 2, 3, 4, 5},
    "O": {-2, -1, 0, 1, 2}, "F": {-1}, "Ne": {0},
    "Na": {1}, "Mg": {2}, "Al": {3}, "Si": {-4, 2, 4},
    "P": {-3, 1, 3, 5}, "S": {-2, -1, 0, 2, 4, 5, 6},
    "Cl": {-1, 1, 2, 3, 4, 5, 6, 7}, "Ar": {0},
    "K": {1}, "Ca": {2}, "Sc": {3}, "Ti": {2, 3, 4}, "V": {2, 3, 4, 5},
    "Cr": {2, 3, 4, 6}, "Mn": {2, 3, 4, 5, 6, 7}, "Fe": {2, 3, 6},
    "Co": {2, 3}, "Ni": {2, 3, 4}, "Cu": {1, 2}, "Zn": {2},
    "Ga": {3}, "Ge": {2, 4}, "As": {-3, 3, 5}, "Se": {-2, 4, 6},
    "Br": {-1, 1, 3, 4, 5, 7}, "Kr": {0, 2},
    "Rb": {1}, "Sr": {2}, "Y": {3}, "Zr": {4}, "Nb": {3, 4, 5},
    "Mo": {4, 5, 6}, "Tc": {4, 7}, "Ru": {3, 4, 6, 8}, "Rh": {3},
    "Pd": {2, 4}, "Ag": {1, 2}, "Cd": {2}, "In": {1, 3}, "Sn": {2, 4},
    "Sb": {-3, 3, 5}, "Te": {-2, 4, 6}, "I": {-1, 1, 3, 4, 5, 7}, "Xe": {0, 2, 4, 6, 8},
    "Cs": {1}, "Ba": {2},
    "La": {3}, "Ce": {3, 4}, "Pr": {3, 4}, "Nd": {2, 3}, "Pm": {3},
    "Sm": {2, 3}, "Eu": {2, 3}, "Gd": {3}, "Tb": {3, 4}, "Dy": {3},
    "Ho": {3}, "Er": {3}, "Tm": {2, 3}, "Yb": {2, 3}, "Lu": {3},
    "Hf": {4}, "Ta": {5}, "W": {4, 5, 6}, "Re": {4, 5, 6, 7},
    "Os": {3, 4, 5, 6, 7, 8}, "Ir": {3, 4, 5, 6}, "Pt": {2, 4, 6}, "Au": {1, 3, 5},
    "Hg": {1, 2}, "Tl": {1, 3}, "Pb": {2, 4}, "Bi": {3, 5},
    "Po": {-2, 2, 4}, "At": {-1, 1}, "Rn": {0, 2},
    "Fr": {1}, "Ra": {2},
    "Ac": {3}, "Th": {4}, "Pa": {4, 5}, "U": {3, 4, 5, 6},
    "Np": {3, 4, 5, 6, 7}, "Pu": {3, 4, 5, 6, 7}, "Am": {3, 4, 5, 6},
    "Cm": {3, 4}, "Bk": {3, 4}, "Cf": {2, 3, 4}, "Es": {2, 3},
    "Fm": {2, 3}, "Md": {2, 3}, "No": {2, 3}, "Lr": {3},
}

# Allowed charges for standalone monoatomic ions (blocks non-physical bare ions like Fe^6+, Mn^7+, Na^2+, Cl^+)
MONOATOMIC_ION_CHARGES: Dict[str, Set[int]] = {
    "H": {-1, 1}, "He": set(), "Ne": set(), "Ar": set(), "Kr": set(), "Xe": set(), "Rn": set(),
    "C": {-4}, "N": {-3}, "O": {-2}, "F": {-1},
    "Si": set(), "P": {-3}, "S": {-2}, "Cl": {-1},
    "As": {-3}, "Se": {-2}, "Br": {-1}, "Te": {-2}, "I": {-1}, "At": {-1},
    "Ti": {2, 3, 4}, "V": {2, 3}, "Cr": {2, 3}, "Mn": {2, 3}, "Fe": {2, 3},
    "Co": {2, 3}, "Ni": {2, 3}, "Cu": {1, 2},
    "Ag": {1}, "Hg": {2}, "Sn": {2, 4}, "Pb": {2, 4}, "Sb": {3}, "Bi": {3},
    "In": {1, 3}, "Tl": {1, 3}, "Au": {1, 3}, "Pd": {2}, "Pt": {2, 4},
    "Ce": {3, 4}, "Sm": {2, 3}, "Eu": {2, 3}, "Yb": {2, 3}, "U": {3, 4},
}

# Common homonuclear polyatomic ions: (element, atom_count, charge)
HOMONUCLEAR_POLY_IONS: Set[Tuple[str, int, int]] = {
    ("O", 2, -2), ("O", 2, -1), ("O", 3, -1),
    ("S", 2, -2), ("C", 2, -2), ("N", 3, -1), ("I", 3, -1), ("Hg", 2, 2),
}

# Common radicals/ions that students often forget to label with a charge
REQUIRED_CHARGED_RADICALS: Dict[frozenset, str] = {
    frozenset([("O", 1), ("H", 1)]): "OH^-",
    frozenset([("N", 1), ("H", 4)]): "NH4^+",
    frozenset([("H", 3), ("O", 1)]): "H3O^+",
    frozenset([("S", 1), ("O", 4)]): "SO4^2-",
    frozenset([("C", 1), ("O", 3)]): "CO3^2-",
    frozenset([("N", 1), ("O", 3)]): "NO3^-",
    frozenset([("P", 1), ("O", 4)]): "PO4^3-",
    frozenset([("Mn", 1), ("O", 4)]): "MnO4^-",
    frozenset([("Cr", 1), ("O", 4)]): "CrO4^2-",
    frozenset([("Cr", 2), ("O", 7)]): "Cr2O7^2-",
    frozenset([("Cl", 1), ("O", 1)]): "ClO^-",
    frozenset([("Cl", 1), ("O", 3)]): "ClO3^-",
    frozenset([("Cl", 1), ("O", 4)]): "ClO4^-",
    frozenset([("C", 1), ("N", 1)]): "CN^-",
    frozenset([("S", 1), ("C", 1), ("N", 1)]): "SCN^-",
    frozenset([("C", 2), ("O", 4)]): "C2O4^2-",
    frozenset([("S", 2), ("O", 3)]): "S2O3^2-",
    frozenset([("S", 4), ("O", 6)]): "S4O6^2-",
}

PEROXIDE_PARTNERS: Set[str] = {"H", "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba"}
SUPER_OXIDE_METALS: Set[str] = {"Li", "Na", "K", "Rb", "Cs"}
INERT_NOBLE_GASES: Set[str] = {"He", "Ne", "Ar"}
NONMETALS_FOR_H: Set[str] = {
    "C", "N", "O", "F", "P", "S", "Cl", "As", "Se", "Br", "Te", "I", "At",
    "He", "Ne", "Ar", "Kr", "Xe", "Rn",
}
