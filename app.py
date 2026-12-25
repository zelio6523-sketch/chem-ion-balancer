"""Clean, zero-dependency Tkinter desktop GUI for ChemIon Balancer 2.0."""

from __future__ import annotations

import ctypes
import sys
import tkinter as tk
from tkinter import ttk

from balancer import BalanceResult, analyze_equation


PRESETS = [
    ("Ionic Redox (MnO4- + Fe2+)", "Fe²⁺ + MnO₄⁻ + H⁺ → Fe³⁺ + Mn²⁺ + H₂O"),
    ("Dichromate Redox (Cr2O7^2-)", "Cr2O7^2- + Fe^2+ + H^+ = Cr^3+ + Fe^3+ + H2O"),
    ("Complex Ion (K4[Fe(CN)6])", "K4[Fe(CN)6] + KMnO4 + H2SO4 = KHSO4 + Fe2(SO4)3 + MnSO4 + HNO3 + CO2 + H2O"),
    ("Hydrate (CuSO4·5H2O)", "CuSO4·5H2O = CuSO4 + H2O"),
    ("Error: Missing Charge (SO4)", "SO4 + H2O = H2SO4"),
    ("Error: Invalid Ion (Fe6+)", "Fe^6+ + H2O = Fe^3+ + O2 + H^+"),
    ("Error: Underdetermined", "H2O2 + MnO4^- + H^+ = Mn^2+ + O2 + H2O"),
]

QUICK_TOKENS = [
    "²⁺", "³⁺", "⁺", "⁻", "²⁻", "³⁻", "→", "·", "MnO₄⁻", "Cr₂O₇²⁻", "SO₄²⁻", "NH₄⁺", "OH⁻",
]


class BalancerApp(tk.Tk):
    def __init__(self) -> None:
        super().__init__()
        self.title("ChemIon Balancer 2.0 — Chemical & Ionic Equation Balancer")
        self.geometry("880x620")
        self.minsize(780, 540)
        self.configure(bg="#F5F6F8")

        self._last_result: BalanceResult | None = None
        self._build_styles()
        self._build_ui()

        self.input_var.set(PRESETS[0][1])
        self.on_balance()

    def _build_styles(self) -> None:
        style = ttk.Style(self)
        if "clam" in style.theme_names():
            style.theme_use("clam")
        style.configure("TFrame", background="#F5F6F8")
        style.configure("Title.TLabel", background="#F5F6F8", foreground="#111827", font=("Segoe UI", 14, "bold"))
        style.configure("Sub.TLabel", background="#F5F6F8", foreground="#4B5563", font=("Segoe UI", 9))
        style.configure("Accent.TButton", font=("Segoe UI", 10, "bold"))

    def _build_ui(self) -> None:
        outer = ttk.Frame(self, padding=14)
        outer.pack(fill=tk.BOTH, expand=True)

        # Header
        hdr = ttk.Frame(outer)
        hdr.pack(fill=tk.X, pady=(0, 8))
        ttk.Label(hdr, text="ChemIon Balancer 2.0", style="Title.TLabel").pack(side=tk.LEFT)
        ttk.Label(
            hdr,
            text="Exact Fraction RREF Solver  |  Atom & Charge Conservation  |  Valence Check",
            style="Sub.TLabel",
        ).pack(side=tk.LEFT, padx=(12, 0), pady=(4, 0))

        # Input row
        input_frame = ttk.Frame(outer)
        input_frame.pack(fill=tk.X, pady=(0, 6))
        self.input_var = tk.StringVar()
        self.entry = ttk.Entry(input_frame, textvariable=self.input_var, font=("Consolas", 12))
        self.entry.pack(side=tk.LEFT, fill=tk.X, expand=True, ipady=4)
        self.entry.bind("<Return>", lambda _e: self.on_balance())

        ttk.Button(input_frame, text="Balance", style="Accent.TButton", command=self.on_balance).pack(
            side=tk.LEFT, padx=(8, 4), ipady=2
        )
        ttk.Button(input_frame, text="Copy Unicode", command=lambda: self._copy(True)).pack(
            side=tk.LEFT, padx=3, ipady=2
        )
        ttk.Button(input_frame, text="Copy ASCII", command=lambda: self._copy(False)).pack(
            side=tk.LEFT, padx=3, ipady=2
        )
        ttk.Button(input_frame, text="Clear", command=self._clear).pack(side=tk.LEFT, padx=(3, 0), ipady=2)

        # Quick insert toolbar
        quick_frame = ttk.Frame(outer)
        quick_frame.pack(fill=tk.X, pady=(0, 6))
        ttk.Label(quick_frame, text="Insert:", style="Sub.TLabel").pack(side=tk.LEFT, padx=(0, 6))
        for tok in QUICK_TOKENS:
            btn = ttk.Button(quick_frame, text=tok, width=max(3, len(tok) + 1), command=lambda t=tok: self._insert(t))
            btn.pack(side=tk.LEFT, padx=2)

        # Example presets bar
        preset_frame = ttk.Frame(outer)
        preset_frame.pack(fill=tk.X, pady=(0, 10))
        ttk.Label(preset_frame, text="Presets:", style="Sub.TLabel").pack(side=tk.LEFT, padx=(0, 6))
        self.preset_combo = ttk.Combobox(
            preset_frame,
            values=[name for name, _ in PRESETS],
            state="readonly",
            width=34,
            font=("Segoe UI", 9),
        )
        self.preset_combo.current(0)
        self.preset_combo.pack(side=tk.LEFT)
        self.preset_combo.bind("<<ComboboxSelected>>", self._on_preset)
        ttk.Button(preset_frame, text="Load & Run", command=self._on_preset).pack(side=tk.LEFT, padx=(6, 0))
        self.status_badge = ttk.Label(preset_frame, text="", style="Sub.TLabel")
        self.status_badge.pack(side=tk.RIGHT)

        # Result banner
        self.banner_frame = tk.Frame(outer, bg="#FFFFFF", highlightbackground="#D1D5DB", highlightthickness=1, padx=12, pady=10)
        self.banner_frame.pack(fill=tk.X, pady=(0, 10))
        self.result_title = tk.Label(
            self.banner_frame, text="Balanced Equation", bg="#FFFFFF", fg="#374151", font=("Segoe UI", 9, "bold"), anchor="w"
        )
        self.result_title.pack(fill=tk.X)
        self.result_main = tk.Label(
            self.banner_frame,
            text="",
            bg="#FFFFFF",
            fg="#111827",
            font=("Cambria Math", 14, "bold"),
            anchor="w",
            justify=tk.LEFT,
            wraplength=820,
        )
        self.result_main.pack(fill=tk.X, pady=(2, 2))
        self.result_sub = tk.Label(
            self.banner_frame,
            text="",
            bg="#FFFFFF",
            fg="#4B5563",
            font=("Segoe UI", 9),
            anchor="w",
            justify=tk.LEFT,
            wraplength=820,
        )
        self.result_sub.pack(fill=tk.X)

        # Two clean diagnostic ledgers side-by-side
        panes = ttk.Frame(outer)
        panes.pack(fill=tk.BOTH, expand=True)
        panes.columnconfigure(0, weight=1)
        panes.columnconfigure(1, weight=1)
        panes.rowconfigure(0, weight=1)

        self.atom_box = self._make_card(panes, "1. Atom & Charge Conservation Check", 0, 0, padx=(0, 6))
        self.valence_box = self._make_card(panes, "2. Species Valence Check", 0, 1, padx=(6, 0))

    def _make_card(self, parent: ttk.Frame, title: str, row: int, col: int, padx=(0, 0)) -> tk.Text:
        card = tk.Frame(parent, bg="#FFFFFF", highlightbackground="#D1D5DB", highlightthickness=1, padx=10, pady=8)
        card.grid(row=row, column=col, sticky="nsew", padx=padx)
        tk.Label(card, text=title, bg="#FFFFFF", fg="#1F2937", font=("Segoe UI", 10, "bold"), anchor="w").pack(
            fill=tk.X, pady=(0, 4)
        )
        txt = tk.Text(
            card,
            bg="#FAFAFA",
            fg="#111827",
            font=("Consolas", 10),
            relief="flat",
            wrap=tk.WORD,
            height=12,
            padx=6,
            pady=4,
        )
        txt.pack(fill=tk.BOTH, expand=True)
        txt.configure(state=tk.DISABLED)
        return txt

    def _set_text(self, widget: tk.Text, content: str) -> None:
        widget.configure(state=tk.NORMAL)
        widget.delete("1.0", tk.END)
        widget.insert("1.0", content)
        widget.configure(state=tk.DISABLED)

    def _insert(self, tok: str) -> None:
        pos = self.entry.index(tk.INSERT)
        self.entry.insert(pos, tok)
        self.entry.focus_set()

    def _clear(self) -> None:
        self.input_var.set("")
        self._last_result = None
        self.result_title.configure(text="Ready", fg="#374151")
        self.result_main.configure(text="")
        self.result_sub.configure(text="Enter an equation above and press Enter or click Balance.")
        self.banner_frame.configure(highlightbackground="#D1D5DB")
        self._set_text(self.atom_box, "")
        self._set_text(self.valence_box, "")
        self.status_badge.configure(text="")
        self.entry.focus_set()

    def _on_preset(self, _event=None) -> None:
        idx = self.preset_combo.current()
        if 0 <= idx < len(PRESETS):
            self.input_var.set(PRESETS[idx][1])
            self.on_balance()

    def _copy(self, unicode_mode: bool) -> None:
        if not self._last_result or not self._last_result.ok:
            self.status_badge.configure(text="Nothing to copy")
            return
        text = self._last_result.balanced_unicode if unicode_mode else self._last_result.balanced_ascii
        self.clipboard_clear()
        self.clipboard_append(text)
        self.status_badge.configure(text=f"Copied {'Unicode' if unicode_mode else 'ASCII'} result")

    def on_balance(self) -> None:
        raw = self.input_var.get().strip()
        try:
            res = analyze_equation(raw)
        except Exception as exc:
            res = BalanceResult(
                ok=False,
                status="error",
                raw_input=raw,
                error_message=f"Unexpected error: {exc}",
                hint="Please check your equation syntax and try again.",
            )
        self._last_result = res

        if res.ok:
            self.banner_frame.configure(highlightbackground="#10B981")
            self.result_title.configure(text="BALANCED  [Atom, Charge & Valence Verified]", fg="#047857")
            self.result_main.configure(text=res.balanced_unicode, fg="#111827")
            self.result_sub.configure(text=f"ASCII: {res.balanced_ascii}", fg="#4B5563")
            self.status_badge.configure(text="Status: PASS")

            atom_lines = [f"{elem:<4} | L: {l:<4} | R: {r:<4} | OK" for elem, l, r in res.atom_ledger]
            atom_lines.append("-" * 34)
            lc, rc = res.charge_ledger
            atom_lines.append(f"Chg  | L: {lc:+d}   | R: {rc:+d}   | OK")
            self._set_text(self.atom_box, "\n".join(atom_lines))
        else:
            self.banner_frame.configure(highlightbackground="#EF4444")
            self.result_title.configure(text=f"REJECTED  [{res.status.upper()}]", fg="#B91C1C")
            self.result_main.configure(text=res.error_message, fg="#991B1B")
            self.result_sub.configure(text=f"Hint: {res.hint}" if res.hint else "", fg="#4B5563")
            self.status_badge.configure(text=f"Status: {res.status}")

            if res.atom_ledger:
                atom_lines = [f"{elem:<4} | L: {l:<4} | R: {r:<4}" for elem, l, r in res.atom_ledger]
                atom_lines.append(f"Chg  | L: {res.charge_ledger[0]:+d} | R: {res.charge_ledger[1]:+d}")
                self._set_text(self.atom_box, "\n".join(atom_lines))
            else:
                self._set_text(self.atom_box, "No conserved positive integer solution available.")

        if res.valence_ledger:
            v_lines = []
            for info in res.valence_ledger:
                side_tag = "L" if info.side == 1 else "R"
                coeff_tag = f"{info.coeff}x " if info.coeff > 0 else ""
                status = "PASS" if info.ok else "FAIL"
                v_lines.append(f"[{side_tag}] {status}  {coeff_tag}{info.pretty:<14} ({info.note})")
            self._set_text(self.valence_box, "\n".join(v_lines))
        else:
            self._set_text(self.valence_box, "Valence check skipped until syntax/element errors are fixed.")


def main() -> None:
    if sys.platform == "win32":
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except Exception:
            pass
    app = BalancerApp()
    app.mainloop()


if __name__ == "__main__":
    main()
