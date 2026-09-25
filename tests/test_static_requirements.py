from pathlib import Path
import re

root = Path(__file__).resolve().parents[1]
files = [p for p in (root / "R").rglob("*.R") if p.name != "12_final_QC.R"]
text = "\n".join(p.read_text(encoding="utf-8") for p in files)
checks = {
    "old_2602_constant": not re.search(r"\b2602\b", text),
    "old_clr_inferential_or": not re.search(r"clarithromycin.*odds ratio|CLR.*odds ratio", text, re.I),
    "egger_begg_trimfill_calls": not re.search(r"\b(regtest|ranktest|trimfill)\s*\(", text, re.I),
    "unsupported_prespecified": "prespecified" not in text.lower(),
    "glmm_continuity_correction": not re.search(r"glmer[^\n]*(add\s*=|0\.5)", text, re.I),
    "one_minus_r_susceptible": not re.search(r"1\s*-\s*R[^\n]*suscept", text, re.I),
}
failed = [k for k, ok in checks.items() if not ok]
for key, ok in checks.items():
    print(f"{'PASS' if ok else 'FAIL'}\t{key}")
if failed:
    raise SystemExit("Static requirements failed: " + ", ".join(failed))
