from pathlib import Path

root = Path(__file__).resolve().parents[1]
files = list((root / "R").rglob("*.R")) + [root / "run_analysis.R"]

def strip_r(text: str) -> str:
    out = []
    quote = None
    escaped = False
    comment = False
    for ch in text:
        if comment:
            if ch == "\n":
                comment = False
                out.append(ch)
            continue
        if quote:
            if escaped:
                escaped = False
            elif ch == "\\":
                escaped = True
            elif ch == quote:
                quote = None
            continue
        if ch in ("'", '"', '`'):
            quote = ch
        elif ch == "#":
            comment = True
        else:
            out.append(ch)
    if quote:
        raise AssertionError("Unclosed string or backtick-delimited identifier")
    return "".join(out)

for path in files:
    code = strip_r(path.read_text(encoding="utf-8"))
    stack = []
    pairs = {')': '(', ']': '[', '}': '{'}
    for pos, ch in enumerate(code):
        if ch in "([{":
            stack.append((ch, pos))
        elif ch in ")]}":
            assert stack and stack[-1][0] == pairs[ch], f"{path}: delimiter mismatch at {pos}"
            stack.pop()
    assert not stack, f"{path}: unclosed delimiters {stack[-5:]}"
print(f"PASS: lexical delimiter/quote check for {len(files)} R files")
