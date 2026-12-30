#!/usr/bin/env python3
"""Markdown, math-delimiter, header, and leak hygiene validator for PC-2366."""
import os
import re
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

LEAK_PATTERNS = [
    r"/global/homes/",
    r"/pscratch/sd/",
    r"answer_keys",
    r"CANARY GUID",
    r"sk-[A-Za-z0-9]{20,}",
    r"ghp_[A-Za-z0-9]{20,}",
    r"github_pat_[A-Za-z0-9_]{20,}",
]


def check_math_and_md(path, text):
    errs = []
    # Strip fenced code blocks and inline code spans before math delimiter check
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped_nc = re.sub(r"`[^`\n]+`", "", stripped)
    # Check > ```math
    if re.search(r"^\s*>\s*```math", text, flags=re.M):
        errs.append(f"{path}: contains '> ```math'")
    # Check nested ### or ####
    if re.search(r"^[ \t]+###\s", text, flags=re.M):
        errs.append(f"{path}: contains indented '### '")
    if re.search(r"^####\s", text, flags=re.M):
        errs.append(f"{path}: contains '#### '")
    # Count $$ (must be even)
    dd = len(re.findall(r"(?<!\\)\$\$", stripped_nc))
    if dd % 2 != 0:
        errs.append(f"{path}: unbalanced $$ ({dd})")
    # Remove $$ blocks then check single unescaped $
    no_dd = re.sub(r"(?<!\\)\$\$.*?(?<!\\)\$\$", "", stripped_nc, flags=re.S)
    singles = len(re.findall(r"(?<!\\)\$", no_dd))
    if singles % 2 != 0:
        errs.append(f"{path}: unbalanced $ ({singles})")
    return errs


def main():
    errs = []
    leak_hits = 0
    pyc_count = 0
    for root, dirs, files in os.walk("."):
        if ".git" in dirs:
            dirs.remove(".git")
        for fn in files:
            p = os.path.join(root, fn)
            if fn.endswith(".pyc") or "__pycache__" in p:
                pyc_count += 1
            if fn.endswith((".md", ".py", ".cpp", ".sh", ".json", ".jsonl")):
                txt = open(p, errors="replace").read()
                for pat in LEAK_PATTERNS:
                    if fn == "check_md_hygiene.py":
                        continue
                    if re.search(pat, txt):
                        leak_hits += 1
                        errs.append(f"LEAK {pat} in {p}")
                if fn.endswith(".md"):
                    errs.extend(check_math_and_md(p, txt))
    # Optional issue draft check via CLI arg
    if len(sys.argv) > 1:
        ip = sys.argv[1]
        itxt = open(ip).read()
        errs.extend(check_math_and_md(ip, itxt))
        headers = re.findall(r"^### [^\n]+", itxt, flags=re.M)
        print(f"ISSUE_HEADERS={len(headers)}")
        if len(headers) != 18:
            errs.append(f"{ip}: expected 18 '### ' headers, got {len(headers)}")
    print(f"PYC_COUNT={pyc_count} LEAK_HITS={leak_hits} MD_ERRS={len(errs)}")
    for e in errs:
        print("  ERR:", e)
    sys.exit(1 if (errs or pyc_count or leak_hits) else 0)


if __name__ == "__main__":
    main()
