#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_pc2366_$$"
mkdir -p "$MPLCONFIGDIR"
trap 'rm -rf "$MPLCONFIGDIR"' EXIT

# Check literal exit 2 refusal of optimized Python modes
set +e
python3 -O scripts/prove_theorem_1.py >/dev/null 2>&1
rc_o=$?
PYTHONOPTIMIZE=1 python3 scripts/prove_theorem_1.py >/dev/null 2>&1
rc_env=$?
set -e
if [ "$rc_o" -ne 2 ] || [ "$rc_env" -ne 2 ]; then
  echo "FAIL: Expected literal exit 2 for -O ($rc_o) and PYTHONOPTIMIZE=1 ($rc_env)" >&2
  exit 1
fi
echo "REFUSAL_OK: -O=$rc_o PYTHONOPTIMIZE=1=$rc_env"

# Build & run zero-warning ISO C++17 cross-check
mkdir -p build data figures
if [ "${SKIP_CPP_RUN:-0}" != "1" ]; then
  g++ -std=c++17 -O2 -Wall -Wextra -Werror -o build/crosscheck src/crosscheck.cpp
  ./build/crosscheck full > data/cpp_results.json
  echo "CPP_OK: bytes=$(wc -c < data/cpp_results.json)"
fi

# Run all theorem, audit, figure, tamper, and hygiene scripts (zero bytecode)
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/audit_literature.py
python3 -B scripts/make_figures.py
python3 -B scripts/tamper_tests.py
python3 -B scripts/check_md_hygiene.py

# Verify SHA-256 manifest if present
if [ -f manifest.json ]; then
  python3 -B - <<'EOF'
import hashlib, json, sys
man = json.load(open("manifest.json"))
for rel, exp in sorted(man["files"].items()):
    got = hashlib.sha256(open(rel, "rb").read()).hexdigest()
    if got != exp:
        sys.stderr.write(f"MANIFEST MISMATCH: {rel} got={got} exp={exp}\n")
        sys.exit(1)
print(f"MANIFEST_OK: {len(man['files'])} files verified")
EOF
fi
echo "VERIFY_ALL_PASS"
