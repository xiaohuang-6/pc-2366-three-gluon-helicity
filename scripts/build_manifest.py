#!/usr/bin/env python3
"""Build deterministic SHA-256 manifest.json for PC-2366 repository."""
import hashlib
import json
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", ""):
    sys.stderr.write("ERROR: Optimized Python execution (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)


def main():
    files = {}
    for root, dirs, fns in os.walk("."):
        dirs[:] = sorted(d for d in dirs if d not in (".git", "build", "__pycache__"))
        for fn in sorted(fns):
            if fn in ("manifest.json", ".DS_Store") or fn.endswith(".pyc"):
                continue
            rel = os.path.normpath(os.path.join(root, fn)).replace("\\", "/")
            h = hashlib.sha256(open(rel, "rb").read()).hexdigest()
            files[rel] = h
    man = {"problem": "PC-2366", "id": "PC-002366", "file_count": len(files), "files": files}
    with open("manifest.json", "w") as f:
        json.dump(man, f, indent=2, sort_keys=True)
    print(f"MANIFEST_BUILT: {len(files)} files")


if __name__ == "__main__":
    main()
