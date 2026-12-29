#!/bin/sh
set -eu
cd "$(dirname "$0")"
shasum -a 256 -c audited.sha256
for file in frontier paulis certificates physical operators adversarial
do
    python3 -B -u "$file.py" > "$file.log"
    cat "$file.log"
done
export PATH="$HOME/.elan/bin:$PATH"
src=../05_lean4_golden_thompson/lean_gt
copy=$(mktemp -d ./lean_rebuild.XXXXXX)
cp -R "$src"/GT "$src"/*.lean "$src"/lean-toolchain "$src"/lakefile.toml "$src"/lake-manifest.json "$copy"/
(
    cd "$copy"
    lean --version
    lake --version
    lake build
    lake env lean Audit.lean
) > lean_build.log 2>&1
test "$(grep -c 'does not depend on any axioms' lean_build.log)" = 23
test "$(grep -c 'depends on axioms' lean_build.log)" = 50
test "$(grep -c 'depends on axioms: \[propext\]$' lean_build.log)" = 12
test "$(grep -c 'depends on axioms: \[propext, Quot.sound\]$' lean_build.log)" = 2
test "$(grep -c 'depends on axioms: \[propext, Classical.choice, Quot.sound\]$' lean_build.log)" = 36
shasum -a 256 -c audited.sha256
echo "Independent replay complete. Build copy in $copy"
