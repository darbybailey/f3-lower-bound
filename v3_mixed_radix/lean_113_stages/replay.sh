#!/usr/bin/env bash
set -euo pipefail
pkg=$(cd "$(dirname "$0")" && pwd)
math=$(cd "${1:?Pass the path to the initialized mathlib checkout}" && pwd)
cd "$math"
lake env bash -euo pipefail -s -- "$pkg" <<'INNER'
pkg=$1
test "$(lean --short-version)" = 4.33.1
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
mkdir -p "$out/OMAStatements"
export LEAN_PATH="$out:${LEAN_PATH:-}"
compile() {
  echo "[lean] $1"
  lean --root="$pkg" -o "$out/$1.olean" "$pkg/$1.lean"
}
compile OMAStatements/S_erdos_169
for name in DigitEnergy MixedBlock Counts Bounds Windows TableDefs TableDP{0..7} Table Leaf Partition Harmonic WitnessMass SeedSplit FastSeed SeedPart{5..7} FastPart{0..7} FastSeedValue StageValues{0..7} StageValues CertifiedTotal F3MixedRadix16 F3BridgeFromWitness F3BridgeOMA; do
  compile "$name"
done
INNER
