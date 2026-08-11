#!/usr/bin/env python3
"""
Benchmark stage 2 — add an external reference energy to every pair.

Reference implementation: ViennaRNA `duplexfold` (the RNAduplex algorithm),
which solves the same problem MHV's `duplexMFE` solves: minimum free energy of
an intermolecular RNA duplex with stacks, bulges and internal loops over Turner
parameters. Agreement between two independent implementations of the same
published model is the strongest correctness check available without wet-lab
calorimetry.

ViennaRNA is NOT a dependency of MHV. It is not bundled, not imported by the
tool, and not needed to build or run it — the entire thermodynamic engine in
src/core is original. ViennaRNA is used here the way a calibrated standard is
used to check an instrument.

Licence: the ViennaRNA Package permits research, educational and commercial use
and modification, provided the package and derived works are not redistributed
for a fee beyond media costs and proper credit is given to the authors and the
Institute for Theoretical Chemistry, University of Vienna. This script only
imports a locally installed copy; nothing from ViennaRNA is redistributed here.
Cite: Lorenz R, Bernhart SH, Höner zu Siederdissen C, et al. ViennaRNA Package
2.0. Algorithms Mol Biol. 2011;6:26.

If ViennaRNA is not installed the script exits cleanly and the report is
generated without the external comparison.
"""
import json
import sys
import pathlib

STAGE1 = pathlib.Path("bench/results/stage1.json")
STAGE2 = pathlib.Path("bench/results/stage2.json")

try:
    import RNA
except ImportError:
    print("ViennaRNA not installed - skipping external reference "
          "(pip install ViennaRNA)")
    data = json.loads(STAGE1.read_text())
    data["vienna"] = None
    STAGE2.write_text(json.dumps(data))
    sys.exit(0)

data = json.loads(STAGE1.read_text())
print(f"ViennaRNA {RNA.__version__}: scoring {len(data['pairs'])} pairs")

md = RNA.md()
md.temperature = 37.0

ref = []
for i, p in enumerate(data["pairs"]):
    mir = p["mirnaSeq"].replace("T", "U")
    win = p["window"].replace("T", "U")
    try:
        d = RNA.duplexfold(mir, win)
        ref.append({"id": p["id"], "dG": round(d.energy, 2), "structure": d.structure})
    except Exception as exc:                                    # noqa: BLE001
        ref.append({"id": p["id"], "dG": None, "error": str(exc)})
    if (i + 1) % 100 == 0:
        print(f"  {i + 1}/{len(data['pairs'])}")

data["vienna"] = {
    "version": RNA.__version__,
    "tool": "RNA.duplexfold (RNAduplex algorithm)",
    "temperature_C": 37.0,
    "reference": ref,
}
STAGE2.write_text(json.dumps(data))
print(f"wrote {STAGE2}")
