"""Metabolomics pathway enrichment helper (mummichog-like).

This is intentionally a stub until we confirm:
- whether you have mz/rt feature tables, or metabolite IDs
- what instrument and adduct assumptions are appropriate

Expected input:
- TSV/CSV with columns: feature_id, mz, rt, p_value, direction (optional)

Output:
- pathways table: pathway_id, p_value, direction

"""

from __future__ import annotations

import argparse
import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", dest="out", required=True)
    args = ap.parse_args()

    df = pd.read_csv(args.inp, sep=None, engine="python")
    # TODO: integrate with mummichog (or an alternative) once tool choice is finalized.
    # For now, fail loudly so we don't generate misleading results.
    raise SystemExit(
        "mummichog enrichment not implemented yet in this scaffold. "
        "Once we confirm your metabolomics feature format (mz/rt vs IDs), we will wire this up."
    )


if __name__ == "__main__":
    main()
