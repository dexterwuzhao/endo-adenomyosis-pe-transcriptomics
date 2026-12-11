import os
#!/usr/bin/env python3
"""
01_download_E_MTAB_14039.py (v2 - 8-chunk HTTP Range accelerated)
Downloads verified Secretory snRNA-seq libraries from E-MTAB-14039 (HECA, Mareckova et al. Nat Genet 2024).
Default --mode balanced downloads ALL 6 Normal secretory snRNA-seq donors + 8 cycle-phase-matched Endometriosis donors (~650 MB total).
"""
import argparse, csv, os, sys, tarfile

PROJ = os.environ.get("ENDO_PE_PROJ", ".")
MANIFEST = f"{PROJ}/data/raw/E-MTAB-14039_secretory_snRNA_manifest.csv"
OUT_DIR = f"{PROJ}/data/raw/E-MTAB-14039"
sys.path.insert(0, f"{PROJ}/scripts")
from fast_range_dl import download_chunked

# Balanced 14-donor core: ALL 6 Normal + 8 cycle-subphase-matched Endometriosis (hormone-free, snRNA-seq)
BALANCED_DONORS = {
    # All 6 Normal secretory snRNA-seq donors
    "FX1097", # Secretory Early
    "FX9011", # Secretory Mid
    "FX1106", # Secretory Mid
    "FX1130", # Secretory
    "FX9008", # Secretory
    "FX0052", # Secretory
    # 8 Cycle-subphase-matched Endometriosis secretory snRNA-seq donors
    "FX1223", # Secretory Early (15.6 MB)
    "FX1158", # Secretory Early (23.5 MB)
    "EX0789", # Secretory Mid   (39.4 MB)
    "FX1100", # Secretory Mid   (44.6 MB)
    "FX9022", # Secretory Mid   (50.5 MB)
    "FX1205", # Secretory       ( 9.5 MB - already verified!)
    "FX1141", # Secretory       (17.2 MB)
    "EX0277", # Secretory       (58.4 MB)
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["balanced", "all"], default="balanced")
    ap.add_argument("--chunks", type=int, default=8)
    args = ap.parse_args()

    with open(MANIFEST) as f:
        rows = list(csv.DictReader(f))
    if args.mode == "balanced":
        rows = [r for r in rows if r["donor_id"] in BALANCED_DONORS]

    rows.sort(key=lambda r: int(r["size_bytes"]))
    tot_mb = sum(int(r["size_bytes"]) for r in rows) / 1e6
    print(f"=== Downloading {len(rows)} E-MTAB-14039 secretory snRNA-seq donors ({tot_mb:.1f} MB, mode={args.mode}) ===", flush=True)

    ok = 0
    for i, r in enumerate(rows, 1):
        fname = r["file_name"]
        expected = int(r["size_bytes"])
        dst = os.path.join(OUT_DIR, fname)
        url = f"http://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/039/E-MTAB-14039/Files/{fname}"
        print(f"[{i}/{len(rows)}] {r['disease']:13s} | {r['cycle_stage_fine']:15s} | {fname} ({expected/1e6:.1f} MB)", flush=True)
        try:
            download_chunked(url, dst, chunks=args.chunks, expected_size=expected)
            with tarfile.open(dst, "r:gz") as tf:
                _ = tf.getnames()[:3]
            ok += 1
        except Exception as e:
            print(f"  ERROR on {fname}: {e}", flush=True)
    print(f"=== Finished: {ok}/{len(rows)} verified OK ===", flush=True)
    sys.exit(0 if ok == len(rows) else 1)


if __name__ == "__main__":
    main()
