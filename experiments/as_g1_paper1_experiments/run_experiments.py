#!/usr/bin/env python3
"""
Run G+Smo numerical experiments (Exp A-D) for CAMWA-D-26-01247 using
build_release/bin/as_g1_approx_error_experiments and save structured CSV logs.
"""
import csv
import pathlib
import subprocess
import sys
import time

BIN = "/home/fhasanova/gismo/build_release/bin/as_g1_approx_error_experiments"
OUT_DIR = pathlib.Path("/home/fhasanova/gismo/experiments/as_g1_paper1_experiments")
OUT_DIR.mkdir(parents=True, exist_ok=True)
CSV_PATH = OUT_DIR / "results.csv"
LOG_PATH = OUT_DIR / "run.log"


def run_case(args, log_fh):
    cmd = [BIN, "--csv", str(CSV_PATH)] + [str(a) for a in args]
    msg = ">>> " + " ".join(cmd)
    print(msg, flush=True)
    log_fh.write(msg + "\n")
    t0 = time.time()
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    dt = time.time() - t0
    log_fh.write(proc.stdout + f"[exit={proc.returncode}, elapsed={dt:.2f}s]\n\n")
    log_fh.flush()
    if proc.returncode != 0:
        print(f"  !! FAILED (exit={proc.returncode}, {dt:.2f}s): {proc.stdout[-400:]}", flush=True)
    else:
        print(f"  OK ({dt:.2f}s)", flush=True)
    return proc.returncode


def main():
    if CSV_PATH.exists():
        CSV_PATH.unlink()

    with open(LOG_PATH, "w") as log_fh:
        # ------------------------------------------------------------------
        # Exp 0: Sanity reproduction check (affine Omega_0 & curved 2-patch)
        # ------------------------------------------------------------------
        run_case(["-f", "two_patch_distorted", "--delta", "0.0", "--label", "SANITY_Omega0",
                  "--mode", "all", "--exact", "poly", "-p", 3, "-m", 0, "-r", 1], log_fh)
        run_case(["-f", "domain2d/2patch/2_patch_rectangle_non_bilinear.xml", "--label", "SANITY_2patch_curved_p6",
                  "--mode", "all", "--exact", "poly", "-p", 6, "-m", 0, "-r", 1], log_fh)

        # ------------------------------------------------------------------
        # Exp A: p-robustness & k-independence for fixed finite regularity s
        #        on curved non-bilinear geometries (2-patch & 11-patch blob)
        # ------------------------------------------------------------------
        for geom, label, freq, rmax_hi in [
            ("domain2d/2patch/2_patch_rectangle_non_bilinear.xml", "ExpA_2patch_curved", "0.2", 3),
            ("domain2d/2patch/blob_geometry_non_bilinear.xml",     "ExpA_blob_curved",   "0.15", 2),
        ]:
            # p-robustness sweep with k = p - 2
            for p in [3, 4, 5, 6, 7]:
                rmax = rmax_hi if p <= 5 else min(rmax_hi, 2)
                for ex in ["r25", "r35", "sincos"]:
                    mode = "all" if ex == "sincos" else "h2proj"
                    args = ["-f", geom, "--label", label, "--mode", mode, "--exact", ex,
                            "-a", freq, "-p", p, "-m", 1, "-r", rmax]
                    if ex in ("r25", "r35"):
                        args.append("--singVertex")
                    run_case(args, log_fh)
                # Also run pi_as on r25 and r35 for p <= 6
                if p <= 6:
                    for ex in ["r25", "r35"]:
                        run_case(["-f", geom, "--label", label, "--mode", "pi_as", "--exact", ex,
                                  "--singVertex", "-p", p, "-m", 1, "-r", rmax], log_fh)

            # k-independence comparison: k = 1 vs k = p - 2 for p = 5, 6
            for p in [5, 6]:
                for k in [1, p - 2]:
                    for ex in ["r25", "sincos"]:
                        run_case(["-f", geom, "--label", label + "_ksweep", "--mode", "h2proj",
                                  "--exact", ex, "--singVertex", "-a", freq,
                                  "-p", p, "-k", k, "-m", 1, "-r", 2], log_fh)
                        run_case(["-f", geom, "--label", label + "_ksweep", "--mode", "pi_as",
                                  "--exact", ex, "--singVertex", "-a", freq,
                                  "-p", p, "-k", k, "-m", 1, "-r", 2], log_fh)

        # ------------------------------------------------------------------
        # Exp B: First biharmonic PDE with homogeneous H_0^2(Omega) BCs
        #        (Corollaries 8 & 9) on curved 11-patch domains
        # ------------------------------------------------------------------
        for geom, label in [
            ("domain2d/2patch/blob_geometry_non_bilinear.xml",        "ExpB_blob_H02"),
            ("domain2d/2patch/weirdo_multivalence_non_bilinear.xml",  "ExpB_weirdo_H02"),
        ]:
            for p in [3, 4, 5, 6]:
                rmax = 3 if p <= 4 else 2
                run_case(["-f", geom, "--label", label, "--mode", "all",
                          "--exact", "sin_bubble", "--homo", "-p", p, "-m", 1, "-r", rmax], log_fh)

        # ------------------------------------------------------------------
        # Exp C: Gluing-data & distortion dependence on Omega_delta
        #        (Definition 5), h_Z = 1/8 <= 1/(p+1) for p = 3..7
        # ------------------------------------------------------------------
        for delta in ["0.00", "0.25", "0.45", "0.55"]:
            label = f"ExpC_Omega_d{delta}"
            for p in [3, 4, 5, 6, 7]:
                # Note: ref=1 gives h_Z = 1/8 for p=3 (starts at 1/4) and ref=2 for p>=4 (starts at 1/2)
                # Run ref=1..2 so we can pick the exact h_Z = 1/8 row in post-processing!
                for ex in ["sincos", "r25"]:
                    mode = "all" if ex == "sincos" else "h2proj"
                    args = ["-f", "two_patch_distorted", "--delta", delta, "--label", label,
                            "--mode", mode, "--exact", ex, "-a", "1.0",
                            "-p", p, "-m", 1, "-r", 3]
                    if ex == "r25":
                        args += ["--x0", "0.0", "--y0", "0.0"]
                    run_case(args, log_fh)
                run_case(["-f", "two_patch_distorted", "--delta", delta, "--label", label,
                          "--mode", "pi_as", "--exact", "r25", "--x0", "0.0", "--y0", "0.0",
                          "-p", p, "-m", 1, "-r", 3], log_fh)

        # ------------------------------------------------------------------
        # Exp D: Non-bilinear extraordinary & high-valence interior vertices
        # ------------------------------------------------------------------
        for geom, label, freq in [
            ("domain2d/2patch/4_patch_3_valence_not_bilinear.xml",       "ExpD_v3_curved",      "0.2"),
            ("domain2d/2patch/6_patch_4_valence_each_not_bilinear.xml",  "ExpD_v4_curved",      "0.2"),
            ("domain2d/2patch/5_patch_5_valence_not_bilinear.xml",       "ExpD_v5_curved",      "0.2"),
            ("domain2d/2patch/6_patch_6_valence_not_bilinear.xml",       "ExpD_v6_curved",      "0.2"),
            ("domain2d/2patch/weirdo_multivalence_non_bilinear.xml",     "ExpD_weirdo_curved",  "0.18"),
        ]:
            for p in [3, 4, 5, 6]:
                for ex in ["sincos", "r25"]:
                    args = ["-f", geom, "--label", label, "--mode", "all",
                            "--exact", ex, "-a", freq, "-p", p, "-m", 1, "-r", 2]
                    if ex == "r25":
                        args.append("--singVertex")
                    run_case(args, log_fh)

    print(f"DONE! CSV written to {CSV_PATH}, log written to {LOG_PATH}", flush=True)


if __name__ == "__main__":
    main()
