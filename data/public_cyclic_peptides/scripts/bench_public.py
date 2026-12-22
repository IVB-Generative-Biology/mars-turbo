#!/usr/bin/env python3
"""Public cyclic-peptide benchmark for MARS (reproduction package).

Reproduces the public-benchmark results of the MARS-Turbo manuscript from
the frozen inputs in ../ (516 head-to-tail cyclic peptides from
CyclicPepedia + CyBase, lengths 12-30, each cyclically rotated by a random
offset, seed 42 -- a genuine frame-recovery task).
        ../cyclicpep_public.fas           unrotated curated frame.
        ../offsets.csv                    per-sequence rotation offsets.

Variants (the manuscript's quality presets):
    Q0 : -Q 0   original MARS (reference)
    Q1 : -Q 1   safe speedups
    Q2 : -Q 2   balanced (landmark R=5; see README known limitation)
    Q3 : -Q 3   fastest

MARS parameters: -a PROT -m 0 -q 3 -P 1 -T 16, and -l computed from the data
(see choose_l below; -l 4 for the 12-30 window).  NOTE: MARS enforces, per
sequence, P*l <= floor(m/3) and q < l (mars.cc), so l is bounded by the
SHORTEST sequence, not the median: the median length (30) would allow l=6,
but l=6 would abort MARS on the 12-aa sequences.  With min length 12 the
largest valid l is 4 (P*l = 4 <= floor(12/3) = 4, and q=3 < l=4).

Protocol:
  - Timing : 3 reps per variant on the rotated input.
  - Quality: ONE MARS run per variant (deterministic), then
      * clustalo MSA of the MARS output  -> AVPD (genetic_measures),
      * direct Hamming AVPD on the ungapped MARS output stack.  Unlike a uniform-length
        library, the public set has variable lengths (12-30), so the
        direct Hamming AVPD is the mean pairwise Hamming distance over
        EQUAL-LENGTH pairs (fraction of comparable pairs reported as
        same_len_pair_frac),
      * rotation-recovery vs the known offsets (offsets.csv): k_i = rotation
        of the curated frame that equals the MARS output; perfect recovery
        up to one global frame c means k_i == c for all i.  Reported:
        rot_exact_rate (fraction with circular error 0) and rot_circvar
        (circular variance of errors; 0 = one consistent frame).
  - Baseline: clustalo directly on the rotated input (no MARS).

Resumable: appends to results/timing.csv and results/quality.csv, skips
completed cells.  --dry-run prints the planned commands without running.

Usage:
  python bench_public.py                 # full run
  python bench_public.py --dry-run       # show planned commands only
  python bench_public.py --limit 10 --only Q3 --out-dir results_smoke
                                         # 10-sequence smoke test
"""
import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
# Repository root: three levels up from data/public_cyclic_peptides/scripts/.
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def _tool(env, name, default=None):
    """External tool location: env override, then PATH, then repo default."""
    p = os.environ.get(env)
    if p:
        return p
    return shutil.which(name) or default


MARS = _tool("MARS_BIN", "mars", os.path.join(REPO_ROOT, "mars"))
CLUSTALO = _tool("CLUSTALO", "clustalo", "clustalo")
DATA_DIR = os.environ.get("BENCH_DATA", os.path.join(HERE, ".."))

ROTATED = os.path.join(DATA_DIR, "cyclicpep_public_rotated.fas")
ORIGINAL = os.path.join(DATA_DIR, "cyclicpep_public.fas")
OFFSETS = os.path.join(DATA_DIR, "offsets.csv")

Q_VAL = 3
THREADS = int(os.environ.get("BENCH_THREADS", "16"))
REPS = 3
L_CAP = 6            # never exceed the paper protocol's -l 6

VARIANTS = [("Q0", ["-Q", "0"]),
            ("Q1", ["-Q", "1"]),
            ("Q2", ["-Q", "2"]),
            ("Q3", ["-Q", "3"])]

ELAPSED = re.compile(r"Elapsed time for processing .*:\s*([\d.]+)\s*secs")
PHASE = re.compile(r"Phase times: q-gram=([\d.]+)\s*refine=([\d.]+)\s*nj\+progressive=([\d.]+)")


# ------------------------------------------------------------------ helpers
def read_fasta(path):
    order, seqs, curr, buf = [], {}, None, []
    with open(path) as fh:
        for ln in fh:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if curr is not None:
                    seqs[curr] = "".join(buf)
                curr = ln[1:]
                order.append(curr)
                buf = []
            else:
                buf.append(ln)
    if curr is not None:
        seqs[curr] = "".join(buf)
    return order, seqs


def write_fasta(path, order, seqs):
    with open(path, "w") as fh:
        for sid in order:
            fh.write(">%s\n%s\n" % (sid, seqs[sid]))


def choose_l(min_len, q=Q_VAL, cap=L_CAP):
    """Largest valid block length: MARS requires q < l and P*l <= floor(m/3)
    for EVERY sequence (mars.cc), so the minimum sequence length binds."""
    l = min(cap, min_len // 3)
    if l <= q:
        sys.exit("ERROR: no valid -l for min length %d with q=%d "
                 "(need l > q and l <= min_len/3; sequences shorter than "
                 "%d aa cannot be run with q=%d)" % (min_len, q, 3 * (q + 1), q))
    return l


def run_mars_once(out, extra_args, inp, l):
    cmd = [MARS, "-a", "PROT", "-m", "0", "-q", str(Q_VAL), "-l", str(l),
           "-P", "1", "-T", str(THREADS)] + extra_args + ["-i", inp, "-o", out]
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.time() - t0
    if r.returncode != 0:
        return None, "MARS failed (code %d): %s" % (r.returncode,
                                                    (r.stderr or r.stdout)[-400:])
    err = r.stdout + r.stderr
    el_m = ELAPSED.search(err)
    el = float(el_m.group(1)) if el_m else wall
    ph = PHASE.search(err)
    tq, tr, tp = (float(ph.group(i)) for i in (1, 2, 3)) if ph else \
                 (float("nan"),) * 3
    return (el, tq, tr, tp), None


def run_clustalo(inp, out):
    cmd = [CLUSTALO, "-i", inp, "--outfmt=fasta", "-o", out,
           "--threads=%d" % THREADS, "--force"]
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit("clustalo failed: %s" % r.stderr[:300])
    return time.time() - t0


def avpd_clustalo(aln_path):
    import genetic_measures as gm
    order, seqs = read_fasta(aln_path)
    M = gm.to_matrix(order, seqs)
    return len(order), M.shape[1], gm.avpd_pairdiff(M)


def avpd_hamming_equal_len(order, seqs):
    """Mean pairwise Hamming distance over EQUAL-LENGTH pairs (the public set
    has variable lengths, unlike a uniform-length stack)."""
    by_len = {}
    for sid in order:
        by_len.setdefault(len(seqs[sid]), []).append(sid)
    tot, cnt, pairs_all, pairs_eq = 0.0, 0, 0, 0
    for sid_i in range(len(order)):
        a = seqs[order[sid_i]]
        for sid_j in range(sid_i + 1, len(order)):
            b = seqs[order[sid_j]]
            pairs_all += 1
            if len(a) == len(b):
                pairs_eq += 1
                tot += sum(1 for x, y in zip(a, b) if x != y)
                cnt += 1
    avpd = tot / cnt if cnt else float("nan")
    frac = pairs_eq / pairs_all if pairs_all else float("nan")
    return avpd, frac, cnt


def rotation_recovery(order, out_seqs, orig_seqs):
    """k_i = rotation of the curated frame equal to the MARS output; the
    circular mode c is the global frame; errors are (k_i - c) mod L."""
    ks = []
    for sid in order:
        o, u = orig_seqs.get(sid), out_seqs.get(sid)
        if o is None or u is None or len(o) != len(u):
            continue
        L = len(o)
        k = next((i for i in range(L) if o[i:] + o[:i] == u), None)
        if k is not None:
            ks.append((k, L))
    if not ks:
        return float("nan"), float("nan"), 0
    c = Counter(k for k, _ in ks).most_common(1)[0][0]
    errs = [(k - c) % L for k, L in ks]
    exact = sum(1 for e in errs if e == 0) / len(errs)
    # circular variance of errors as angles
    sx = sy = 0.0
    for e, (k, L) in zip(errs, ks):
        ang = 2 * math.pi * e / L
        sx += math.cos(ang)
        sy += math.sin(ang)
    R = math.hypot(sx, sy) / len(errs)
    return exact, 1.0 - R, len(errs)


def load_seen(path, keyfields):
    seen = set()
    if os.path.exists(path):
        with open(path) as fh:
            for row in csv.DictReader(fh):
                seen.add(tuple(row[k] for k in keyfields))
    return seen


# --------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true",
                    help="print planned commands, execute nothing")
    ap.add_argument("--only", help="run a single variant (e.g. --only Q3)")
    ap.add_argument("--limit", type=int,
                    help="use only the first N sequences (smoke test)")
    ap.add_argument("--out-dir", default=os.path.join(os.getcwd(), "results"),
                    help="output directory (default: ./results in the working directory)")
    ap.add_argument("--reps", type=int, default=REPS)
    ap.add_argument("--l", type=int, default=None,
                    help="override block length (default: computed from data)")
    args = ap.parse_args()

    for p, what in [(MARS, "MARS binary"), (CLUSTALO, "clustalo"),
                    (ROTATED, "rotated input"), (ORIGINAL, "curated input"),
                    (OFFSETS, "offsets CSV")]:
        if not (os.path.exists(p) or shutil.which(p)):
            sys.exit("%s not found: %s (set MARS_BIN / CLUSTALO or put it on PATH)"
                     % (what, p))

    order, seqs = read_fasta(ROTATED)
    orig_order, orig_seqs = read_fasta(ORIGINAL)
    offsets = {r["seq_id"]: int(r["offset"])
               for r in csv.DictReader(open(OFFSETS))}

    if args.limit:
        order = order[: args.limit]
        seqs = {s: seqs[s] for s in order}
    if set(order) != set(offsets.keys()) and not args.limit:
        sys.exit("offsets.csv does not cover every input sequence")

    lens = [len(seqs[s]) for s in order]
    min_len, med_len = min(lens), sorted(lens)[len(lens) // 2]
    l_val = args.l or choose_l(min_len)
    print("=== public cyclic-peptide benchmark ===")
    print("input: %s   n=%d  len min/median/max = %d/%d/%d"
          % (ROTATED, len(order), min_len, med_len, max(lens)))
    print("-l = %d  (MARS requires q < l and P*l <= floor(m/3) per sequence;"
          " min length %d binds; median %d would allow %d)"
          % (l_val, min_len, med_len, min(L_CAP, med_len // 3)))

    out_dir = args.out_dir
    os.makedirs(out_dir, exist_ok=True)
    timing_csv = os.path.join(out_dir, "timing.csv")
    quality_csv = os.path.join(out_dir, "quality.csv")

    variants = VARIANTS if not args.only else \
        [v for v in VARIANTS if v[0] == args.only]
    if not variants:
        sys.exit("unknown variant: %s" % args.only)

    inp = os.path.join(out_dir, "input.fas")
    write_fasta(inp, order, seqs)
    if args.dry_run:
        print("\n[dry-run] planned commands:")
        print("  baseline: %s -i %s --outfmt=fasta --threads=%d"
              % (CLUSTALO, inp, THREADS))
        for name, extra in variants:
            for rep in range(1, args.reps + 1):
                print("  %s rep %d: %s -a PROT -m 0 -q %d -l %d -P 1 -T %d %s "
                      "-i %s -o %s/%s.fasta"
                      % (name, rep, MARS, Q_VAL, l_val, THREADS,
                         " ".join(extra), inp, out_dir, name))
            print("  %s quality: clustalo on %s/%s.fasta -> AVPD + Hamming + "
                  "rotation recovery" % (name, out_dir, name))
        print("\n[dry-run] nothing executed (only %s was written)." % inp)
        return

    t_seen = load_seen(timing_csv, ["variant", "rep"])
    q_seen = load_seen(quality_csv, ["variant"])
    t_existed = os.path.exists(timing_csv)
    q_existed = os.path.exists(quality_csv)
    tf = open(timing_csv, "a", newline="")
    tw = csv.writer(tf)
    if not t_existed:
        tw.writerow(["variant", "rep", "elapsed", "qgram", "refine", "tree_prog"])
    qf = open(quality_csv, "a", newline="")
    qw = csv.writer(qf)
    if not q_existed:
        qw.writerow(["variant", "n", "msa_L", "AVPD_clustalo", "AVPD_hamming",
                     "same_len_pair_frac", "rot_exact_rate", "rot_circvar",
                     "clustalo_time"])

    # ---- baseline (no MARS): clustalo directly on the rotated input ----
    if ("baseline",) not in q_seen:
        aln = os.path.join(out_dir, "baseline.aln.fa")
        ct = run_clustalo(inp, aln)
        n_c, L_c, avpd_c = avpd_clustalo(aln)
        avpd_h, frac, cnt = avpd_hamming_equal_len(order, seqs)
        qw.writerow(["baseline", n_c, L_c, "%.4f" % avpd_c, "%.4f" % avpd_h,
                     "%.4f" % frac, "", "", "%.1f" % ct])
        qf.flush()
        print("[baseline] clustalo AVPD=%.4f  hamming=%.4f (eq-len pairs: %d)"
              % (avpd_c, avpd_h, cnt))

    # ---- variants: fast first, Q0 (slowest) last ----
    vlist = [v for v in variants if v[0] != "Q0"] + \
            [v for v in variants if v[0] == "Q0"]
    for name, extra in vlist:
        out = os.path.join(out_dir, name + ".fasta")

        # timing: reps on the rotated input
        for rep in range(1, args.reps + 1):
            if (name, str(rep)) in t_seen:
                continue
            res, err = run_mars_once(out, extra, inp, l_val)
            if err:
                print("[%s rep %d] %s" % (name, rep, err))
                tw.writerow([name, rep, "ERROR", "nan", "nan", "nan"])
            else:
                el, tq, tr, tp = res
                tw.writerow([name, rep, "%.4f" % el, "%.4f" % tq,
                             "%.4f" % tr, "%.4f" % tp])
                print("[%s rep %d] %.2fs (qgram=%.3f refine=%.3f tree+prog=%.3f)"
                      % (name, rep, el, tq, tr, tp))
            tf.flush()

        # quality: one MARS run + clustalo + Hamming + rotation recovery
        if (name,) in q_seen:
            continue
        res, err = run_mars_once(out, extra, inp, l_val)
        if err:
            print("[%s quality] %s" % (name, err))
            qw.writerow([name, "", "", "ERROR", "", "", "", "", ""])
            qf.flush()
            continue
        aln = os.path.join(out_dir, name + ".aln.fa")
        ct = run_clustalo(out, aln)
        n_c, L_c, avpd_c = avpd_clustalo(aln)
        o_order, o_seqs = read_fasta(out)
        avpd_h, frac, cnt = avpd_hamming_equal_len(o_order, o_seqs)
        exact, cvar, n_rot = rotation_recovery(o_order, o_seqs, orig_seqs)
        qw.writerow([name, n_c, L_c, "%.4f" % avpd_c, "%.4f" % avpd_h,
                     "%.4f" % frac, "%.4f" % exact, "%.4f" % cvar, "%.1f" % ct])
        qf.flush()
        print("[%s] clustalo AVPD=%.4f  hamming=%.4f  rot_exact=%.4f "
              "rot_circvar=%.4f (n_rot=%d)"
              % (name, avpd_c, avpd_h, exact, cvar, n_rot))

    tf.close()
    qf.close()
    print("\n=== done ===")
    print("timing : %s" % timing_csv)
    print("quality: %s" % quality_csv)


if __name__ == "__main__":
    main()
