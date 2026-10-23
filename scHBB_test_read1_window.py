## Sweep the read 1 SLIDINGWINDOW window size and run the full pipeline once per setting.
##
## For each window size N, a sub-folder <outdir>/S<N>/ is created with read 1 and read 2
## symlinked in as <name>_S<N>.fastq, so every output the pipeline derives from the read
## file names (trimmed reads, UMI consolidation, SAM, genotype/allele tables, figures)
## lands in that sub-folder carrying the _S<N> suffix.
##
## read1_pars is hard-coded inside scHBB_pipeline.run_pipeline(), so the pipeline's run_QC
## is wrapped to swap in SLIDINGWINDOW:<N>:<quality>; everything else in read1_pars
## (CROP, MINLEN) and all of read 2's settings stay exactly as in scHBB_pipeline.py.
##
## Usage (same inputs as scHBB_pipeline.py, plus the sweep options):
## python3 scHBB_test_read1_window.py -r1 R1.fastq -r2 R2.fastq -g ref.fa -bc bc.csv \
##     -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -tp 132:140 -c 137 \
##     [-w 1 2 3 4 5 6] [-q 30] [-o OUTDIR]

import os
import re
import argparse
import traceback

import scHBB_pipeline
from scHBB_reads_QC import run_QC


def count_fastq_reads(fastq):
    with open(fastq) as f:
        return sum(1 for _ in f) // 4


def link_read(src, folder, suffix):
    base, ext = os.path.splitext(os.path.basename(src))
    dst = os.path.join(folder, base + suffix + ext)
    if not os.path.lexists(dst):
        os.symlink(os.path.abspath(src), dst)
    return dst


def run_one(window, opts, outdir):
    suffix = "_S{}".format(window)
    folder = os.path.join(outdir, "S{}".format(window))
    os.makedirs(folder, exist_ok=True)

    read1 = link_read(opts.read1, folder, suffix)
    read2 = link_read(opts.read2, folder, suffix)

    trimmed = {}

    def run_QC_with_window(r1, read1_pars, r2, adaptor, read2_pars):
        read1_pars = re.sub(r"SLIDINGWINDOW:\d+:\d+",
                            "SLIDINGWINDOW:{}:{}".format(window, opts.quality), read1_pars)
        print("[scHBB window test] read1_pars = {}".format(read1_pars))
        trimmed["read1"], trimmed["read2"] = run_QC(r1, read1_pars, r2, adaptor, read2_pars)
        return trimmed["read1"], trimmed["read2"]

    scHBB_pipeline.run_QC = run_QC_with_window
    # run_pipeline() reads a module-level `args`; give each run a fresh one,
    # since the pipeline mutates args.barcode during UMI consolidation
    scHBB_pipeline.args = argparse.Namespace(
        read1=read1, read2=read2, adaptor=opts.adaptor, barcode=opts.barcode,
        reference=opts.reference, project=opts.project, types=opts.types,
        pattern_pos=opts.pattern_pos, cutsite=opts.cutsite,
        clonal=False, base_editing=opts.base_editing,
        base_editing_on_target=opts.base_editing_on_target,
        long_read=False, sam=False,
        consensus=opts.consensus, consensus_min_reads=opts.consensus_min_reads,
    )
    scHBB_pipeline.run_pipeline()

    return count_fastq_reads(trimmed["read1"])


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Sweep read 1 SLIDINGWINDOW window size")
    parser.add_argument('-r1', '--read1', required=True)
    parser.add_argument('-r2', '--read2', required=True)
    parser.add_argument('-ap', '--adaptor', default="")
    parser.add_argument('-bc', '--barcode', default="auto")
    parser.add_argument('-g', '--reference', required=True)
    parser.add_argument('-p', '--project', default="")
    parser.add_argument('-t', '--types', required=True)
    parser.add_argument('-tp', '--pattern_pos', required=True)
    parser.add_argument('-c', '--cutsite', required=True)
    parser.add_argument('-be', '--base_editing', default=False)
    parser.add_argument('-on', '--base_editing_on_target', default=False)
    parser.add_argument('-cs', '--consensus', default=False, action='store_true')
    parser.add_argument('-cm', '--consensus_min_reads', type=int, default=3)

    parser.add_argument('-w', '--windows', type=int, nargs="+", default=[1, 2, 3, 4, 5, 6],
                        help="Window sizes to test (default: 1 2 3 4 5 6)")
    parser.add_argument('-q', '--quality', type=int, default=30,
                        help="Required average quality within the window (default: 30)")
    parser.add_argument('-o', '--outdir', default=None,
                        help="Where to create the S<N> sub-folders "
                             "(default: SLIDINGWINDOW_test/ next to read 1)")
    opts = parser.parse_args()

    outdir = os.path.abspath(opts.outdir or os.path.join(
        os.path.dirname(os.path.abspath(opts.read1)), "SLIDINGWINDOW_test"))
    # The pipeline builds output names with "".join(path.split('.')[:-1]),
    # which mangles any path containing a "." before the file extension
    if "." in outdir:
        parser.error("outdir must not contain '.' ({}); pass a different -o".format(outdir))

    raw_reads = count_fastq_reads(opts.read1)
    results = {}
    for window in opts.windows:
        print("\n[scHBB window test] ===== SLIDINGWINDOW:{}:{} (S{}) =====".format(
            window, opts.quality, window))
        try:
            results[window] = run_one(window, opts, outdir)
        except Exception:
            traceback.print_exc()
            results[window] = None
            print("[scHBB window test] S{} failed, continuing with the next window".format(window))

    print("\n[scHBB window test] Read 1 retained after trimming (raw: {:,})".format(raw_reads))
    for window, kept in results.items():
        if kept is None:
            print("  S{}  SLIDINGWINDOW:{}:{}  FAILED".format(window, window, opts.quality))
        else:
            print("  S{}  SLIDINGWINDOW:{}:{}  {:>12,}  ({:.1%})".format(
                window, window, opts.quality, kept, kept / raw_reads))
    print("[scHBB window test] Outputs in {}/S<N>/".format(outdir))
