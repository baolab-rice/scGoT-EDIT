## Sweep the read 2 consensus minimum cluster size (consensus_min_reads) and run the
## pipeline once per setting, with consensus on.
##
## For each value N, a sub-folder <outdir>/M<N>/ is created with read 1 and read 2
## symlinked in as <name>_M<N>.fastq, so every output the pipeline derives from the read
## file names (consensus reads, SAM, genotype/allele tables, figures) lands in that
## sub-folder carrying the _M<N> suffix.
##
## Read trimming and read 1 clustering don't depend on consensus_min_reads, so only the
## first setting runs them; later settings link that run's trimmed reads and vsearch .uc
## file into their own folder (renamed with their own suffix) and redo only consensus,
## alignment and genotyping. Every run still goes through scHBB_pipeline.run_pipeline(),
## so trimming parameters etc. stay exactly as in scHBB_pipeline.py.
##
## Usage (same inputs as scHBB_pipeline.py, plus the sweep options):
## python3 scHBB_test_consensus_min_reads.py -r1 R1.fastq -r2 R2.fastq -g ref.fa -bc bc.csv \
##     -t SCD_CCTGTGGAG,HBD_CCTGAGGAG,HDR_CCTGAAGAG -tp 132:140 -c 137 \
##     [-m 3 4 5 6] [-o OUTDIR]

import os
import argparse
import traceback

import scHBB_pipeline
from scHBB_reads_QC import run_QC
from scHBB_UMI_consolidation import run_UMI_con, read1_uc_file
from scHBB_read_consensus import run_consensus


def link(src, dst):
    if not os.path.lexists(dst):
        os.symlink(os.path.abspath(src), dst)
    return dst


def link_read(src, folder, suffix):
    base, ext = os.path.splitext(os.path.basename(src))
    return link(src, os.path.join(folder, base + suffix + ext))


def trimmed_name(src, folder, suffix):
    # same naming as scHBB_reads_QC.trim_reads() applied to link_read()'s output
    base, ext = os.path.splitext(os.path.basename(src))
    return os.path.join(folder, base + suffix + "_trimmed" + ext)


def count_fasta_records(fasta):
    with open(fasta) as f:
        return sum(1 for line in f if line.startswith(">"))


def run_one(min_reads, opts, outdir, shared):
    suffix = "_M{}".format(min_reads)
    folder = os.path.join(outdir, "M{}".format(min_reads))
    os.makedirs(folder, exist_ok=True)

    read1 = link_read(opts.read1, folder, suffix)
    read2 = link_read(opts.read2, folder, suffix)

    if shared:
        # reuse the first run's trimming and read 1 clustering under this run's names
        def reuse_QC(r1, read1_pars, r2, adaptor, read2_pars):
            r1_trimmed = link(shared["read1_trimmed"], trimmed_name(opts.read1, folder, suffix))
            r2_trimmed = link(shared["read2_trimmed"], trimmed_name(opts.read2, folder, suffix))
            return r1_trimmed, r2_trimmed

        def reuse_UMI_con(bc, read1_trimmed, read2_trimmed, **kwargs):
            link(read1_uc_file(shared["read1_trimmed"]), read1_uc_file(read1_trimmed))
            return shared["clustered_reads"], shared["bc"]

        scHBB_pipeline.run_QC = reuse_QC
        scHBB_pipeline.run_UMI_con = reuse_UMI_con
    else:
        def record_QC(r1, read1_pars, r2, adaptor, read2_pars):
            shared["read1_trimmed"], shared["read2_trimmed"] = run_QC(r1, read1_pars, r2, adaptor, read2_pars)
            return shared["read1_trimmed"], shared["read2_trimmed"]

        def record_UMI_con(bc, read1_trimmed, read2_trimmed, **kwargs):
            shared["clustered_reads"], shared["bc"] = run_UMI_con(bc, read1_trimmed, read2_trimmed, **kwargs)
            return shared["clustered_reads"], shared["bc"]

        scHBB_pipeline.run_QC = record_QC
        scHBB_pipeline.run_UMI_con = record_UMI_con

    result = {}

    def record_consensus(*a, **kw):
        result["consensus"] = run_consensus(*a, **kw)
        return result["consensus"]

    scHBB_pipeline.run_consensus = record_consensus
    # run_pipeline() reads a module-level `args`; give each run a fresh one,
    # since the pipeline mutates args.barcode during UMI consolidation
    scHBB_pipeline.args = argparse.Namespace(
        read1=read1, read2=read2, adaptor=opts.adaptor, barcode=opts.barcode,
        reference=opts.reference, project=opts.project, types=opts.types,
        pattern_pos=opts.pattern_pos, cutsite=opts.cutsite,
        clonal=False, base_editing=opts.base_editing,
        base_editing_on_target=opts.base_editing_on_target,
        long_read=False, sam=False,
        consensus=True, consensus_min_reads=min_reads,
    )
    try:
        scHBB_pipeline.run_pipeline()
    except Exception:
        # only reuse a first run that got through read 1 clustering
        if "bc" not in shared:
            shared.clear()
        raise

    return count_fasta_records(result["consensus"])


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Sweep read 2 consensus minimum reads per cluster")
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

    parser.add_argument('-m', '--min_reads', type=int, nargs="+", default=[3, 4, 5, 6],
                        help="consensus_min_reads values to test (default: 3 4 5 6)")
    parser.add_argument('-o', '--outdir', default=None,
                        help="Where to create the M<N> sub-folders "
                             "(default: CONSENSUS_MIN_READS_test/ next to read 1)")
    opts = parser.parse_args()

    outdir = os.path.abspath(opts.outdir or os.path.join(
        os.path.dirname(os.path.abspath(opts.read1)), "CONSENSUS_MIN_READS_test"))
    # The pipeline builds output names with "".join(path.split('.')[:-1]),
    # which mangles any path containing a "." before the file extension
    if "." in outdir:
        parser.error("outdir must not contain '.' ({}); pass a different -o".format(outdir))

    shared = {}
    results = {}
    for min_reads in opts.min_reads:
        print("\n[scHBB consensus test] ===== consensus_min_reads = {} (M{}) =====".format(
            min_reads, min_reads))
        try:
            results[min_reads] = run_one(min_reads, opts, outdir, shared)
        except Exception:
            traceback.print_exc()
            results[min_reads] = None
            print("[scHBB consensus test] M{} failed, continuing with the next value".format(min_reads))

    print("\n[scHBB consensus test] Consensus reads written")
    for min_reads, n in results.items():
        print("  M{}  >= {} reads/cluster  {}".format(
            min_reads, min_reads, "FAILED" if n is None else "{:>10,}".format(n)))
    print("[scHBB consensus test] Outputs in {}/M<N>/".format(outdir))
