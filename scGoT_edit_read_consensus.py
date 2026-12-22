## Read 2 consensus generation from read 1 (cell barcode + UMI) clusters.
##
## Software requirements:
### - racon (tested with v1.4.20; on PATH, or set RACON below)
### - mappy (minimap2 Python binding; pip install mappy)
##
## run_UMI_con() clusters read 1 (16bp cell barcode + 12bp UMI) with vsearch and, by
## default, keeps only the centroid read's read 2 per cluster. This module instead uses
## every read in a cluster (from vsearch --uc, see run_UMI_con(..., uc=True)) to build one
## consensus read 2 per molecule, keeping only clusters with >= min_reads reads.
##
## Consensus method (as in SMRTseq_single_UMI_consensus_mutual_read.py): the longest read 2
## of each cluster is the template, all of the cluster's read 2s are aligned to it with
## minimap2, and racon polishes the template into the consensus. Alignment is done per
## cluster in-process with mappy (so reads never align to another molecule's template),
## and all clusters are then polished in a single racon run.
##
## Output (same ">BC_UMI" FASTA format as _clusteredRead2.fasta, so align_reads/run_class
## work unchanged):
##   <read1>_consensusRead2.fasta
##   <read1>_consensusRead2_stats.txt  (per-cluster read count, lengths, racon coverage)

import os
import shutil
import subprocess
import tempfile

import mappy
from Bio import SeqIO

from scGoT_edit_UMI_consolidation import read1_uc_file
from scGoT_edit_sc_mapping import read_csv, read_txt

RACON = "racon"


def parse_uc(ucfile):
    """Return {centroid_label: [member labels, centroid first]} from a vsearch --uc file."""
    clusters = {}
    with open(ucfile) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "S":
                clusters.setdefault(fields[8], []).insert(0, fields[8])
            elif fields[0] == "H":
                clusters.setdefault(fields[9], []).append(fields[8])
    return clusters


def _iter_fastq(filename):
    """Yield (read_id, seq, qual); read_id is the header up to the first space, without '@'
    (the same label vsearch uses)."""
    with open(filename) as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().rstrip("\n")
            f.readline()
            qual = f.readline().rstrip("\n")
            yield header[1:].split()[0], seq, qual


def write_cluster_overlaps(cluster_id, reads, templates_out, reads_out, paf_out):
    """
    Align one cluster's reads [(read_id, seq, qual), ...] to its longest read with
    minimap2 (mappy, short-read preset) and append the template, the aligned reads and
    their PAF overlaps to the open racon input files. Returns (template_length, n_aligned).
    """
    _, template, _ = max(reads, key=lambda r: len(r[1]))
    # racon rejects a target sharing a read's name, and the cluster ID is the centroid read's name
    template_id = cluster_id + "_tmp"
    templates_out.write(">{}\n{}\n".format(template_id, template))

    aligner = mappy.Aligner(seq=template, preset="sr")
    n_aligned = 0
    for read_id, seq, qual in reads:
        for hit in aligner.map(seq):
            if hit.is_primary:
                reads_out.write("@{}\n{}\n+\n{}\n".format(read_id, seq, qual))
                paf_out.write("\t".join(str(x) for x in (
                    read_id, len(seq), hit.q_st, hit.q_en, "+" if hit.strand == 1 else "-",
                    template_id, len(template), hit.r_st, hit.r_en, hit.mlen, hit.blen,
                    hit.mapq)) + "\n")
                n_aligned += 1
                break
    return len(template), n_aligned


def run_racon(reads_fastq, overlaps_paf, templates_fasta, output_fasta, threads):
    cmd = [RACON,
           "-t", str(threads),
           "--gap", "-6",
           "--quality-threshold", "10",
           "--no-trimming",
           reads_fastq, overlaps_paf, templates_fasta]
    with open(output_fasta, "w") as out_f:
        result = subprocess.run(cmd, stdout=out_f, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        raise RuntimeError("racon failed:\n" + result.stderr[-2000:])


def run_consensus(bc, read1_trimmed, read2_trimmed, min_reads=3, threads=4):
    """
    Build one racon-polished read 2 consensus per read 1 (cell barcode + UMI) cluster with
    >= min_reads reads, for cells in the barcode list `bc` (.csv or .txt, as in
    run_sc_mapping). Requires run_UMI_con(..., uc=True) to have been run on read1_trimmed.

    Returns the consensus FASTA path, to be passed to align_reads in place of the
    _clusteredRead2.fasta from run_UMI_con.
    """
    if shutil.which(RACON) is None:
        raise RuntimeError("racon not found ({}); install it or set RACON in "
                           "scGoT_edit_read_consensus.py".format(RACON))

    barcodes = set(read_txt(bc) if ".txt" in bc else read_csv(bc))
    clusters = parse_uc(read1_uc_file(read1_trimmed))

    # cell barcode / UMI of each centroid, from its read 1 (16bp BC + UMI)
    centroid_bc_umi = {}
    for read_id, seq, _ in _iter_fastq(read1_trimmed):
        if read_id in clusters:
            centroid_bc_umi[read_id] = (seq[:16], seq[16:])

    kept = {c: members for c, members in clusters.items()
            if len(members) >= min_reads and centroid_bc_umi.get(c, ("", ""))[0] in barcodes}

    # keep read 2 only for reads in kept clusters
    read_to_cluster = {read_id: c for c, members in kept.items() for read_id in members}
    cluster_reads = {c: [] for c in kept}
    for read_id, seq, qual in _iter_fastq(read2_trimmed):
        c = read_to_cluster.get(read_id)
        if c is not None:
            cluster_reads[c].append((read_id, seq, qual))

    consensusfile = "".join(read1_trimmed.split('.')[:-1]).replace("_trimmed", "_consensusRead2.fasta")
    statsfile = consensusfile.replace(".fasta", "_stats.txt")

    cluster_info = {}
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(consensusfile))) as tmp:
        templates_fa = os.path.join(tmp, "templates.fasta")
        reads_fq = os.path.join(tmp, "reads.fastq")
        overlaps_paf = os.path.join(tmp, "overlaps.paf")
        polished_fa = os.path.join(tmp, "polished.fasta")

        with open(templates_fa, "w") as tf, open(reads_fq, "w") as rf, open(overlaps_paf, "w") as pf:
            for c, reads in cluster_reads.items():
                # some read 1 IDs may have no surviving read 2 (e.g. removed by MINLEN)
                if len(reads) < min_reads:
                    continue
                template_len, n_aligned = write_cluster_overlaps(c, reads, tf, rf, pf)
                cluster_info[c] = (len(reads), n_aligned, template_len)

        polished = []
        if cluster_info:
            run_racon(reads_fq, overlaps_paf, templates_fa, polished_fa, threads)
            polished = list(SeqIO.parse(polished_fa, "fasta"))

    with open(consensusfile, "w") as fasta, open(statsfile, "w") as stats:
        stats.write("Cell_BC\tUMI\tCentroid_read\tN_reads\tN_aligned\tTemplate_length\t"
                    "Consensus_length\tRacon_read_coverage\n")
        for record in polished:
            c = record.id[:-len("_tmp")]
            tags = dict(t.split(":", 1) for t in record.description.split()[1:] if ":" in t)
            n_reads, n_aligned, template_len = cluster_info[c]
            cell_bc, umi = centroid_bc_umi[c]
            fasta.write(">{}_{}\n{}\n".format(cell_bc, umi, record.seq))
            stats.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
                cell_bc, umi, c, n_reads, n_aligned, template_len, len(record.seq),
                tags.get("RC", "i:NA").split(":")[-1]))

    print("[scGoT-edit Genotyping][Consensus] {} read 1 clusters; {} with >= {} reads in listed cells; "
          "{} consensus reads written to {}".format(
              len(clusters), len(cluster_info), min_reads, len(polished), consensusfile))

    return consensusfile
