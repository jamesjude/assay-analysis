"""Quantify targeted amplicon product fractions and deletion reads from long-read sequencing.

Three subcommands are provided:
  - competitive : Multi-reference competitive alignment (minimap2) reporting unedited,
                  product, and deletion read counts and fractions.
  - motif       : Exact junction-motif (or reverse-complement) read fraction from FASTQ.
  - deletion    : CIGAR-based deletion parser quantifying reads whose deletions
                  overlap a specified target interval on a reference sequence.
"""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_CIGAR_OP_MAP = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5, "P": 6, "=": 7, "X": 8}


class _SamRecord:
    __slots__ = ("flag", "reference_name", "reference_start", "cigartuples")

    def __init__(self, flag, rname, pos_0based, cigartuples):
        self.flag = flag
        self.reference_name = rname
        self.reference_start = pos_0based
        self.cigartuples = cigartuples

    @property
    def is_unmapped(self):
        return bool(self.flag & 0x4)

    @property
    def is_secondary(self):
        return bool(self.flag & 0x100)

    @property
    def is_supplementary(self):
        return bool(self.flag & 0x800)


def _read_references_and_stream(alignment_path):
    """Return (references_list, record_generator) streaming from BAM (via pysam) or SAM."""
    path_str = str(alignment_path)
    try:
        import pysam
    except ImportError:
        pysam = None

    if path_str.endswith(".bam"):
        if pysam is None:
            raise ImportError("Reading BAM files requires pysam (pip install pysam)")
        aln = pysam.AlignmentFile(path_str, "rb")
        refs = list(aln.references)

        def _gen_bam():
            try:
                for rec in aln.fetch(until_eof=True):
                    yield rec
            finally:
                aln.close()

        return refs, _gen_bam()

    if pysam is not None:
        aln = pysam.AlignmentFile(path_str, "r")
        refs = list(aln.references)

        def _gen_sam_pysam():
            try:
                for rec in aln.fetch(until_eof=True):
                    yield rec
            finally:
                aln.close()

        return refs, _gen_sam_pysam()

    refs = []
    with open(path_str, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("@"):
                break
            if line.startswith("@SQ\t"):
                for field in line.rstrip("\n").split("\t")[1:]:
                    if field.startswith("SN:"):
                        refs.append(field[3:])
                        break

    def _gen_sam_plain():
        with open(path_str, "r", encoding="utf-8") as fh:
            for lineno, line in enumerate(fh, 1):
                if line.startswith("@") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 11:
                    raise ValueError(f"Malformed SAM record at line {lineno}")
                flag = int(parts[1])
                rname = parts[2]
                pos = int(parts[3]) - 1
                cigar_str = parts[5]
                tuples = [] if cigar_str == "*" else [
                    (_CIGAR_OP_MAP[op], int(n)) for n, op in _CIGAR_RE.findall(cigar_str)
                ]
                yield _SamRecord(flag, rname, pos, tuples)

    return refs, _gen_sam_plain()


def _keep_competitive(read, deletion_prefix, max_softclip=None, indel_window=None):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        return False
    cigar = read.cigartuples or ()
    if max_softclip is not None:
        if sum(length for op, length in cigar if op == 4) > max_softclip:
            return False
    if indel_window is not None and read.reference_name.startswith(deletion_prefix):
        win_start, win_end = indel_window
        position = read.reference_start
        for op, length in cigar:
            if op == 1 and win_start <= position <= win_end:
                return False
            if op == 2 and (position + length) > win_start and position <= win_end:
                return False
            if op in (0, 2, 3, 7, 8):
                position += length
    return True


def _run_alignment(fastq, reference, mapper, threads, use_nanofilt=False,
                   nanofilt_min_q=7, nanofilt_min_len=200, nanofilt_max_len=10000):
    folder = tempfile.TemporaryDirectory(prefix="amplicon-quant-")
    work = Path(folder.name)
    sam = work / "aligned.sam"

    if use_nanofilt:
        raw = fastq
        if fastq.suffix == ".gz":
            raw = work / "input.fastq"
            with gzip.open(fastq, "rb") as source, raw.open("wb") as dest:
                shutil.copyfileobj(source, dest)
        filtered = work / "filtered.fastq"
        with raw.open("rb") as source, filtered.open("wb") as dest:
            subprocess.run(
                [
                    "NanoFilt",
                    "--quality", str(nanofilt_min_q),
                    "--length", str(nanofilt_min_len),
                    "--maxlength", str(nanofilt_max_len),
                ],
                stdin=source,
                stdout=dest,
                check=True,
            )
        align_input = filtered
    else:
        align_input = fastq

    with sam.open("wb") as dest:
        subprocess.run(
            [mapper, "-ax", "map-ont", "-t", str(threads), "--secondary=no",
             str(reference), str(align_input)],
            stdout=dest,
            check=True,
        )
    return folder, sam


def count_competitive(fastq, reference, mapper="minimap2", threads=4,
                      unedited_name="Unedited_ref", product_prefix="Product_ref_",
                      deletion_prefix="Deletion_ref_", use_nanofilt=False,
                      max_softclip=None, indel_window=None, min_deletion_count=1):
    folder, sam = _run_alignment(
        fastq, reference, mapper=mapper, threads=threads, use_nanofilt=use_nanofilt
    )
    try:
        references, reads = _read_references_and_stream(sam)
        raw_counts = dict.fromkeys(references, 0)
        counts = dict.fromkeys(references, 0)
        for read in reads:
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            raw_counts[read.reference_name] += 1
            if _keep_competitive(read, deletion_prefix, max_softclip=max_softclip, indel_window=indel_window):
                counts[read.reference_name] += 1
    finally:
        folder.cleanup()

    totals = Counter()
    for name, n in counts.items():
        if name == unedited_name:
            category = "unedited"
        elif name.startswith(product_prefix):
            category = "product"
        elif name.startswith(deletion_prefix):
            category = "deletion"
            if n < min_deletion_count:
                counts[name] = n = 0
        else:
            raise ValueError(f"Unrecognized reference class: {name}")
        totals[category] += n

    eligible = sum(totals.values())
    return {
        "raw_by_reference": raw_counts,
        "by_reference": counts,
        "unedited": totals["unedited"],
        "product": totals["product"],
        "deletion": totals["deletion"],
        "eligible": eligible,
        "product_percent": 100.0 * totals["product"] / eligible if eligible else None,
        "deletion_percent": 100.0 * totals["deletion"] / eligible if eligible else None,
    }


def count_motif(path, motif):
    motif = motif.upper()
    if not motif or set(motif) - set("ACGT"):
        raise ValueError("Expected a nonempty DNA motif containing A/C/G/T")
    reverse = motif.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    hits = total = 0
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            if not (header.startswith("@") and plus.startswith("+") and seq and qual):
                raise ValueError("Expected valid 4-line FASTQ records with quality scores")
            sequence = seq.strip().upper()
            quality = qual.strip()
            if not sequence or len(sequence) != len(quality):
                raise ValueError("FASTQ sequence and quality lengths must be nonempty and equal")
            hits += motif in sequence or reverse in sequence
            total += 1
    return {
        "hits": hits,
        "total": total,
        "percent": 100.0 * hits / total if total else None,
    }


def count_deletion_cigar(alignment_path, target_start, target_end,
                         min_del=1, max_softclip=None, reference_name=None):
    """Parse CIGAR deletions overlapping [target_start, target_end) (0-based half-open)."""
    if target_start < 0 or target_end <= target_start:
        raise ValueError("Expected 0 <= target_start < target_end")
    if min_del < 1:
        raise ValueError("--min-del must be >= 1")

    references, reads = _read_references_and_stream(alignment_path)
    if reference_name is not None:
        if references and reference_name not in references:
            raise ValueError(f"Reference contig {reference_name!r} not found in header: {references}")
    elif len(references) > 1:
        raise ValueError(f"Multiple contigs present ({references}); specify --reference-name")

    mapped = 0
    del_reads = 0
    max_del_lengths = Counter()

    for read in reads:
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if reference_name is not None and read.reference_name != reference_name:
            continue
        cigar = read.cigartuples or ()
        if max_softclip is not None:
            if sum(length for op, length in cigar if op == 4) > max_softclip:
                continue
        mapped += 1

        pos = read.reference_start
        read_dels = []
        for op, length in cigar:
            if op == 2:  # CIGAR 'D' (deletion from reference)
                del_start, del_end = pos, pos + length
                if length >= min_del and del_end > target_start and del_start < target_end:
                    read_dels.append(length)
                pos += length
            elif op in (0, 3, 7, 8):  # M, N, =, X consume reference
                pos += length
        if read_dels:
            del_reads += 1
            max_del_lengths[max(read_dels)] += 1

    return {
        "mapped_reads": mapped,
        "deletion_reads": del_reads,
        "deletion_percent": 100.0 * del_reads / mapped if mapped else None,
        "min_deletion_nt": min_del,
        "target_interval": [target_start, target_end],
        "max_deletion_length_counts": {str(k): max_del_lengths[k] for k in sorted(max_del_lengths)},
    }


def _parse_window(spec):
    if spec is None:
        return None
    parts = spec.split(":")
    if len(parts) != 2:
        raise argparse.ArgumentTypeError("Expected START:END (0-based inclusive)")
    s, e = int(parts[0]), int(parts[1])
    if s < 0 or e < s:
        raise argparse.ArgumentTypeError("Expected 0 <= START <= END")
    return (s, e)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    modes = cli.add_subparsers(dest="mode", required=True)

    comp = modes.add_parser(
        "competitive",
        help="Competitive multi-reference quantification of target products and deletions",
    )
    comp.add_argument("fastq", type=Path)
    comp.add_argument(
        "reference",
        type=Path,
        help="Multi-reference FASTA containing unedited, product, and deletion reference sequences",
    )
    comp.add_argument("--unedited-name", default="Unedited_ref")
    comp.add_argument("--product-prefix", default="Product_ref_")
    comp.add_argument("--deletion-prefix", default="Deletion_ref_")
    comp.add_argument("--use-nanofilt", action="store_true", help="Pre-filter reads with NanoFilt (Q>=7, 200-10000 nt)")
    comp.add_argument("--max-softclip", type=int, help="Optional maximum total soft-clipped bases per read")
    comp.add_argument("--indel-window", type=_parse_window, help="Optional 0-based START:END window excluding indels on deletion refs")
    comp.add_argument("--min-deletion-count", type=int, default=1, help="Minimum reads per deletion reference (default: 1)")
    comp.add_argument("--minimap2", default="minimap2")
    comp.add_argument("--threads", type=int, default=4)

    motif = modes.add_parser(
        "motif",
        help="Exact junction motif (or reverse complement) fraction across FASTQ reads",
    )
    motif.add_argument("fastq", type=Path)
    motif.add_argument("motif")

    deletion = modes.add_parser(
        "deletion",
        help="CIGAR-based deletion fraction overlapping a target interval",
    )
    deletion.add_argument(
        "input",
        type=Path,
        help="Aligned BAM/SAM file, or raw FASTQ(.gz) when --reference is provided",
    )
    deletion.add_argument("--target-start", type=int, required=True, help="0-based inclusive target start")
    deletion.add_argument("--target-end", type=int, required=True, help="0-based exclusive target end")
    deletion.add_argument(
        "--reference",
        type=Path,
        help="Target-region FASTA (required if input is FASTQ; aligns with minimap2)",
    )
    deletion.add_argument("--reference-name", help="Target contig name (required for multi-contig alignments)")
    deletion.add_argument(
        "--min-del",
        type=int,
        default=1,
        help="Minimum deletion length in nt to count as a deletion event (default: 1)",
    )
    deletion.add_argument("--max-softclip", type=int, help="Optional maximum total soft-clipped bases per read")
    deletion.add_argument("--minimap2", default="minimap2")
    deletion.add_argument("--threads", type=int, default=4)
    deletion.add_argument("--use-nanofilt", action="store_true")

    args = cli.parse_args()
    if getattr(args, "max_softclip", None) is not None and args.max_softclip < 0:
        cli.error("--max-softclip must be >= 0")
    if getattr(args, "min_deletion_count", 1) < 1:
        cli.error("--min-deletion-count must be >= 1")
    if args.mode == "competitive":
        result = count_competitive(
            args.fastq,
            args.reference,
            mapper=args.minimap2,
            threads=args.threads,
            unedited_name=args.unedited_name,
            product_prefix=args.product_prefix,
            deletion_prefix=args.deletion_prefix,
            use_nanofilt=args.use_nanofilt,
            max_softclip=args.max_softclip,
            indel_window=args.indel_window,
            min_deletion_count=args.min_deletion_count,
        )
    elif args.mode == "motif":
        result = count_motif(args.fastq, args.motif)
    else:
        if args.input.suffix in (".bam", ".sam"):
            result = count_deletion_cigar(
                args.input,
                target_start=args.target_start,
                target_end=args.target_end,
                min_del=args.min_del,
                max_softclip=args.max_softclip,
                reference_name=args.reference_name,
            )
        else:
            if args.reference is None:
                cli.error("deletion mode requires --reference when input is a FASTQ file")
            folder, sam = _run_alignment(
                args.input,
                args.reference,
                mapper=args.minimap2,
                threads=args.threads,
                use_nanofilt=args.use_nanofilt,
            )
            try:
                result = count_deletion_cigar(
                    sam,
                    target_start=args.target_start,
                    target_end=args.target_end,
                    min_del=args.min_del,
                    max_softclip=args.max_softclip,
                    reference_name=args.reference_name,
                )
            finally:
                folder.cleanup()

    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
