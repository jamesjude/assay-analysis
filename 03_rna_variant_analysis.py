"""Transcriptome-wide de novo A-to-G (A-to-I) RNA variant calling and differential testing.

Four subcommands implement the workflow from aligned paired-end BAMs to differential testing:
  1. prep-bam : Filter uniquely mapped concordant reverse-stranded read pairs,
                deduplicate with samtools markdup, mask the first and last 6 nt
                of each aligned read, and split into strand-specific BAMs.
  2. discover : Call per-sample candidate A>G ('+' RNA strand) and T>C ('-' RNA
                strand) sites from samtools mpileup with optional BED exclusion
                masks (SNPs, homopolymers, Ig/TCR, repeats, splice junctions).
  3. recount  : Build the union candidate site set across 3 treatment and 3 control
                libraries (with non-Alu recurrence filtering) and recount exact
                per-replicate reference and alternate base counts.
  4. test     : Filter testable sites (coverage >= 20 in >= 2/3 replicates per group)
                and test differential levels by pooled-read two-sided Fisher's exact
                test with Benjamini-Hochberg FDR adjustment.
"""

import argparse
import bisect
import csv
import gzip
import math
from pathlib import Path
import subprocess
import sys
import tempfile

try:
    from scipy.stats import fisher_exact as _scipy_fisher_exact
except ImportError:
    _scipy_fisher_exact = None

PLUS_RNA_FLAGS = frozenset({83, 163})
MINUS_RNA_FLAGS = frozenset({99, 147})
CANONICAL_CHROMS = frozenset({f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"})


def parse_pileup_acgt(bases, ref_base):
    """Parse one samtools mpileup base string into (A, C, G, T) counts."""
    a = c = g = t = 0
    ref_base = ref_base.upper()
    i = 0
    n = len(bases)
    while i < n:
        ch = bases[i]
        if ch in ".,":
            if ref_base == "A":
                a += 1
            elif ref_base == "C":
                c += 1
            elif ref_base == "G":
                g += 1
            elif ref_base == "T":
                t += 1
            i += 1
        elif ch == "^":
            i += 2
        elif ch == "$":
            i += 1
        elif ch in "+-":
            i += 1
            j = i
            while j < n and bases[j].isdigit():
                j += 1
            i = j + int(bases[i:j])
        elif ch in "Aa":
            a += 1
            i += 1
        elif ch in "Cc":
            c += 1
            i += 1
        elif ch in "Gg":
            g += 1
            i += 1
        elif ch in "Tt":
            t += 1
            i += 1
        else:
            i += 1
    return a, c, g, t


def _load_bed_intervals(bed_paths, chrom_filter=None):
    """Load 0-based half-open BED intervals merged per chromosome."""
    raw = {}
    for bp in bed_paths or ():
        if bp is None:
            continue
        opener = gzip.open if str(bp).endswith(".gz") else open
        with opener(bp, "rt", encoding="utf-8") as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 3:
                    continue
                chrom = parts[0]
                if chrom_filter is not None and chrom != chrom_filter:
                    continue
                raw.setdefault(chrom, []).append((int(parts[1]), int(parts[2])))
    merged = {}
    for chrom, ivs in raw.items():
        ivs.sort()
        starts, ends = [], []
        for s, e in ivs:
            if starts and s <= ends[-1]:
                if e > ends[-1]:
                    ends[-1] = e
            else:
                starts.append(s)
                ends.append(e)
        merged[chrom] = (starts, ends)
    return merged


def _in_intervals(chrom, pos0, iv_map):
    iv = iv_map.get(chrom)
    if iv is None:
        return False
    starts, ends = iv
    idx = bisect.bisect_right(starts, pos0) - 1
    return idx >= 0 and pos0 < ends[idx]


def _mask_read_ends(read, end_mask):
    """Set base qualities to 0 for the first and last `end_mask` aligned bases."""
    if end_mask <= 0 or read.query_qualities is None:
        return
    quals = read.query_qualities
    qstart = read.query_alignment_start
    qend = read.query_alignment_end
    for pos in range(qstart, min(qstart + end_mask, qend)):
        quals[pos] = 0
    for pos in range(max(qstart, qend - end_mask), qend):
        quals[pos] = 0
    read.query_qualities = quals


def cmd_prep_bam(args):
    import pysam

    samtools = args.samtools
    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    plus_bam = Path(f"{out_prefix}.plus.bam")
    minus_bam = Path(f"{out_prefix}.minus.bam")

    with tempfile.TemporaryDirectory(prefix="rna-var-prep-") as td:
        td_path = Path(td)
        collated = td_path / "collated.bam"
        filtered = td_path / "filtered.bam"
        fixmated = td_path / "fixmated.bam"
        sorted_bam = td_path / "sorted.bam"
        dedup_bam = td_path / "dedup.bam"

        view_proc = subprocess.Popen(
            [samtools, "view", "-u", "-f", "0x1", "-F", "0x90C", "-@", str(args.threads), str(args.bam)],
            stdout=subprocess.PIPE,
        )
        subprocess.run(
            [samtools, "collate", "-@", str(args.threads), "-o", str(collated), "-", str(td_path / "col")],
            stdin=view_proc.stdout,
            check=True,
        )
        view_proc.stdout.close()
        if view_proc.wait() != 0:
            raise RuntimeError("samtools view failed during BAM preprocessing")

        with pysam.AlignmentFile(str(collated), "rb") as zin, \
             pysam.AlignmentFile(str(filtered), "wb", header=zin.header) as zout:
            buf = []
            last_qname = None

            def flush(group):
                if len(group) != 2:
                    return
                r1, r2 = group
                flags = frozenset({r1.flag, r2.flag})
                if flags not in (PLUS_RNA_FLAGS, MINUS_RNA_FLAGS):
                    return
                if r1.reference_name != r2.reference_name:
                    return
                if not args.all_contigs and r1.reference_name not in CANONICAL_CHROMS:
                    return
                for r in (r1, r2):
                    if r.mapping_quality < args.min_mapq:
                        return
                    if r.has_tag("NH") and r.get_tag("NH") != 1:
                        return
                    if r.has_tag("SA"):
                        return
                    if r.query_qualities is None or (r.query_alignment_end - r.query_alignment_start) < args.min_aligned_len:
                        return
                zout.write(r1)
                zout.write(r2)

            for rec in zin.fetch(until_eof=True):
                if rec.query_name != last_qname:
                    if buf:
                        flush(buf)
                    buf = [rec]
                    last_qname = rec.query_name
                else:
                    buf.append(rec)
            if buf:
                flush(buf)

        subprocess.run([samtools, "fixmate", "-m", "-@", str(args.threads), str(filtered), str(fixmated)], check=True)
        subprocess.run([samtools, "sort", "-@", str(args.threads), "-o", str(sorted_bam), str(fixmated)], check=True)
        subprocess.run([samtools, "markdup", "-r", "-@", str(args.threads), str(sorted_bam), str(dedup_bam)], check=True)

        with pysam.AlignmentFile(str(dedup_bam), "rb") as zin, \
             pysam.AlignmentFile(str(plus_bam), "wb", header=zin.header) as zplus, \
             pysam.AlignmentFile(str(minus_bam), "wb", header=zin.header) as zminus:
            for rec in zin.fetch(until_eof=True):
                _mask_read_ends(rec, args.end_mask)
                if rec.flag in PLUS_RNA_FLAGS:
                    zplus.write(rec)
                elif rec.flag in MINUS_RNA_FLAGS:
                    zminus.write(rec)

        subprocess.run([samtools, "index", "-@", str(args.threads), str(plus_bam)], check=True)
        subprocess.run([samtools, "index", "-@", str(args.threads), str(minus_bam)], check=True)


def _scan_strand_mpileup(samtools, fasta, bam, strand, region, min_bq, min_mapq,
                         min_depth, min_alt, min_level,
                         common_exclude, nonalu_exclude, alu_iv):
    cmd = [
        samtools, "mpileup", "-B",
        "-Q", str(min_bq),
        "-q", str(min_mapq),
        "-d", "1000000",
        "-f", str(fasta),
    ]
    if region:
        cmd.extend(["-r", region])
    cmd.append(str(bam))

    target_ref = "A" if strand == "+" else "T"
    target_alt = "G" if strand == "+" else "C"
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, encoding="utf-8")
    assert proc.stdout is not None
    try:
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5 or int(parts[3]) < min_depth:
                continue
            ref = parts[2].upper()
            if ref != target_ref:
                continue
            a, c, g, t = parse_pileup_acgt(parts[4], ref)
            total = a + c + g + t
            if total < min_depth or total == 0:
                continue
            counts = {"A": a, "C": c, "G": g, "T": t}
            ref_cnt = counts[target_ref]
            alt_cnt = counts[target_alt]
            other_cnt = total - ref_cnt - alt_cnt
            if alt_cnt < min_alt:
                continue
            level = alt_cnt / total
            if level < min_level:
                continue
            chrom = parts[0]
            pos1 = int(parts[1])
            pos0 = pos1 - 1
            if _in_intervals(chrom, pos0, common_exclude):
                continue
            in_alu = _in_intervals(chrom, pos0, alu_iv) if alu_iv else False
            if not in_alu and _in_intervals(chrom, pos0, nonalu_exclude):
                continue
            yield (
                f"{chrom}:{pos1}:{strand}",
                chrom,
                pos1,
                strand,
                ref_cnt,
                alt_cnt,
                other_cnt,
                total,
                100.0 * level,
                "Alu" if in_alu else "non-Alu",
            )
    finally:
        proc.stdout.close()
        if proc.wait() != 0:
            raise RuntimeError(f"samtools mpileup failed on {bam}")


def cmd_discover(args):
    if args.min_depth < 1:
        raise ValueError("--min-depth must be >= 1")
    if args.min_alt < 0:
        raise ValueError("--min-alt must be >= 0")
    if not (0.0 <= args.min_level <= 1.0):
        raise ValueError("--min-level must be in [0, 1]")

    region_chrom = args.region.split(":", 1)[0] if args.region else None
    common_exclude = _load_bed_intervals(
        [args.snp_bed, args.homopolymer_bed, args.exclude_bed], chrom_filter=region_chrom
    )
    nonalu_exclude = _load_bed_intervals(
        [args.simple_repeat_bed, args.splice_bed], chrom_filter=region_chrom
    )
    alu_iv = _load_bed_intervals([args.alu_bed], chrom_filter=region_chrom) if args.alu_bed else {}

    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow([
        "site", "chrom", "pos", "strand",
        "ref_count", "alt_count", "other_count", "depth", "variant_pct", "repeat_class",
    ])
    for strand, bam in (("+", args.plus_bam), ("-", args.minus_bam)):
        for row in _scan_strand_mpileup(
            args.samtools, args.fasta, bam, strand, args.region,
            args.min_bq, args.min_mapq, args.min_depth, args.min_alt, args.min_level,
            common_exclude, nonalu_exclude, alu_iv,
        ):
            out.writerow(row)


def _recount_one_strand_bam(samtools, fasta, bam, bed_path, strand, min_bq, min_mapq):
    counts = {}
    if bed_path.stat().st_size == 0:
        return counts
    target_ref = "A" if strand == "+" else "T"
    target_alt = "G" if strand == "+" else "C"
    cmd = [
        samtools, "mpileup", "-B",
        "-Q", str(min_bq),
        "-q", str(min_mapq),
        "-d", "1000000",
        "-f", str(fasta),
        "-l", str(bed_path),
        str(bam),
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, encoding="utf-8")
    assert proc.stdout is not None
    try:
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            ref = parts[2].upper()
            if ref != target_ref:
                continue
            a, c, g, t = parse_pileup_acgt(parts[4], ref)
            cmap = {"A": a, "C": c, "G": g, "T": t}
            ref_cnt = cmap[target_ref]
            alt_cnt = cmap[target_alt]
            other_cnt = (a + c + g + t) - ref_cnt - alt_cnt
            counts[f"{parts[0]}:{parts[1]}:{strand}"] = (ref_cnt, alt_cnt, other_cnt)
    finally:
        proc.stdout.close()
        if proc.wait() != 0:
            raise RuntimeError(f"samtools mpileup recount failed on {bam}")
    return counts


def cmd_recount(args):
    resolved_cands = [Path(p).resolve() for p in args.candidates]
    if len(set(resolved_cands)) != len(resolved_cands):
        raise ValueError("Duplicate candidate file paths passed to --candidates")

    site_meta = {}
    nonalu_pass_libs = {}
    for cpath in resolved_cands:
        opener = gzip.open if str(cpath).endswith(".gz") else open
        passed_in_lib = set()
        with opener(cpath, "rt", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                site = row["site"]
                chrom = row["chrom"]
                pos1 = int(row["pos"])
                strand = row["strand"]
                rclass = row.get("repeat_class", "Alu")
                site_meta[site] = (chrom, pos1, strand, rclass)
                if rclass != "Alu":
                    alt = int(row["alt_count"])
                    depth = int(row["depth"])
                    if alt >= args.nonalu_min_alt and depth > 0 and (alt / depth) >= args.nonalu_min_level:
                        passed_in_lib.add(site)
        for site in passed_in_lib:
            nonalu_pass_libs[site] = nonalu_pass_libs.get(site, 0) + 1

    kept_sites = []
    for site, (chrom, pos1, strand, rclass) in sorted(site_meta.items(), key=lambda kv: (kv[1][0], kv[1][1], kv[1][2])):
        if rclass != "Alu" and nonalu_pass_libs.get(site, 0) < args.nonalu_min_libs:
            continue
        kept_sites.append((site, chrom, pos1, strand))

    libs = {}
    with open(args.manifest, "r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        req = {"group", "replicate", "plus_bam", "minus_bam"}
        if not req <= set(reader.fieldnames or ()):
            raise ValueError("Manifest TSV requires columns: group, replicate, plus_bam, minus_bam")
        for row in reader:
            g = row["group"]
            rep = int(row["replicate"])
            if g not in ("target", "control") or rep not in (1, 2, 3):
                raise ValueError(f"Invalid group/replicate in manifest: {g}, {rep}")
            if (g, rep) in libs:
                raise ValueError(f"Duplicate (group, replicate) entry in manifest: ({g}, {rep})")
            libs[(g, rep)] = (Path(row["plus_bam"]), Path(row["minus_bam"]))
    if len(libs) != 6:
        raise ValueError("Manifest must supply 3 target and 3 control libraries")

    with tempfile.TemporaryDirectory(prefix="rna-var-recount-") as td:
        td_path = Path(td)
        plus_bed = td_path / "plus.bed"
        minus_bed = td_path / "minus.bed"
        with plus_bed.open("w", encoding="utf-8") as fp, minus_bed.open("w", encoding="utf-8") as fm:
            for _, chrom, pos1, strand in kept_sites:
                line = f"{chrom}\t{pos1 - 1}\t{pos1}\n"
                if strand == "+":
                    fp.write(line)
                else:
                    fm.write(line)

        per_lib = {}
        for key, (pbam, mbam) in libs.items():
            c_plus = _recount_one_strand_bam(args.samtools, args.fasta, pbam, plus_bed, "+", args.min_bq, args.min_mapq)
            c_minus = _recount_one_strand_bam(args.samtools, args.fasta, mbam, minus_bed, "-", args.min_bq, args.min_mapq)
            c_plus.update(c_minus)
            per_lib[key] = c_plus

    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow([
        "site",
        "target_ref_1", "target_alt_1", "target_ref_2", "target_alt_2", "target_ref_3", "target_alt_3",
        "control_ref_1", "control_alt_1", "control_ref_2", "control_alt_2", "control_ref_3", "control_alt_3",
    ])
    for site, _, _, _ in kept_sites:
        vals = [per_lib[(g, rep)].get(site, (0, 0, 0)) for g in ("target", "control") for rep in (1, 2, 3)]
        tot_bases = sum(r + a + o for r, a, o in vals)
        tot_other = sum(o for _, _, o in vals)
        if tot_bases > 0 and tot_other >= 3 and (tot_other / tot_bases) >= 0.01:
            continue
        if any((r + a + o) >= 10 and o >= 2 and (o / (r + a + o)) >= 0.05 for r, a, o in vals):
            continue
        flat = []
        for r, a, _ in vals:
            flat.extend([r, a])
        out.writerow([site, *flat])


def _fisher_two_sided(a, b, c, d):
    if _scipy_fisher_exact is not None:
        return float(_scipy_fisher_exact([[a, b], [c, d]], alternative="two-sided")[1])
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    n = r1 + r2
    if n == 0:
        return 1.0
    log_denom = math.lgamma(n + 1)
    log_num = (
        math.lgamma(r1 + 1) + math.lgamma(r2 + 1)
        + math.lgamma(c1 + 1) + math.lgamma(c2 + 1)
    )

    def prob(x):
        y = r1 - x
        z = c1 - x
        w = r2 - z
        return math.exp(
            log_num - log_denom
            - math.lgamma(x + 1) - math.lgamma(y + 1)
            - math.lgamma(z + 1) - math.lgamma(w + 1)
        )

    p_obs = prob(a)
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    eps = 1e-12
    p_val = sum(p for x in range(lo, hi + 1) if (p := prob(x)) <= p_obs * (1.0 + eps))
    return min(1.0, p_val)


def _bh_adjust(pvalues):
    m = len(pvalues)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvalues[i])
    adjusted = [0.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        idx = order[rank - 1]
        val = min(running, pvalues[idx] * m / rank)
        running = min(1.0, val)
        adjusted[idx] = running
    return adjusted


def _summarize_group(row, group, min_cov=20, min_reps=2):
    pairs = [(int(row[f"{group}_ref_{i}"]), int(row[f"{group}_alt_{i}"])) for i in (1, 2, 3)]
    if any(ref < 0 or alt < 0 for ref, alt in pairs):
        raise ValueError("Ref and alt counts must be nonnegative")
    covered = [100.0 * alt / (ref + alt) for ref, alt in pairs if ref + alt >= min_cov]
    if len(covered) < min_reps:
        return None
    pooled_ref = sum(ref for ref, _ in pairs)
    pooled_alt = sum(alt for _, alt in pairs)
    pooled_pct = 100.0 * pooled_alt / (pooled_ref + pooled_alt)
    mean_pct = sum(covered) / len(covered)
    return pooled_ref, pooled_alt, pooled_pct, mean_pct


def cmd_test(args):
    if args.min_cov < 1:
        raise ValueError("--min-cov must be >= 1")
    if not (0.0 < args.fdr <= 1.0):
        raise ValueError("--fdr must be in (0, 1]")
    if args.min_delta_pp < 0.0:
        raise ValueError("--min-delta-pp must be >= 0")

    opener = gzip.open if args.counts.endswith(".gz") else open
    records = []
    with opener(args.counts, "rt", encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        expected = {f"{g}_{b}_{i}" for g in ("target", "control") for b in ("ref", "alt") for i in (1, 2, 3)}
        if not (expected | {"site"}) <= set(rows.fieldnames or ()):
            raise ValueError("Missing site or per-replicate ref/alt columns; see --help")
        seen = set()
        for row in rows:
            key = row["site"]
            if not key or key in seen or not key.endswith((":+", ":-")):
                raise ValueError(f"Site keys must be unique and end with ':+' or ':-': {key!r}")
            seen.add(key)
            target = _summarize_group(row, "target", min_cov=args.min_cov)
            control = _summarize_group(row, "control", min_cov=args.min_cov)
            if target is None or control is None:
                continue
            t_ref, t_alt, t_pct, t_mean = target
            c_ref, c_alt, c_pct, c_mean = control
            pval = _fisher_two_sided(t_alt, t_ref, c_alt, c_ref)
            records.append((key, t_pct, c_pct, t_pct - c_pct, t_mean, c_mean, t_mean - c_mean, pval))

    padjs = _bh_adjust([r[7] for r in records])
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow([
        "site",
        "target_pct",
        "control_pct",
        "delta_pp",
        "target_mean_pct",
        "control_mean_pct",
        "mean_delta_pp",
        "p_value",
        "padj",
        "status",
    ])
    for rec, padj in zip(records, padjs):
        delta = rec[3]
        if padj < args.fdr and delta >= args.min_delta_pp:
            status = "increased"
        elif padj < args.fdr and delta <= -args.min_delta_pp:
            status = "decreased"
        else:
            status = "ns"
        out.writerow([*rec, padj, status])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="cmd", required=True)

    p_prep = sub.add_parser("prep-bam", help="Filter unique pairs, deduplicate, end-mask 6 nt, and split by RNA strand")
    p_prep.add_argument("bam", type=Path, help="Coordinate- or name-sorted paired-end BAM")
    p_prep.add_argument("out_prefix", type=Path, help="Output prefix (<prefix>.plus.bam and <prefix>.minus.bam)")
    p_prep.add_argument("--samtools", default="samtools")
    p_prep.add_argument("--threads", type=int, default=4)
    p_prep.add_argument("--min-mapq", type=int, default=20)
    p_prep.add_argument("--min-aligned-len", type=int, default=30)
    p_prep.add_argument("--end-mask", type=int, default=6, help="Mask first and last N aligned bases (default: 6)")
    p_prep.add_argument("--all-contigs", action="store_true", help="Include non-canonical contigs")

    p_disc = sub.add_parser("discover", help="Call per-sample candidate A-to-G sites from strand-split BAMs")
    p_disc.add_argument("plus_bam", type=Path)
    p_disc.add_argument("minus_bam", type=Path)
    p_disc.add_argument("--fasta", type=Path, required=True, help="GRCh38 reference FASTA")
    p_disc.add_argument("--region", help="Optional chromosome/region passed to samtools mpileup -r")
    p_disc.add_argument("--samtools", default="samtools")
    p_disc.add_argument("--min-bq", type=int, default=30)
    p_disc.add_argument("--min-mapq", type=int, default=20)
    p_disc.add_argument("--min-depth", type=int, default=10)
    p_disc.add_argument("--min-alt", type=int, default=2)
    p_disc.add_argument("--min-level", type=float, default=0.01)
    p_disc.add_argument("--snp-bed", type=Path, help="Known genomic SNPs BED")
    p_disc.add_argument("--homopolymer-bed", type=Path, help="Homopolymer runs (>=5 bp) BED")
    p_disc.add_argument("--exclude-bed", type=Path, help="Additional excluded regions BED (e.g. Ig/TCR loci)")
    p_disc.add_argument("--alu-bed", type=Path, help="RepeatMasker Alu intervals BED")
    p_disc.add_argument("--simple-repeat-bed", type=Path, help="Simple/low-complexity repeats BED (applied to non-Alu)")
    p_disc.add_argument("--splice-bed", type=Path, help="Internal splice-junction +/-4 bp BED (applied to non-Alu)")

    p_rec = sub.add_parser("recount", help="Build filtered union candidate set and recount across 6 libraries")
    p_rec.add_argument("--manifest", type=Path, required=True, help="TSV with group, replicate, plus_bam, minus_bam")
    p_rec.add_argument("--fasta", type=Path, required=True, help="GRCh38 reference FASTA")
    p_rec.add_argument("--candidates", type=Path, nargs="+", required=True, help="Per-sample TSVs from discover")
    p_rec.add_argument("--samtools", default="samtools")
    p_rec.add_argument("--min-bq", type=int, default=30)
    p_rec.add_argument("--min-mapq", type=int, default=20)
    p_rec.add_argument("--nonalu-min-alt", type=int, default=3)
    p_rec.add_argument("--nonalu-min-level", type=float, default=0.10)
    p_rec.add_argument("--nonalu-min-libs", type=int, default=2)

    p_test = sub.add_parser("test", help="Differential site-level test (pooled Fisher + BH FDR)")
    p_test.add_argument("counts", help="Site counts TSV(.gz) from recount")
    p_test.add_argument("--min-cov", type=int, default=20, help="Minimum coverage per replicate (default: 20)")
    p_test.add_argument("--fdr", type=float, default=0.05, help="BH-adjusted P threshold (default: 0.05)")
    p_test.add_argument("--min-delta-pp", type=float, default=10.0, help="Minimum |delta| in percentage points (default: 10.0)")

    args = cli.parse_args()
    if args.cmd == "prep-bam":
        cmd_prep_bam(args)
    elif args.cmd == "discover":
        cmd_discover(args)
    elif args.cmd == "recount":
        cmd_recount(args)
    else:
        cmd_test(args)


if __name__ == "__main__":
    main()
