"""Count chimeric junction support and call recurrent sites from passed Arriba fusion calls.

Two subcommands are provided:
  - count     : Count oriented construct-host junction support for one library from
                passed Arriba calls, separating optional on-target host sites and
                excluding host flanks present in competing construct sequences.
  - summarize : Combine per-replicate JSON outputs from `count` and identify
                recurrent sites supported by >= min-support split reads in all
                biological replicates (default: 3 replicates, >= 3 reads each).
"""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import re


def rows(path, columns):
    with open(path, encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not set(columns.split()) <= set(reader.fieldnames or ()):
            raise ValueError(f"Expected TSV columns: {columns}")
        yield from reader


def constructs(path):
    entries, current = [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current:
                    entries.append("".join(current))
                current = []
            elif line:
                current.append(line.upper())
    if current:
        entries.append("".join(current))
    if not entries or not all(re.fullmatch("[ACGTRYSWKMBDHVN]+", seq) for seq in entries):
        raise ValueError("Expected construct DNA in FASTA format")
    return entries


def count_library(calls, endpoints, maps, tips, direction, assay, on_target_sites=None):
    on_target_set = set(on_target_sites or ())
    off_target_by_site, on_target_by_site = Counter(), Counter()
    seen = set()
    libraries = set()
    for row in calls:
        if row.get("sample"):
            libraries.add(row["sample"])
            if len(libraries) > 1:
                raise ValueError("Use one library per invocation")
        endpoint_sides = [
            i for i in (1, 2)
            if (row[f"breakpoint{i}"], row[f"direction{i}"]) in endpoints
        ]
        if len(endpoint_sides) != 1:
            continue
        partner = endpoint_sides[0]
        h = 3 - partner
        end = (row[f"breakpoint{partner}"], row[f"direction{partner}"])
        split = [int(row[f"split_reads{i}"]) for i in (1, 2)]
        if min(split) < 0:
            raise ValueError("Negative split support")
        support = sum(split)
        if support == 0:
            continue
        host_direction = row[f"direction{h}"]
        if host_direction not in {"upstream", "downstream"}:
            raise ValueError("Unknown host breakpoint direction")
        positive = "downstream" if direction == "3p" else "upstream"
        strand = "+" if host_direction == positive else "-"
        site = f"{row[f'breakpoint{h}']}:{strand}"
        if assay == "endogenous":
            transcript = row["fusion_transcript"]
            read_ids = row["read_identifiers"]
            if read_ids in {"", ".", "-"}:
                raise ValueError("Endogenous deduplication requires Arriba read identifiers")
            key = (site, end, tuple(sorted(read_ids.split(","))), transcript, support)
            if key in seen:
                continue
            seen.add(key)
            if site in on_target_set:
                on_target_by_site[site] += support
                continue
            sides = transcript.upper().split("|")
            if len(sides) < 2:
                raise ValueError("Fusion transcript lacks the breakpoint separator")
            flank = re.search(r"[ACGT]{30}$", sides[0]) if h == 1 else re.match(r"[ACGT]{30}", sides[-1])
            tip = flank.group() if flank else ""
        else:
            if site in on_target_set:
                on_target_by_site[site] += support
                continue
            tip = tips.get(site, "")
        if not re.fullmatch("[ACGT]{30}", tip):
            raise ValueError(f"Missing unambiguous 30 nt host flank at {site}")
        reverse = tip.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        if not any(tip in seq or reverse in seq for seq in maps):
            off_target_by_site[site] += support
    result = {
        "chimeric_split_support": sum(off_target_by_site.values()),
        "support_by_host_site": dict(off_target_by_site),
    }
    if on_target_set:
        result["on_target_split_support"] = sum(on_target_by_site.values())
        result["on_target_by_host_site"] = dict(on_target_by_site)
    return result


def summarize_replicates(json_paths, min_support=3, min_replicates=3):
    if min_support < 1:
        raise ValueError("--min-support must be >= 1")
    if min_replicates < 2:
        raise ValueError("--min-replicates must be >= 2")
    resolved = [Path(p).resolve() for p in json_paths]
    if len(set(resolved)) != len(resolved):
        raise ValueError("Duplicate replicate file paths provided to summarize")
    if len(resolved) < min_replicates:
        raise ValueError(f"Expected at least {min_replicates} distinct replicate files, got {len(resolved)}")

    rep_maps = []
    all_sites = set()
    for p in resolved:
        data = json.loads(p.read_text(encoding="utf-8"))
        if not isinstance(data, dict) or "support_by_host_site" not in data or not isinstance(data["support_by_host_site"], dict):
            raise ValueError(f"Missing required 'support_by_host_site' object in {p.name}")
        site_map = {k: int(v) for k, v in data["support_by_host_site"].items()}
        rep_maps.append((p.stem, site_map))
        all_sites.update(site_map.keys())

    sites_out = []
    recurrent = []
    for site in sorted(all_sites):
        supports = [m.get(site, 0) for _, m in rep_maps]
        is_rec = all(s >= min_support for s in supports)
        entry = {
            "host_site": site,
            "replicate_supports": supports,
            "total_support": sum(supports),
            "recurrent": is_rec,
        }
        sites_out.append(entry)
        if is_rec:
            recurrent.append(entry)
    return {
        "replicates": [name for name, _ in rep_maps],
        "min_support_per_replicate": min_support,
        "recurrent_site_count": len(recurrent),
        "recurrent_sites": recurrent,
        "all_sites": sites_out,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="cmd", required=True)

    p_cnt = sub.add_parser("count", help="Count chimeric junction support for one library")
    p_cnt.add_argument("assay", choices=["reporter", "endogenous"])
    p_cnt.add_argument("direction", choices=["3p", "5p"])
    p_cnt.add_argument("calls")
    p_cnt.add_argument("endpoints")
    p_cnt.add_argument("constructs")
    p_cnt.add_argument("--host-tips", help="Required for reporter calls")
    p_cnt.add_argument(
        "--on-target-site",
        action="append",
        default=[],
        help="Oriented host on-target site (chr:pos:strand) to separate from off-target counts (repeatable)",
    )

    p_sum = sub.add_parser("summarize", help="Combine replicate JSON outputs and identify recurrent sites")
    p_sum.add_argument("replicates", type=Path, nargs="+", help="Per-replicate JSON files produced by `count`")
    p_sum.add_argument("--min-support", type=int, default=3, help="Minimum split reads in every replicate (default: 3)")
    p_sum.add_argument("--min-replicates", type=int, default=3, help="Minimum number of distinct replicate files (default: 3)")

    args = cli.parse_args()
    if args.cmd == "summarize":
        print(json.dumps(summarize_replicates(args.replicates, min_support=args.min_support, min_replicates=args.min_replicates), indent=2))
        return

    if args.assay == "reporter" and not args.host_tips:
        cli.error("Reporter calls require --host-tips")
    tips = {}
    if args.host_tips:
        for r in rows(args.host_tips, "host_site sequence"):
            tip = r["sequence"].upper()
            if tips.setdefault(r["host_site"], tip) != tip:
                cli.error("Conflicting host flanks for one oriented site")
    ends = {(r["breakpoint"], r["direction"]) for r in rows(args.endpoints, "breakpoint direction")}
    if not ends or any(d not in {"upstream", "downstream"} for _, d in ends):
        cli.error("Supply the verified construct end(s) with upstream or downstream orientation")
    fields = "breakpoint1 breakpoint2 direction1 direction2 split_reads1 split_reads2"
    if args.assay == "endogenous":
        fields += " fusion_transcript read_identifiers"
    print(
        json.dumps(
            count_library(
                rows(args.calls, fields),
                ends,
                constructs(args.constructs),
                tips,
                args.direction,
                args.assay,
                on_target_sites=args.on_target_site,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
