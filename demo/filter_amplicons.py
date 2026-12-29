"""Keep reads whose primary alignment spans the modeled junction in this assay."""
import argparse
import gzip
import re
import subprocess
import sys


def spans(row):
    """Require a reference span extending at least 30 bases to either side."""
    if int(row[1]) & 4:
        return False
    name = row[2]
    if name == "Unedited_ref":
        boundary = 60
    else:
        boundary = int(re.search(r"_j(\d+)", name).group(1))
    start = int(row[3]) - 1
    end = start + sum(int(n) for n in re.findall(r"(\d+)[MDN=X]", row[5]))
    return start <= boundary - 30 and end >= boundary + 30


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq")
    parser.add_argument("reference")
    args = parser.parse_args()
    cmd = ["minimap2", "-ax", "map-ont", "-t", "4", "--secondary=no",
           args.reference, args.fastq]
    with gzip.open(args.fastq, "rt", encoding="ascii") as reads, \
            subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
        rows = (line.split("\t", 6) for line in proc.stdout if not line.startswith("@"))
        primary = (row for row in rows if not int(row[1]) & (256 | 2048))
        records = zip(reads, reads, reads, reads, strict=True)
        for row, record in zip(primary, records, strict=True):
            header, sequence, plus, quality = record
            if (not header.startswith("@") or header.split()[0][1:] != row[0]
                    or not plus.startswith("+") or len(sequence.strip()) != len(quality.strip())):
                raise ValueError(f"FASTQ/SAM mismatch for {row[0]}")
            if spans(row):
                sys.stdout.writelines(record)
    if proc.returncode:
        raise SystemExit(f"minimap2 exited with status {proc.returncode}")


if __name__ == "__main__":
    main()
