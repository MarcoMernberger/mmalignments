"""Standalone tumor-only SNV characterization with synthetic, single-end reads.

Run from the project root using ./.venv/bin/python. Results and commands are
written beside this script. Only the disposable input and run directory are removed.
"""

from __future__ import annotations

import csv
import gzip
import logging
import random
import shlex
import subprocess
from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from typing import NamedTuple

import pysam

from mmalignments.models.artifacts import ArtifactSet
from mmalignments.models.callers.gatk import GATK
from mmalignments.models.elements import FileSource, MappedElement, exists
from mmalignments.models.executor import Executor
from mmalignments.models.overlay import Par

HERE = Path(__file__).resolve().parent
DESIGN = {
    10: [0, 1, 2, 5],
    100: [0, 1, 2, 5, 10],
    1000: [0, 1, 2, 5, 10, 50, 100],
    10000: [0, 1, 5, 10, 50, 100],
    0: [0],
}


class Target(NamedTuple):
    """One biallelic SNV with a one-based position and assigned support."""

    pos: int
    ref: str
    alt: str
    depth: int
    count: int


def _inputs(folder: Path) -> tuple[list[Target], Path, Path, Path]:
    """Place independent substitutions 1 kb apart on a seeded random contig."""
    design = [(depth, n) for depth, counts in DESIGN.items() for n in counts]
    rng = random.Random(2731)
    sequence = "".join(rng.choices("ACGT", k=1000 * len(design)))
    complement = str.maketrans("ACGT", "TGCA")
    kmers = [sequence[i : i + 21] for i in range(len(sequence) - 20)]
    assert len({min(k, k.translate(complement)[::-1]) for k in kmers}) == len(kmers)
    fasta = folder / "ref.fa"
    fasta.write_text(f">syn\n{sequence}\n")
    pysam.faidx(str(fasta))
    fasta.with_suffix(".dict").write_text(
        f"@HD\tVN:1.6\n@SQ\tSN:syn\tLN:{len(sequence)}\n"
    )
    sites = []
    for i, (depth, count) in enumerate(design):
        pos = 501 + 1000 * i
        ref = sequence[pos - 1]
        sites.append(Target(pos, ref, ref.translate(complement), depth, count))
    vcf = folder / "known.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n" + f"##contig=<ID=syn,length={len(sequence)}>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(f"syn\t{s.pos}\t.\t{s.ref}\t{s.alt}\t.\tPASS\t.\n" for s in sites)
    )
    compressed = Path(pysam.tabix_index(str(vcf), preset="vcf"))
    with pysam.VariantFile(compressed) as known:
        assert [(r.pos, r.alleles) for r in known.fetch("syn")] == [
            (s.pos, (s.ref, s.alt)) for s in sites
        ]
    bam = folder / "tumor.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "syn", "LN": len(sequence)}],
        "RG": [{"ID": "tumor", "SM": "tumor", "PL": "ILLUMINA", "LB": "synthetic"}],
    }
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for s in sites:
            # Alternate strands and spread ALT observations across start positions.
            for i in sorted(range(s.depth), key=lambda x: x % 41):
                start = s.pos - 1 - 95 + i % 41
                bases = list(sequence[start : start + 151])
                if i < s.count:
                    bases[s.pos - 1 - start] = s.alt
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"site{s.pos}_{i}"
                read.query_sequence = "".join(bases)
                read.query_qualities = [40] * 151
                read.flag = 16 if i % 2 else 0
                read.reference_id = 0
                read.reference_start = start
                read.mapping_quality = 60
                read.cigarstring = "151M"
                read.set_tag("RG", "tumor")
                out.write(read)
    pysam.index(str(bam))
    return sites, fasta, bam, compressed


def _verify(sites: list[Target], fasta: Path, bam: Path) -> dict[int, tuple[int, ...]]:
    """Check all four strand-specific counts using independent Samtools pileup."""
    bed = bam.parent / "sites.bed"
    bed.write_text("".join(f"syn\t{s.pos - 1}\t{s.pos}\n" for s in sites))
    cmd = [
        "samtools",
        "mpileup",
        "-aa",
        "-B",
        "-d",
        "0",
        "-Q",
        "0",
        "-f",
        str(fasta),
        "-l",
        str(bed),
        str(bam),
    ]
    print(shlex.join(cmd))
    pileup = subprocess.run(cmd, text=True, capture_output=True, check=True)
    observed = {}
    for site, line in zip(sites, pileup.stdout.splitlines(), strict=True):
        chrom, pos, ref, depth, bases, _ = line.split("\t")
        assert (chrom, int(pos), ref, int(depth)) == (
            "syn",
            site.pos,
            site.ref,
            site.depth,
        ), line
        counts = Counter(bases)
        rf, rr, af, ar = (counts[b] for b in (".", ",", site.alt, site.alt.lower()))
        assert rf + rr == site.depth - site.count and af + ar == site.count, line
        assert rf + af == rr + ar and abs(af - ar) <= 1
        observed[site.pos] = (rf, rr, af, ar)
    return observed


def _read_vcf(path: Path) -> dict[tuple[int, str, str], dict[str, str]]:
    """Read exact serialized values, preserving absent and partial FORMAT fields."""
    records = {}
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#CHROM"):
                assert line.split()[9:] == ["tumor"]
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, status, _, keys, sample = line.rstrip().split(
                "\t"
            )
            assert chrom == "syn"
            fields = dict(zip(keys.split(":"), sample.split(":")))
            for i, allele in enumerate(alt.split(","), 1):
                key = (int(pos), ref, allele)
                if key in records:
                    raise ValueError(f"Duplicate record for {key}")

                def take(name: str, index: int = 0) -> str:
                    values = fields.get(name, ".").split(",")
                    return values[index] if index < len(values) else "."

                records[key] = dict(
                    GT=take("GT"),
                    AD_ref=take("AD"),
                    AD_alt=take("AD", i),
                    DP=take("DP"),
                    AF=take("AF", i - 1),
                    FILTER=status,
                )
    return records


def _report(
    sites: list[Target], verified: dict[int, tuple[int, ...]], raw: Path, filtered: Path
) -> None:
    """Left join targets to both VCFs, using NA for absent records and . for missing fields."""
    before, after = _read_vcf(raw), _read_vcf(filtered)
    rows = []
    for site in sites:
        key = site[:3]
        rf, rr, af, ar = verified[site.pos]
        row = dict(
            pos=site.pos,
            REF=site.ref,
            ALT=site.alt,
            expected_ref=site.depth - site.count,
            expected_alt=site.count,
            depth=site.depth,
            ref_fwd=rf,
            ref_rev=rr,
            alt_fwd=af,
            alt_rev=ar,
            emitted=key in before,
            in_filtered_vcf=key in after,
        )
        for prefix, records in [("", before), ("post_", after)]:
            for field in ("GT", "AD_ref", "AD_alt", "DP", "AF", "FILTER"):
                row[prefix + field] = records.get(key, {}).get(field, "NA")
        for field in ("AD_ref", "AD_alt", "DP"):
            expected = {
                "AD_ref": site.depth - site.count,
                "AD_alt": site.count,
                "DP": site.depth,
            }[field]
            row["delta_" + field] = (
                int(row[field]) - expected if row[field] not in ("NA", ".") else "NA"
            )
        row.update(
            AD_VAF="NA",
            AF_minus_VAF="NA",
            predicted_AF="NA",
            AF_minus_prediction="NA",
            prediction_within_rounding="NA",
        )
        if "NA" not in (row["delta_AD_ref"], row["delta_AD_alt"]):
            r, a = int(row["AD_ref"]), int(row["AD_alt"])
            pred = (a + 1) / (r + a + 2)
            row["predicted_AF"] = pred
            if r + a:
                row["AD_VAF"] = a / (r + a)
            if row["AF"] not in (".", "NA"):
                native = float(row["AF"])
                row["AF_minus_prediction"] = native - pred
                # Use the precision printed in this specific FORMAT/AF token.
                half_unit = 0.5 * 10 ** Decimal(row["AF"]).as_tuple().exponent
                row["prediction_within_rounding"] = abs(native - pred) <= half_unit
                if r + a:
                    row["AF_minus_VAF"] = native - a / (r + a)
        rows.append(row)
    print(
        "Additional records:", (before.keys() | after.keys()) - {s[:3] for s in sites}
    )
    with (HERE / "results.tsv").open("w", newline="") as out:
        writer = csv.DictWriter(
            out, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    """Run a fresh synthetic study and export observations and executed commands."""
    root = HERE.parents[2] / "testdata"
    root.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="snv-study-", dir=root) as tmp:
        folder = Path(tmp)
        sites, fasta, bam, vcf = _inputs(folder)
        verified = _verify(sites, fasta, bam)
        index = Path(str(bam) + ".bai")
        tumor = MappedElement(
            "tumor",
            exists((bam, index)),
            FileSource(bam).tag,
            ArtifactSet(bam, primary_name="bam", index=index),
        )
        known = FileSource({"vcf": vcf, "index": Path(str(vcf) + ".tbi")})
        reference = SimpleNamespace(fasta=fasta)
        gatk = GATK()
        print("GATK", gatk.version)
        executor = Executor(
            logger=logging.getLogger(__name__), cache_path=folder / "cache"
        )
        with executor.build():
            calls = gatk.mutect2(
                tumor,
                reference,
                alleles=known,
                f1r2_tar_gz=False,
                par=Par(
                    max_reads_per_alignment_start=0,
                    disable_read_filter="NotDuplicateReadFilter",
                    pcr_indel_model="NONE",
                ),
            )
            filtered = gatk.filter(calls, reference)
            executor.run_targets([filtered], progress=False, continue_on_error=False)
        for node in (calls, filtered):
            node.run.last_result.check_returncode()
            assert node.outputs_ok()[0]
        _report(sites, verified, calls.vcf, filtered.vcf)


if __name__ == "__main__":
    log = StringIO()
    try:
        with redirect_stdout(log):
            main()
    finally:
        print(log.getvalue())
    (HERE / "commands.txt").write_text(log.getvalue())
