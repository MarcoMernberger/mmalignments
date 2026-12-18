"""Standalone paired-end tumor-only SNV study. Run from the project root."""

from __future__ import annotations

import csv
import logging
import random
import shlex
import subprocess
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from typing import NamedTuple

import pysam
from mutect2_snv import _read_vcf

from mmalignments.models.artifacts import ArtifactSet
from mmalignments.models.callers.gatk import GATK
from mmalignments.models.elements import FileSource, MappedElement, exists
from mmalignments.models.executor import Executor
from mmalignments.models.overlay import Out, Par

HERE = Path(__file__).resolve().parent
LENGTH = 150


class Case(NamedTuple):
    """Design for a single locus. ALT counts exclude discordant fragments."""

    layout: str
    depth: int
    alt: int
    discordant: int = 0
    q_alt: int = 40
    q_ref: int = 40
    dup_alt: int = 0
    dup_ref: int = 0


CASES = (
    [
        Case(layout, depth, alt)
        for layout in ("separate", "overlap", "fixed")
        for depth in (100, 1000)
        for alt in (0, 1, 5, depth // 10)
    ]
    + [
        # Four additional randomized placements for low counts and 10% at fixed starts.
        Case("fixed", 1000, alt)
        for _ in range(4)
        for alt in (1, 5, 100)
    ]
    + [
        Case("discordant", 100, 0, 5),
        Case("discordant", 1000, 5, 10),
        Case("discordant", 1000, 5, 10, 40, 30),
        Case("discordant", 1000, 5, 10, 30, 40),
        Case("mixed_alt_overlap", 1000, 5),
        Case("mixed_ref_overlap", 1000, 5),
        Case("duplicates", 100, 1, dup_alt=1, dup_ref=19),
        Case("duplicates", 1000, 5, dup_alt=4, dup_ref=196),
        Case("duplicates", 1000, 100, dup_alt=20, dup_ref=180),
        Case("duplicates", 1000, 100, dup_ref=200),
    ]
)
RUNS = (("retain", 0, False), ("cap50", 50, False), ("exclude_dup", 0, True))


def _write_pairs(
    bam: pysam.AlignmentFile,
    seq: str,
    pos: int,
    alt: str,
    case: Case,
    rng: random.Random,
) -> None:
    """Generate inward-facing pairs, with alignment-oriented sequence in BAM."""
    pairs = []
    order = list(range(case.depth))
    rng.shuffle(order)
    for i in order:
        is_alt = i < case.alt
        conflict = case.alt <= i < case.alt + case.discordant
        duplicate = i < case.dup_alt or i >= case.depth - case.dup_ref
        overlap = case.layout != "separate"
        if case.layout.startswith("mixed"):
            overlap = is_alt == (case.layout == "mixed_alt_overlap")
        jitter = rng.randint(-20, 20) if case.layout in ("separate", "overlap") else 0
        insert = 210 if overlap else 360
        left = pos - 1 - (105 if overlap else 75) + jitter
        right = left + insert - LENGTH
        for side, start in enumerate((left, right)):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f"p{pos}_{i}"
            read.flag = ((99, 147) if i % 2 == 0 else (163, 83))[side] | (
                1024 if duplicate else 0
            )
            read.reference_id = read.next_reference_id = 0
            read.reference_start = start
            read.next_reference_start = left if side else right
            read.template_length = -insert if side else insert
            read.mapping_quality = 60
            read.cigarstring = "150M"
            bases = list(seq[start : start + LENGTH])
            quals = [40] * LENGTH
            offset = pos - 1 - start
            if 0 <= offset < LENGTH:
                # Alternate the ALT strand and which mate supplies it.
                carries = is_alt or (conflict and side == ((i // 2) % 2))
                if carries:
                    bases[offset] = alt
                if conflict:
                    quals[offset] = case.q_alt if carries else case.q_ref
            read.query_sequence = "".join(bases)
            read.query_qualities = quals
            read.set_tag("RG", "tumor")
            pairs.append(read)
    for read in sorted(pairs, key=lambda x: x.reference_start):
        bam.write(read)


def _inputs(folder: Path) -> tuple[Path, Path, Path, dict[int, tuple[str, str]]]:
    """Build the indexed reference, sorted paired BAM and indexed PASS resource."""
    rng = random.Random(17091)
    seq = "".join(rng.choices("ACGT", k=1000 * len(CASES)))
    complement = str.maketrans("ACGT", "TGCA")
    kmers = [seq[i : i + 21] for i in range(len(seq) - 20)]
    assert len({min(k, k.translate(complement)[::-1]) for k in kmers}) == len(kmers)
    fasta = folder / "ref.fa"
    fasta.write_text(f">syn\n{seq}\n")
    pysam.faidx(str(fasta))
    fasta.with_suffix(".dict").write_text(f"@HD\tVN:1.6\n@SQ\tSN:syn\tLN:{len(seq)}\n")
    path = folder / "tumor.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "syn", "LN": len(seq)}],
        "RG": [{"ID": "tumor", "SM": "tumor", "PL": "ILLUMINA", "LB": "synthetic"}],
    }
    sites = {}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for i, case in enumerate(CASES):
            pos = 501 + i * 1000
            ref = seq[pos - 1]
            alt = ref.translate(complement)
            sites[pos] = ref, alt
            _write_pairs(bam, seq, pos, alt, case, rng)
    pysam.index(str(path))
    vcf = folder / "known.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n" + f"##contig=<ID=syn,length={len(seq)}>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(
            f"syn\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\n"
            for pos, (ref, alt) in sites.items()
        )
    )
    resource = Path(pysam.tabix_index(str(vcf), preset="vcf"))
    with pysam.VariantFile(resource) as known:
        assert {rec.pos: rec.alleles for rec in known.fetch("syn")} == sites
    return fasta, path, resource, sites


def _verify(fasta: Path, path: Path, sites: dict[int, tuple[str, str]]) -> list[dict]:
    """Compare Samtools raw pileups with independent mate grouping by query name."""
    bed = path.parent / "targets.bed"
    bed.write_text("".join(f"syn\t{p - 1}\t{p}\n" for p in sites))
    cmd = [
        "samtools",
        "mpileup",
        "-x",
        "--ff",
        "UNMAP,SECONDARY,QCFAIL",
        "-B",
        "-d",
        "0",
        "-Q",
        "0",
        "-f",
        str(fasta),
        "-l",
        str(bed),
        str(path),
    ]
    print(shlex.join(cmd), flush=True)
    lines = subprocess.run(
        cmd, text=True, capture_output=True, check=True
    ).stdout.splitlines()
    rows = []
    with pysam.AlignmentFile(path) as bam:
        for case, pos, line in zip(CASES, sites, lines, strict=True):
            ref, alt = sites[pos]
            contig, location, base, depth, bases, _ = line.split("\t")
            assert (contig, int(location), base) == ("syn", pos, ref)
            nr = bases.count(".") + bases.count(",")
            na = bases.upper().count(alt)
            assert nr + na == int(depth)
            pairs = defaultdict(list)
            for read in bam.fetch("syn", pos - 501, pos + 499):
                assert read.is_proper_pair and read.mapping_quality == 60
                pairs[read.query_name].append(read)
            counts = Counter()
            starts = set()
            for left, right in pairs.values():
                assert (
                    left.is_read1 != right.is_read1 and left.is_read2 != right.is_read2
                )
                assert not left.is_reverse and right.is_reverse
                assert left.mate_is_reverse and not right.mate_is_reverse
                assert left.next_reference_start == right.reference_start
                assert right.next_reference_start == left.reference_start
                assert (
                    left.template_length
                    == -right.template_length
                    == right.reference_end - left.reference_start
                )
                assert left.is_duplicate == right.is_duplicate
                starts.add(left.reference_start)
                evidence = []
                for read in (left, right):
                    if read.reference_start <= pos - 1 < read.reference_end:
                        offset = pos - 1 - read.reference_start
                        evidence.append(
                            (read.query_sequence[offset], read.query_qualities[offset])
                        )
                alleles = {b for b, q in evidence}
                assert alleles and alleles <= {ref, alt}
                if len(alleles) == 2:
                    assert dict(evidence) == {alt: case.q_alt, ref: case.q_ref}
                    kind = "discordant"
                else:
                    kind = ("single_" if len(evidence) == 1 else "both_") + (
                        "alt" if alt in alleles else "ref"
                    )
                counts[kind] += 1
                if left.is_duplicate:
                    counts["dup_" + kind] += 1
            r = counts["single_ref"] + counts["both_ref"]
            a = counts["single_alt"] + counts["both_alt"]
            d = counts["discordant"]
            assert (len(pairs), r, a, d) == (
                case.depth,
                case.depth - case.alt - case.discordant,
                case.alt,
                case.discordant,
            )
            assert nr == r + counts["both_ref"] + d and na == a + counts["both_alt"] + d
            assert (counts["dup_both_ref"], counts["dup_both_alt"]) == (
                case.dup_ref,
                case.dup_alt,
            )
            dup = case.dup_ref + case.dup_alt
            rows.append(
                dict(
                    pos=pos,
                    REF=ref,
                    ALT=alt,
                    layout=case.layout,
                    reads=2 * len(pairs),
                    fragments=len(pairs),
                    left_starts=len(starts),
                    covering_reads=nr + na,
                    ref_reads=nr,
                    alt_reads=na,
                    single_ref=counts["single_ref"],
                    single_alt=counts["single_alt"],
                    concordant_ref=counts["both_ref"],
                    concordant_alt=counts["both_alt"],
                    discordant=d,
                    discordant_Qref=case.q_ref if d else None,
                    discordant_Qalt=case.q_alt if d else None,
                    dup_reads=2 * dup,
                    dup_fragments=dup,
                    dup_ref=case.dup_ref,
                    dup_alt=case.dup_alt,
                    read_vaf=na / (nr + na),
                    fragment_vaf=None if d else a / len(pairs),
                    resolved_only_vaf=a / (r + a),
                )
            )
    return rows


def _run(
    folder: Path,
    gatk: GATK,
    tumor: MappedElement,
    fasta: Path,
    known: FileSource,
    run: str,
    cap: int,
    exclude: bool,
    rows: list[dict],
) -> list[dict]:
    """Execute the actual wrappers and retain a row even for absent calls."""
    executor = Executor(
        logger=logging.getLogger(__name__), cache_path=folder / run / "cache"
    )
    reference = SimpleNamespace(fasta=fasta)
    options = Par(max_reads_per_alignment_start=cap, pcr_indel_model="NONE")
    if not exclude:
        options = options.override(disable_read_filter="NotDuplicateReadFilter")
    print("RUN", run, flush=True)
    with executor.build():
        calls = gatk.mutect2(
            tumor,
            reference,
            alleles=known,
            f1r2_tar_gz=False,
            out=Out(folder=folder / run),
            par=options,
        )
        filtered = gatk.filter(calls, reference)
        executor.run_targets([filtered], progress=False, continue_on_error=False)
    for node in (calls, filtered):
        node.run.last_result.check_returncode()
        assert node.outputs_ok()[0]
    raw, post = _read_vcf(calls.vcf), _read_vcf(filtered.vcf)
    result = []
    for row in rows:
        key = (row["pos"], row["REF"], row["ALT"])
        obs = dict(
            run=run,
            cap=cap,
            exclude_duplicates=exclude,
            **row,
            emitted=key in raw,
            in_filtered_vcf=key in post,
        )
        for prefix, records in [("", raw), ("post_", post)]:
            for field in ("GT", "AD_ref", "AD_alt", "DP", "AF", "FILTER"):
                obs[prefix + field] = records.get(key, {}).get(field, "NA")
        obs.update(
            AD_VAF=None,
            delta_read_pp=None,
            delta_fragment_pp=None,
            delta_resolved_pp=None,
            delta_alt_reads=None,
            delta_alt_fragments=None,
        )
        if all(obs[k] not in ("NA", ".") for k in ("AD_ref", "AD_alt")):
            r, a = int(obs["AD_ref"]), int(obs["AD_alt"])
            obs["delta_alt_reads"] = a - row["alt_reads"]
            if not row["discordant"]:
                obs["delta_alt_fragments"] = (
                    a - row["single_alt"] - row["concordant_alt"]
                )
            if r + a:
                obs["AD_VAF"] = a / (r + a)
                for key, baseline in [
                    ("read", "read_vaf"),
                    ("fragment", "fragment_vaf"),
                    ("resolved", "resolved_only_vaf"),
                ]:
                    if row[baseline] is not None:
                        obs[f"delta_{key}_pp"] = 100 * (obs["AD_VAF"] - row[baseline])
        result.append({k: "NA" if v is None else v for k, v in obs.items()})
    return result


def main() -> None:
    """Generate and verify one paired BAM, then run three controlled settings."""
    root = HERE.parents[2] / "testdata"
    root.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="paired-snv-", dir=root) as tmp:
        folder = Path(tmp)
        fasta, bam, vcf, sites = _inputs(folder)
        rows = _verify(fasta, bam, sites)
        print("Verified", len(rows), "sites", flush=True)
        index = Path(str(bam) + ".bai")
        tumor = MappedElement(
            "tumor",
            exists((bam, index)),
            FileSource(bam).tag,
            ArtifactSet(bam, primary_name="bam", index=index),
        )
        known = FileSource({"vcf": vcf, "index": Path(str(vcf) + ".tbi")})
        gatk = GATK()
        print("GATK", gatk.version, flush=True)
        results = []
        for run, cap, exclude in RUNS:
            results.extend(
                _run(folder, gatk, tumor, fasta, known, run, cap, exclude, rows)
            )
        with (HERE / "paired_results.tsv").open("w", newline="") as out:
            writer = csv.DictWriter(
                out, fieldnames=results[0].keys(), delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(results)


if __name__ == "__main__":
    with (HERE / "paired_commands.txt").open("w") as log, redirect_stdout(log):
        main()
