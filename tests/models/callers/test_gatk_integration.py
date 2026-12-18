"""Integration tests for real GATK calls on an isolated synthetic contig."""

from __future__ import annotations

import logging
import random
import shutil
import tarfile
from collections.abc import Iterator
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import pysam
import pytest

from mmalignments.models.artifacts import ArtifactSet
from mmalignments.models.callers.gatk import GATK
from mmalignments.models.elements import Element, FileSource, MappedElement, exists
from mmalignments.models.executor import Executor
from mmalignments.models.overlay import Par
from mmalignments.models.specs import Runnable


def _bam(folder: Path, sample: str, sequence: str, alt: str) -> MappedElement:
    """Write 60 single-end reads covering both targets, with four marked duplicates."""
    path = folder / f"{sample}.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "syn", "LN": len(sequence)}],
        "RG": [{"ID": sample, "SM": sample, "PL": "ILLUMINA", "LB": sample}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for i in range(60):
            start = 405 + i
            bases = list(sequence[start : start + 151])
            if sample == "tumor" and i % 3 == 0:
                bases[500 - start] = alt
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f"{sample}_{i}"
            read.query_sequence = "".join(bases)
            read.query_qualities = [40] * 151
            read.flag = (16 if i % 2 else 0) | (1024 if i % 15 == 0 else 0)
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigarstring = "151M"
            read.set_tag("RG", sample)
            bam.write(read)
    pysam.index(str(path))
    with pysam.AlignmentFile(path) as bam:
        reads = list(bam.fetch("syn", 500, 536))
        assert len(reads) == 60
        assert sum(r.is_duplicate for r in reads) == 4
        assert sum(r.query_sequence[500 - r.reference_start] == alt for r in reads) == (
            20 if sample == "tumor" else 0
        )
        assert all(
            r.query_sequence[535 - r.reference_start] == sequence[535] for r in reads
        )
    index = Path(str(path) + ".bai")
    return MappedElement(
        sample,
        exists((path, index)),
        FileSource(path).tag,
        ArtifactSet(path, primary_name="bam", index=index),
    )


@pytest.fixture
def dataset() -> Iterator[SimpleNamespace]:
    """Build deterministic indexed inputs without consulting any project data."""
    if not shutil.which("gatk"):
        pytest.fail("GATK integration requires gatk on PATH")
    root = Path(__file__).resolve().parents[2] / "testdata"
    root.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="gatk-", dir=root) as directory:
        folder = Path(directory)
        sequence = "".join(random.Random(12345).choices("ACGT", k=1200))
        fasta = folder / "ref.fa"
        fasta.write_text(f">syn\n{sequence}\n")
        pysam.faidx(str(fasta))
        fasta.with_suffix(".dict").write_text("@HD\tVN:1.6\n@SQ\tSN:syn\tLN:1200\n")
        bed = folder / "targets.bed"
        bed.write_text("syn\t350\t650\n")
        targets = Element(
            "targets",
            exists((bed,)),
            FileSource(bed).tag,
            ArtifactSet(bed, primary_name="bed"),
        )
        variants = {
            pos: (sequence[pos - 1], "TGCA"["ACGT".index(sequence[pos - 1])])
            for pos in (501, 536)
        }
        vcf = folder / "known.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=syn,length=1200>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            + "".join(
                f"syn\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\n"
                for pos, (ref, alt) in variants.items()
            )
        )
        compressed = Path(pysam.tabix_index(str(vcf), preset="vcf"))
        index = Path(str(compressed) + ".tbi")
        with pysam.VariantFile(compressed) as known:
            assert [(r.pos, r.alleles) for r in known.fetch("syn")] == list(
                variants.items()
            )
        print("TARGETS", variants)
        yield SimpleNamespace(
            folder=folder,
            fasta=fasta,
            targets=targets,
            variants=variants,
            known=FileSource({"vcf": compressed, "index": index}),
            tumor=_bam(folder, "tumor", sequence, variants[501][1]),
            normal=_bam(folder, "normal", sequence, variants[501][1]),
        )


def _linked_alleles(data: SimpleNamespace) -> Element:
    """Schedule creation of adjacent links for the VCF and its tabix index."""
    vcf = data.folder / "linked.vcf.gz"
    index = Path(str(vcf) + ".tbi")

    def link() -> None:
        vcf.symlink_to(data.known.vcf)
        index.symlink_to(data.known.index)

    return Element(
        "linked",
        Runnable(link, display="link known alleles"),
        data.known.tag,
        ArtifactSet(vcf, primary_name="vcf", index=index),
        pres=(data.known,),
    )


def _records(node: Element, data: SimpleNamespace) -> set[tuple[int, tuple[str, ...]]]:
    """Read through the declared index and report native per-sample values."""
    with pysam.VariantFile(node.vcf, index_filename=str(node.index)) as vcf:
        assert set(vcf.header.samples) == {"tumor", "normal"}
        records = list(vcf.fetch("syn", 350, 650))
        for record in records:
            print(
                "RECORD",
                node.vcf.name,
                record.pos,
                record.alleles,
                list(record.filter),
                {
                    sample: {key: fields.get(key) for key in ("GT", "AD", "DP", "AF")}
                    for sample, fields in record.samples.items()
                },
            )
        found = {(r.pos, r.alleles) for r in records}
        assert (501, data.variants[501]) in found
        assert found <= set(data.variants.items())
        supported = next(r for r in records if r.pos == 501)
        assert supported.samples["normal"]["GT"] == (0, 0)
        assert supported.samples["tumor"]["AD"][1] > 0
        if node.run.command[1] == "FilterMutectCalls":
            assert "PASS" in supported.filter
        return found


@pytest.mark.parametrize("mode", ["standard", "source", "element"])
def test_gatk_integration(dataset: SimpleNamespace, mode: str) -> None:
    """Run Mutect2 and FilterMutectCalls through the real Executor."""
    data = dataset
    gatk = GATK()
    executor = Executor(
        logger=logging.getLogger(__name__), cache_path=data.folder / "cache"
    )
    known = None
    if mode == "source":
        known = data.known
    elif mode == "element":
        known = _linked_alleles(data)
    options = (
        Par(
            disable_read_filter="NotDuplicateReadFilter",
            max_reads_per_alignment_start=0,
            pcr_indel_model="NONE",
        )
        if known
        else None
    )
    with executor.build():
        calls = gatk.mutect2(
            data.tumor,
            data,
            marked_normal=data.normal,
            targets_padded=data.targets,
            alleles=known,
            realigned_out=bool(known),
            par=options,
        )
        filtered = gatk.filter(calls, data)
        executor.run_targets([filtered], progress=False, continue_on_error=False)
    for node in executor.collect([filtered]):
        ok, reason = node.outputs_ok()
        assert ok, reason
    for node in (calls, filtered):
        assert node.run.last_result.returncode == 0
    assert calls.index == calls.tbi
    assert calls.stats.is_file()
    with tarfile.open(calls.f1r2) as archive:
        assert archive.getnames()
    cmd = calls.run.last_result.args
    if known:
        assert known in calls.pres
        assert cmd[cmd.index("--alleles") + 1] == str(known.vcf)
        assert known.index.is_file()
        assert {known.vcf.absolute(), known.index.absolute()} <= set(calls.inputs)
        if mode == "element":
            assert known.vcf.is_symlink() and known.index.is_symlink()
        for name, value in options.items():
            flag = "--" + name.replace("_", "-")
            assert cmd.count(flag) == 1 and cmd[cmd.index(flag) + 1] == str(value)
        with pysam.AlignmentFile(calls.realigned_bam) as bam:
            assert next(bam.fetch(until_eof=True), None) is not None
    else:
        assert "--alleles" not in cmd and "--bam-output" not in cmd
    print("OUTPUTS", mode, sorted(p.name for p in calls.vcf.parent.iterdir()))
    assert _records(calls, data) == _records(filtered, data)
    assert (
        "--normal-sample" in cmd and cmd[cmd.index("--normal-sample") + 1] == "normal"
    )
    if mode == "source":
        _check_cache(data, gatk, executor, calls, filtered, options)


def _check_cache(
    data: SimpleNamespace,
    gatk: GATK,
    executor: Executor,
    calls: Element,
    filtered: Element,
    options: Par,
) -> None:
    """Rebuild the DAG against the on-disk cache and change just duplicate handling."""
    cached = executor.load_cache(executor.signature_store_path)
    times = {path: path.stat().st_mtime_ns for path in (*calls.files, *filtered.files)}
    with pysam.VariantFile(calls.vcf) as vcf:
        including_duplicates = next(vcf.fetch("syn", 500, 501)).samples["tumor"]["AD"][
            1
        ]
    for repeat in (True, False):
        fresh = Executor(
            logger=logging.getLogger(__name__), cache_path=executor.main_dir
        )
        par = (
            options
            if repeat
            else Par(max_reads_per_alignment_start=0, pcr_indel_model="NONE")
        )
        with fresh.build():
            current = gatk.mutect2(
                data.tumor,
                data,
                marked_normal=data.normal,
                targets_padded=data.targets,
                alleles=data.known,
                realigned_out=True,
                par=par,
            )
            result = gatk.filter(current, data)
            assert current.is_done(cached[calls.key])[0] == repeat
            assert result.is_done(cached[filtered.key])[0] == repeat
            fresh.run_targets([result], progress=False, continue_on_error=False)
        for node in (current, result):
            if repeat:
                assert node.run.last_result is None
                assert all(
                    path.stat().st_mtime_ns == times[path] for path in node.files
                )
            else:
                assert node.run.last_result.returncode == 0
                assert node.outputs_ok()[0]
                _records(node, data)
    with pysam.VariantFile(current.vcf) as vcf:
        excluding_duplicates = next(vcf.fetch("syn", 500, 501)).samples["tumor"]["AD"][
            1
        ]
    assert excluding_duplicates < including_duplicates
