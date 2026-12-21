"""Synthetic DAG and reporting tests for PCR model comparison."""

import gzip
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pysam
import pytest

from mmalignments.models.aligners.bcftools import BCFtools
from mmalignments.models.artifacts import ArtifactSet
from mmalignments.models.callers.gatk import GATK
from mmalignments.models.callers.pcr_comparison import compare_pcr_models
from mmalignments.models.elements import Element, FileSource, MappedElement
from mmalignments.models.executor import Executor
from mmalignments.models.specs import Runnable


@pytest.mark.parametrize("empty", [False, True])
def test_comparison(tmp_path: Path, empty: bool) -> None:
    """Exercise graph construction and all Python runners with synthetic calls."""
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">2\nACGTAAAAAACT\n")
    pysam.faidx(str(fasta))
    bed = tmp_path / "regions.bed"
    bed.write_text("2\t0\t12\n")
    manual = tmp_path / "manual.tsv"
    manual.write_text(
        "chrom\tpos\tref\talt\treason\n" + ("" if empty else "2\t3\tG\tA\tmanual\n")
    )
    bam = tmp_path / "S.bam"
    tag = FileSource(bam).tag
    mapped = MappedElement(
        "S",
        Runnable(lambda: None, ["synthetic"]),
        tag,
        ArtifactSet(bam, primary_name="bam"),
    )
    idx = Element(
        "index",
        Runnable(lambda: None, ["synthetic"]),
        tag,
        ArtifactSet(tmp_path / "S.bai", primary_name="bai"),
    )
    other = FileSource(tmp_path / "T.bam").tag
    second = MappedElement(
        "T",
        Runnable(lambda: None, ["synthetic"]),
        other,
        ArtifactSet(tmp_path / "T.bam", primary_name="bam"),
    )
    second_idx = Element(
        "index_T",
        Runnable(lambda: None, ["synthetic"]),
        other,
        ArtifactSet(tmp_path / "T.bai", primary_name="bai"),
    )
    executor = Executor(cache_path=tmp_path / "cache")
    with executor.build():
        report = compare_pcr_models(
            GATK(primary_binary="gatk", version="4.7.0.0"),
            BCFtools(primary_binary="bcftools", version="1.24"),
            SimpleNamespace(fasta=fasta),
            FileSource(bed),
            {"S": mapped, "T": second},
            {"S": idx, "T": second_idx},
            block="b",
            outdir=tmp_path,
            manual=manual,
        )
    nodes = executor.collect([report])
    executor.check_duplicate_outputs(nodes)
    raw = [e for e in nodes if "--pcr-indel-model" in e.run.command]
    assert len(raw) == 12
    assert all("--f1r2-tar-gz" not in e.run.command for e in raw)
    assert all("LearnReadOrientationModel" not in e.run.command for e in nodes)
    assert all((idx if e.tag.root == "S" else second_idx) in e.pres for e in raw)
    forced = [e for e in raw if "--alleles" in e.run.command]
    assert len(forced) == 6
    assert (
        len({e.run.command[e.run.command.index("--alleles") + 1] for e in forced}) == 1
    )
    assert {
        e.run.command[e.run.command.index("--pcr-indel-model") + 1] for e in forced
    } == {"NONE", "CONSERVATIVE", "AGGRESSIVE"}
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"

    for node in nodes:
        if "::normalize::" in node.key and node.file.name.endswith(".vcf.gz"):
            stage = node.file.parent.parent.name
            model = node.file.parent.parent.parent.name
            records = ""
            if not empty and node.tag.root == "S":
                if stage == "force" or model == "NONE":
                    records += (
                        "2\t1\t.\tA\tT\t.\tPASS\tTLOD=10\tFAD:PGT:PS\t90,10:0|1:1\n"
                    )
                if model == "CONSERVATIVE" or (stage == "force" and model == "NONE"):
                    counts = "95,5" if model == "NONE" else "96,4"
                    records += f"2\t4\t.\tTA\tT\t.\tPASS\tTLOD=20\tFAD:PGT:PS\t{counts}:0|1:1\n"
            with gzip.open(node.file, "wt") as handle:
                if model == "NONE" and stage == "force":
                    records = records.replace("95,5:0|1", "95,5:1|0")
                handle.write(header.replace("\tS\n", f"\t{node.tag.root}\n") + records)
    shared = report.pres[0].pres[0]
    for manifest in shared.pres:
        manifest.run()
    shared.run()
    sites = next(e for e in nodes if e.file.name == "shared_candidates.vcf.gz")
    sites.run()
    for arm in report.pres:
        arm.run()
    report.run()
    summary = pd.read_table(report.summary.resolve())
    assert len(summary) == 6
    assert report.html.stat().st_size > 10000
    paired = pd.read_table(report.file)
    if empty:
        assert paired.empty and summary.candidates.sum() == 0
        return
    assert len(paired) == 18
    assert paired[paired["sample"] == "T"].vaf_percent.isna().all()
    paired = paired[paired["sample"] == "S"]
    indels = paired[paired.variant_class == "indel"].set_index("model")
    assert indels.loc["NONE", "delta_vaf_pp"] == 1
    assert indels.loc["NONE", "phase_changed"]
    assert indels.loc["NONE", "pass_sample_count"] == 0
    assert indels.loc["CONSERVATIVE", "max_homopolymer"] == 6
    assert pd.isna(indels.loc["AGGRESSIVE", "delta_vaf_pp"])
    assert indels.loc["AGGRESSIVE", "representation"] == "missing"
    assert summary.pass_snv.sum() == 1 and summary.pass_indel.sum() == 1
