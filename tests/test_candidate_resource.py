"""Synthetic two-stage calling and reporting checks."""

from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pysam
import pytest

from mmalignments.models.aligners.bcftools import BCFtools
from mmalignments.models.aligners.pysam import Pysam
from mmalignments.models.artifacts import ArtifactSet
from mmalignments.models.callers.candidates import candidate_resource
from mmalignments.models.callers.gatk import GATK
from mmalignments.models.elements import FileSource, MappedElement
from mmalignments.models.executor import Executor
from mmalignments.models.overlay import Out
from mmalignments.models.specs import Runnable


def test_graph(tmp_path: Path) -> None:
    """Build both stages in one registry and verify their dependencies."""
    g = GATK(primary_binary="gatk", version="4.7.0.0")
    b = BCFtools(primary_binary="bcftools", version="1.24")
    r = SimpleNamespace(fasta=tmp_path / "ref.fa")
    t = MappedElement(
        "tumor",
        Runnable(lambda: None, ["synthetic"]),
        FileSource(tmp_path / "tumor.bam").tag,
        ArtifactSet(tmp_path / "tumor.bam", primary_name="bam"),
    )
    executor = Executor(cache_path=tmp_path / "cache")
    with executor.build():
        first = b.normalize(g.filter(g.mutect2(t, r), r), r)
        table = Pysam().collect_mutations(
            [first], samples=["tumor"], block="a", outdir=tmp_path
        )
        sites = g.create_candidate_vcf(
            table, r, targets=FileSource(tmp_path / "test.bed")
        )
        out = Out(folder=tmp_path / "force")
        calls = g.mutect2(t, r, alleles=sites, out=out)
        second = b.normalize(g.filter(calls, r, out=out), r, out=out)
        counts = g.mutationcount(table, [second], discovery=[first], block="a")
    assert first.key != second.key
    assert sites.index in calls.inputs and sites.vcf in calls.inputs
    assert first in counts.pres and second in counts.pres
    assert counts.evidence.resolve().name == "a_events.tsv"
    executor.check_duplicate_outputs(executor.collect([counts]))


def test_resource(tmp_path: Path) -> None:
    """Validate reference order, spans, deduplication and indexed empty sets."""
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">2\nACGT\n>1\nCCCC\n")
    pysam.faidx(str(fasta))
    table = tmp_path / "sites.tsv"
    bed = tmp_path / "sites.bed"
    bed.write_text("1\t0\t4\n2\t0\t4\n")
    vcf = tmp_path / "sites.vcf.gz"
    header = "chrom\tpos\tref\talt\n"
    table.write_text(header + "1\t1\tC\tT\n2\t2\tCG\tC\n2\t2\tCG\tTT\n2\t2\tCG\tC\n")
    write = candidate_resource(table, fasta, vcf, bed)
    write()
    with pysam.VariantFile(str(vcf)) as reader:
        assert [(x.contig, x.alts) for x in reader.fetch()] == [
            ("2", ("C", "TT")),
            ("1", ("T",)),
        ]
        assert len(list(reader.fetch("2", 1, 3))) == 1
    bed.write_text("1\t0\t4\n2\t0\t2\n")
    with pytest.raises(ValueError, match="outside targets"):
        write()
    table.write_text(header + "1\t1\tA\tT\n")
    with pytest.raises(ValueError, match="Reference mismatch"):
        write()
    table.write_text(header)
    write()
    with pysam.VariantFile(str(vcf)) as reader:
        assert not list(reader.fetch("1"))


def test_components(tmp_path: Path) -> None:
    """Keep marginal support separate from joint measurements."""
    table = tmp_path / "manifest.tsv"
    table.write_text(
        "block\tmutation_id\tchrom\tpos\tref\talt\na\tm1\t2\t1\tACGT\tTCG\n"
    )
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    discovery = tmp_path / "discovery.vcf"
    discovery.write_text(
        header + "2\t1\t.\tACGT\tTCG\t.\tweak_evidence\tTLOD=2\tFAD\t30,1\n"
    )
    force = tmp_path / "force.vcf"
    counts = tmp_path / "counts.tsv"
    events = tmp_path / "events.tsv"
    for phase, state in [
        ("0|1", "phased_components"),
        ("1|0", "components_unresolved"),
    ]:
        force.write_text(
            header
            + "2\t1\t.\tA\tT\t.\tPASS\tTOTAL_AD=50\tAD:FAD:PGT:PS\t30,2:15,1:0|1:1\n"
            + f"2\t3\t.\tGT\tG\t.\tPASS\t.\tFAD:PGT:PS\t15,1:{phase}:1\n"
        )
        GATK.__new__(GATK).count_vaf_from_vcf(
            [force],
            table,
            tmp_path / "matrix.tsv",
            counts,
            discovery_paths=[discovery],
            evidence_path=events,
        )()
        row = pd.read_table(counts).iloc[0]
        assert row.representation == state and pd.isna(row.vaf_percent)
        assert (
            row.discovery_mutect_filter == "weak_evidence" and row.discovery_TLOD == 2
        )
        audit = pd.read_table(events)
        assert len(audit) == 3 and audit.loc[1, "other_count"] == 18


def test_presplit(tmp_path: Path) -> None:
    """Check original read totals and phase information through bcftools."""
    from mmalignments.models.callers.gatk import _candidate_allele_metrics
    from mmalignments.services.io import read_vcf

    fasta = tmp_path / "ref.fa"
    fasta.write_text(">2\nACGT\n")
    pysam.faidx(str(fasta))
    vcf = tmp_path / "initial.vcf"
    vcf.write_text("""##fileformat=VCFv4.2
##contig=<ID=2,length=4>
##INFO=<ID=AS_FilterStatus,Number=1,Type=String,Description="Statuses">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads">
##FORMAT=<ID=FAD,Number=R,Type=Integer,Description="Fragments">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS
2\t1\t.\tA\tT,C\t.\tPASS\tAS_FilterStatus=SITE|weak_evidence\tAD:FAD\t20,4,2:10,2,1
""")
    output = tmp_path / "normalized.vcf.gz"
    b = BCFtools(primary_binary="bcftools", version="1.24")
    b.normalize_vafs(
        input_vcf=vcf, output_vcf=output, reference_fasta=fasta, multiallelic="-any"
    )()
    data = _candidate_allele_metrics(read_vcf(output), "S", None, output)
    record = data["2", 1, "A", "C"]
    assert record["depth"] == 26 and record["other_count"] == 4
    assert (
        record["fragment_depth"] == 13 and record["AS_FilterStatus"] == "weak_evidence"
    )


def test_depth_states(tmp_path: Path) -> None:
    """Distinguish absence, missing counts, inadequate depth and measured zero."""
    from mmalignments.models.callers.candidates import reconcile
    from mmalignments.models.callers.gatk import _candidate_allele_metrics
    from mmalignments.services.io import read_vcf

    path = tmp_path / "test.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        + "".join(
            f"2\t{i}\t.\tA\tT\t.\tPASS\t.\tFAD\t{fad}\n"
            for i, fad in enumerate([".", "0,0", "2,1", "5,0", "4,1"], 1)
        )
    )
    data = _candidate_allele_metrics(read_vcf(path), "S", None, path, 5)
    results = [reconcile(("2", i, "A", "T"), data) for i in range(1, 7)]
    assert [r["measurement_state"] for r in results] == [
        "unevaluated",
        "insufficient_depth",
        "insufficient_depth",
        "observed_zero",
        "alt_observed",
        "unevaluated",
    ]
    assert results[2]["alt_fragment_count"] == 1 and results[2]["vaf_percent"] is None
    assert results[3]["vaf_percent"] == 0 and results[4]["vaf_percent"] == 20


def test_selection(tmp_path: Path) -> None:
    """Select across samples, retain filtered phase partners and merge manual sites."""
    import json

    from mmalignments.models.elements import VcfElement

    elements = []
    for name in ("S", "T"):
        path = tmp_path / f"{name}.vcf"
        header = f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n"
        records = (
            (
                "2\t1\t.\tA\tG,T\t.\tPASS\tAS_FilterStatus=SITE|weak_evidence\tGT\t0/1\n"
                "2\t3\t.\tG\tT\t.\tPASS\t.\tPGT:PS\t0|1:3\n"
                "2\t4\t.\tT\tG\t.\tweak_evidence\t.\tPGT:PS\t0|1:3\n"
                "2\t5\t.\tG\tA\t.\t.\t.\tPGT:PS\t1|0:3\n"
                "2\t6\t.\tC\tT\t.\tstrand_bias\t.\tGT\t0/1\n"
            )
            if name == "S"
            else "2\t6\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n"
        )
        path.write_text(header + records)
        elements.append(
            VcfElement(
                name,
                Runnable(lambda: None, ["synthetic"]),
                FileSource(path).tag,
                ArtifactSet(path, primary_name="vcf"),
            )
        )
    manual = tmp_path / "manual.tsv"
    manual.write_text(
        "chrom\tpos\tref\talt\treason\n2\t3\tG\tT\tknown\n2\t4\tT\tG\treview\n2\t7\tT\tC\tnew\n2\t7\tT\tC\tnew\n"
    )
    table = Pysam().collect_mutations(
        elements, samples=["S", "T"], block="a", outdir=tmp_path, manual=manual
    )
    assert manual in table.inputs
    table.run()
    selected = pd.read_table(table.file).set_index("mutation_id")
    audit = pd.read_table(tmp_path / "a_candidate_audit.tsv").set_index("mutation_id")
    assert selected.candidate_origin.to_dict() == {
        "2:1:A>G": "discovery_pass",
        "2:3:G>T": "both",
        "2:4:T>G": "manual",
        "2:6:C>T": "discovery_pass",
        "2:7:T>C": "manual",
    }
    assert len(selected) == 5 and len(audit) == 7
    assert json.loads(selected.loc["2:6:C>T", "passing_samples"]) == ["T"]
    assert json.loads(selected.loc["2:7:T>C", "manual_reasons"]) == ["new"]
    links = json.loads(selected.loc["2:3:G>T", "phase_relationships"])
    assert [(link["variant"], link["relationship"]) for link in links] == [
        ("2:4:T>G", "same_phase"),
        ("2:5:G>A", "opposite_phase"),
    ]
    assert audit.loc["2:1:A>T", "candidate_origin"] == "excluded"
    assert audit.loc["2:5:G>A", "candidate_origin"] == "excluded"


def test_empty_selection(tmp_path: Path) -> None:
    """Keep excluded discovery records when no manual targets are supplied."""
    from mmalignments.models.elements import VcfElement

    path = tmp_path / "S.vcf"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "2\t1\t.\tA\tG\t.\tPASS\tAS_FilterStatus=SITE|failed\tGT\t0/1\n"
        "2\t2\t.\tC\tT\t.\tweak_evidence\t.\tGT\t0/1\n"
    )
    source = VcfElement(
        "S",
        Runnable(lambda: None, ["synthetic"]),
        FileSource(path).tag,
        ArtifactSet(path, primary_name="vcf"),
    )
    selected = Pysam().collect_mutations(
        [source], samples=["S"], block="b", outdir=tmp_path
    )
    selected.run()
    assert pd.read_table(selected.file).empty
    audit = pd.read_table(tmp_path / "b_candidate_audit.tsv")
    assert audit.candidate_origin.tolist() == ["excluded", "excluded"]
