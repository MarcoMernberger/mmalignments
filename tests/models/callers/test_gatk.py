"""Check GATK commands and DAG dependencies with synthetic paths."""

from pathlib import Path
from types import SimpleNamespace

import pytest

from mmalignments.models.artifacts import ArtifactSet
from mmalignments.models.callers.gatk import GATK
from mmalignments.models.elements import Element, FileSource, MappedElement
from mmalignments.models.executor import Executor
from mmalignments.models.overlay import Out, Par
from mmalignments.models.specs import Runnable


@pytest.fixture
def gatk() -> GATK:
    """Build the wrapper without probing the installed version."""
    return GATK(primary_binary="gatk", version="4.7.0.0")


@pytest.fixture
def tumor(tmp_path: Path) -> MappedElement:
    """Create a synthetic mapped sample."""
    path = tmp_path / "tumor.bam"
    return MappedElement(
        "tumor",
        Runnable(lambda: None, ["synthetic"]),
        FileSource(path).tag,
        ArtifactSet(path, primary_name="bam"),
    )


def _value(command: list[str], flag: str) -> str:
    """Check that the flag occurs exactly once."""
    assert command.count(flag) == 1
    return command[command.index(flag) + 1]


@pytest.mark.parametrize("source", [True, False])
def test_force_call(
    gatk: GATK, tmp_path: Path, tumor: MappedElement, source: bool
) -> None:
    """Check both types of force-calling inputs and the BAM output."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    known = (
        FileSource(
            {"vcf": tmp_path / "known.vcf.gz", "index": tmp_path / "known.vcf.gz.tbi"}
        )
        if source
        else gatk.mutect2(tumor, ref, out=Out(stem="known"))
    )
    calls = gatk.mutect2(
        tumor,
        ref,
        alleles=known,
        realigned_out=True,
        par=Par(
            disable_read_filter="NotDuplicateReadFilter",
            max_reads_per_alignment_start=0,
            pcr_indel_model="NONE",
        ),
    )
    cmd = calls.run.command
    assert known in calls.pres and known.primary.resolve() in calls.inputs
    assert known.index.resolve() in calls.inputs
    assert calls.index == calls.tbi
    assert _value(cmd, "--alleles") == str(known.primary.resolve())
    assert _value(cmd, "--bam-output") == str(calls.realigned_bam)
    assert calls.realigned_bam == calls.vcf.parent / "tumor.realigned.bam"
    assert not hasattr(calls, "bam")
    assert known.key in calls.key
    assert _value(cmd, "--disable-read-filter") == "NotDuplicateReadFilter"
    assert _value(cmd, "--max-reads-per-alignment-start") == "0"
    assert _value(cmd, "--pcr-indel-model") == "NONE"
    assert "max_reads_per_alignment_start=0" in calls.determinants


def test_defaults(gatk: GATK, tumor: MappedElement, tmp_path: Path) -> None:
    """Check the default call and filter commands."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    calls = gatk.mutect2(tumor, ref)
    cmd = calls.run.command
    assert not {"--alleles", "--bam-output", "--disable-read-filter"}.intersection(cmd)
    assert "bam" not in calls.artifacts
    assert "--max-reads-per-alignment-start" not in cmd
    assert "--pcr-indel-model" not in cmd
    filtered = gatk.filter(calls, ref)
    for command, node, defaults in [
        (
            "Mutect2",
            calls,
            {"max_reads_per_alignment_start": 50, "pcr_indel_model": "CONSERVATIVE"},
        ),
        (
            "FilterMutectCalls",
            filtered,
            {
                "unique_alt_read_count": 0,
                "min_median_read_position": 1,
                "min_median_base_quality": 20,
                "min_median_mapping_quality": -1,
            },
        ),
    ]:
        for name, expected in defaults.items():
            spec = gatk.get_paramset(command).specs[name]
            assert spec.default == expected
            assert spec.flag not in node.run.command
        assert not node.determinants


def test_filter_options(gatk: GATK, tumor: MappedElement, tmp_path: Path) -> None:
    """Check independent thresholds and a single orientation warning."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    calls = gatk.mutect2(tumor, ref)
    orientation = Element(
        "orientation",
        Runnable(lambda: None, ["synthetic"]),
        tumor.tag,
        ArtifactSet(tmp_path / "model.tar.gz", primary_name="orientation"),
    )
    par = Par(
        unique_alt_read_count=2,
        min_median_read_position=3,
        min_median_base_quality=24,
        min_median_mapping_quality=35,
    )
    with pytest.warns(
        UserWarning, match="orientation models are discouraged"
    ) as caught:
        filtered = gatk.filter(calls, ref, orientation=orientation, par=par)
    assert len(caught) == 1
    assert orientation in filtered.pres
    assert _value(filtered.run.command, "--orientation-bias-artifact-priors") == str(
        orientation.orientation
    )
    for name, value in par.items():
        assert _value(filtered.run.command, "--" + name.replace("_", "-")) == str(value)
        assert f"{name}={value}" in filtered.determinants


def test_invalid_model(gatk: GATK, tmp_path: Path) -> None:
    """Reject unsupported PCR models before execution."""
    with pytest.raises(ValueError, match="pcr_indel_model"):
        gatk.mutect2_bam(
            tmp_path / "ref.fa",
            {"T": tmp_path / "t.bam"},
            tmp_path / "calls.vcf.gz",
            par=Par(pcr_indel_model="BAD"),
        )


@pytest.mark.parametrize("model", ["HOSTILE", "AGGRESSIVE"])
def test_partial_overrides(gatk: GATK, tmp_path: Path, model: str) -> None:
    """Preserve omitted defaults when directly constructing subroutines."""
    ref = tmp_path / "ref.fa"
    calls = tmp_path / "calls.vcf.gz"
    runner = gatk.mutect2_bam(
        ref, {"T": tmp_path / "t.bam"}, calls, par=Par(pcr_indel_model=model)
    )
    assert _value(runner.command, "--pcr-indel-model") == model
    assert "--max-reads-per-alignment-start" not in runner.command
    filtered = gatk.filter_mutect_calls(
        ref, calls, tmp_path / "filtered.vcf.gz", par=Par(min_median_read_position=0)
    )
    assert _value(filtered.command, "--min-median-read-position") == "0"
    assert "--min-median-base-quality" not in filtered.command


def test_allele_artifacts(gatk: GATK, tmp_path: Path, tumor: MappedElement) -> None:
    """Resolve named VCFs ahead of the primary file and allow a plain file fallback."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    vcf = tmp_path / "known.vcf.gz"
    index = tmp_path / "known.vcf.gz.tbi"
    for files in ({"index": index, "vcf": vcf}, {"file": vcf, "index": index}):
        source = FileSource(files)
        calls = gatk.mutect2(tumor, ref, alleles=source)
        assert _value(calls.run.command, "--alleles") == str(vcf)
        assert {index, vcf} <= set(calls.inputs)
        assert source in calls.pres
    for missing in (FileSource(vcf), gatk.mutect2(tumor, ref, index_off=True)):
        with pytest.raises(ValueError, match=r"\.index"):
            gatk.mutect2(tumor, ref, alleles=missing)
    with pytest.raises(ValueError, match="VCF path"):
        gatk.mutect2(tumor, ref, alleles=FileSource({"index": index}))


@pytest.mark.parametrize(
    "name", ["alleles", "reference", "panel_of_normals", "germline_resource", "input"]
)
def test_file_options_rejected(
    gatk: GATK, tmp_path: Path, tumor: MappedElement, name: str
) -> None:
    """Require DAG dependencies even when a registry contains the flag."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    with pytest.raises(ValueError, match="Elements or Source"):
        gatk.mutect2(tumor, ref, par=Par(**{name: "file"}))


def test_effective_parameters(gatk: GATK, tmp_path: Path, tumor: MappedElement) -> None:
    """Check cache identity for omitted, explicit and changed defaults."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    base = gatk.mutect2(tumor, ref)
    par = Par(max_reads_per_alignment_start=50)
    assert gatk.mutect2(tumor, ref, par=par).key != base.key
    assert par.to_dict() == {"max_reads_per_alignment_start": 50}
    for override in (
        Par(max_reads_per_alignment_start=0),
        Par(pcr_indel_model="NONE"),
        Par(disable_read_filter="NotDuplicateReadFilter"),
    ):
        assert gatk.mutect2(tumor, ref, par=override).key != base.key
    filtered = gatk.filter(base, ref)
    for name in (
        "unique_alt_read_count",
        "min_median_read_position",
        "min_median_base_quality",
        "min_median_mapping_quality",
    ):
        changed = gatk.filter(base, ref, par=Par(**{name: 7}))
        assert changed.key != filtered.key
        assert _value(changed.run.command, "--" + name.replace("_", "-")) == "7"
    with pytest.raises(ValueError, match="Elements or Source"):
        gatk.filter(base, ref, par=Par(ob_priors="orientation.tar.gz"))


def test_registry_validation(gatk: GATK, tmp_path: Path, tumor: MappedElement) -> None:
    """Reject unknown options and incomplete custom registries."""
    from mmalignments.models.parameters import ParamSet

    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    with pytest.raises(ValueError, match="unknown_option"):
        gatk.mutect2(tumor, ref, par=Par(unknown_option=1))
    custom = GATK(
        primary_binary="gatk", version="test", parameters={"Mutect2": ParamSet({})}
    )
    with pytest.raises(ValueError, match="registry"):
        custom.mutect2(tumor, ref, par=Par(pcr_indel_model="NONE"))
    for registry in gatk.param_registry.by_subcommand.values():
        for key, spec in registry.specs.items():
            if key != "_thread_spec":
                assert spec.flag.startswith("--")
                assert spec.flag[2:].replace("-", "_") == key


def test_filtered_alleles(gatk: GATK, tmp_path: Path, tumor: MappedElement) -> None:
    """Track the filtered index before any upstream file has been written."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    base = gatk.mutect2(tumor, ref)
    filtered = gatk.filter(base, ref)
    assert filtered.index == Path(str(filtered.vcf) + ".tbi")
    calls = gatk.mutect2(tumor, ref, alleles=filtered, out=Out(stem="forced"))
    assert filtered in calls.pres
    assert {filtered.vcf, filtered.index} <= set(calls.inputs)
    unindexed = gatk.filter(base, ref, index_off=True)
    with pytest.raises(ValueError, match=r"\.index"):
        gatk.mutect2(tumor, ref, alleles=unindexed)


def test_registered_flags(gatk: GATK) -> None:
    """Use canonical long flags and reject legacy names or file dependencies."""
    assert gatk.build_cmd(["CallableLoci"], Par(min_depth=0))[-2:] == [
        "--min-depth",
        "0",
    ]
    assert "--initial-tumor-lod" in gatk.build_cmd(
        ["Mutect2"], Par(initial_tumor_lod=3)
    )
    with pytest.raises(ValueError, match="Elements or Source"):
        gatk.build_cmd(["BaseRecalibrator"], Par(known_sites="sites.vcf.gz"))
    with pytest.raises(ValueError, match="disable_duplicate_filter"):
        gatk.build_cmd(["Mutect2"], Par(disable_duplicate_filter=True))


def test_allele_identity(gatk: GATK, tmp_path: Path, tumor: MappedElement) -> None:
    """Reject unrelated indexes and distinguish independent calls."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    keys = {
        gatk.mutect2(tumor, ref).key,
        gatk.mutect2(tumor, ref, realigned_out=True).key,
    }
    for name, extension in [("known.vcf", ".idx"), ("known.vcf.gz", ".tbi")]:
        vcf = tmp_path / name
        source = FileSource({"vcf": vcf, "index": tmp_path / (name + extension)})
        calls = gatk.mutect2(tumor, ref, alleles=source)
        assert calls.key.endswith(source.key)
        keys.add(calls.key)
        for bad in ("other.vcf" + extension, name + ".bad"):
            with pytest.raises(ValueError, match=r"\.index"):
                gatk.mutect2(
                    tumor,
                    ref,
                    alleles=FileSource({"vcf": vcf, "index": tmp_path / bad}),
                )
    assert len(keys) == 4


@pytest.mark.parametrize("name", ["intervals", "exclude_intervals", "keep_intervals"])
def test_interval_literals(
    gatk: GATK, name: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Permit contig coordinates while rejecting existing and pending file paths."""
    monkeypatch.chdir(tmp_path)
    flag = "--" + name.replace("_", "-")
    cmd = gatk.build_cmd(["Mutect2"], Par(**{name: ["chr1", "chr2:5-20"]}))
    assert cmd[-4:] == [flag, "chr1", flag, "chr2:5-20"]
    (tmp_path / "existing").touch()
    for path in (
        "pending.bed.gz",
        "pending.interval_list",
        "sub/path",
        "existing",
        tmp_path / "region",
    ):
        with pytest.raises(ValueError, match="Elements or Source"):
            gatk.build_cmd(["Mutect2"], Par(**{name: path}))


@pytest.mark.parametrize(
    "original, modified",
    [
        (Par(max_reads_per_alignment_start=0), Par(max_reads_per_alignment_start=1)),
        (Par(pcr_indel_model="NONE"), Par(pcr_indel_model="HOSTILE")),
        (Par(), Par(disable_read_filter="NotDuplicateReadFilter")),
    ],
)
def test_cache_invalidation(
    gatk: GATK, tmp_path: Path, tumor: MappedElement, original: Par, modified: Par
) -> None:
    """Exercise Executor persistence and is_done using synthetic output markers."""
    executor = Executor(cache_path=tmp_path / "cache")
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    vcf = tmp_path / "known.vcf.gz"
    index = tmp_path / "known.vcf.gz.tbi"
    vcf.write_text("synthetic")
    index.write_text("index")
    runs: list[str] = []

    def simulate(node: Element) -> Element:
        def write_markers() -> None:
            runs.append(node.key)
            for path in node.files:
                path.write_text("synthetic output")

        node.run = Runnable(write_markers, node.run.command)
        return node

    simulate(tumor)

    def build(options: Par = original, quality: int = 30) -> tuple[Element, Element]:
        source = FileSource({"vcf": vcf, "index": index})
        calls = simulate(gatk.mutect2(tumor, ref, alleles=source, par=options))
        return calls, simulate(
            gatk.filter(calls, ref, par=Par(min_median_mapping_quality=quality))
        )

    calls, filtered = build()
    executor.run_targets([filtered], progress=False)
    assert runs == [tumor.key, calls.key, filtered.key]
    cached = executor.load_cache(executor.signature_store_path)
    runs.clear()
    same, unchanged = build(Par(**original.to_dict()))
    assert same.is_done(cached[calls.key])[0]
    assert unchanged.is_done(cached[filtered.key])[0]
    executor.run_targets([unchanged], progress=False)
    assert not runs
    _, changed_filter = build(quality=31)
    assert not changed_filter.is_done(cached[filtered.key])[0]
    executor.run_targets([changed_filter], progress=False)
    assert runs == [changed_filter.key]
    runs.clear()
    for file in (index, vcf):
        previous = executor.load_cache(executor.signature_store_path)
        file.write_text("changed synthetic input with different size")
        updated, downstream = build(quality=31)
        assert not updated.is_done(previous[updated.key])[0]
        executor.run_targets([downstream], progress=False)
        assert runs == [updated.key, downstream.key]
        runs.clear()
    previous = executor.load_cache(executor.signature_store_path)
    changed, downstream = build(modified, quality=31)
    assert not changed.is_done(previous[calls.key])[0]
    executor.run_targets([downstream], progress=False)
    assert runs == [changed.key, downstream.key]
    runs.clear()
    _, equivalent = build(Par(**modified.to_dict()), quality=31)
    executor.run_targets([equivalent], progress=False)
    assert not runs


def test_explicit_flag_values(gatk: GATK) -> None:
    """Preserve false, zero and repeated values in the expanded registry."""
    par = Par(create_output_variant_index=False, min_pruning=0, kmer_size=[10, 25])
    cmd = gatk.build_cmd(["Mutect2"], par)
    assert _value(cmd, "--create-output-variant-index") == "false"
    assert _value(cmd, "--min-pruning") == "0"
    assert cmd[-4:] == ["--kmer-size", "10", "--kmer-size", "25"]
    assert gatk.signature_determinants(par, "Mutect2") == par.determinants
    assert gatk.build_cmd(["Mutect2"]) == ["gatk", "Mutect2"]


def test_wrapper_registry_coverage(gatk: GATK) -> None:
    """Cover every subcommand currently exposed through the wrapper."""
    assert set(gatk.param_registry.by_subcommand) == {
        "ApplyBQSR",
        "BaseRecalibrator",
        "BedToIntervalList",
        "CalculateContamination",
        "CallableLoci",
        "CollectAlignmentSummaryMetrics",
        "CollectHsMetrics",
        "CollectInsertSizeMetrics",
        "CreateSequenceDictionary",
        "CreateSomaticPanelOfNormals",
        "FilterMutectCalls",
        "GetPileupSummaries",
        "IndexFeatureFile",
        "LearnReadOrientationModel",
        "MarkDuplicates",
        "Mutect2",
    }


def test_independent_mutect_calls(
    gatk: GATK, tmp_path: Path, tumor: MappedElement
) -> None:
    """Schedule same-named resources and both BAM settings in one graph."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    executor = Executor(cache_path=tmp_path / "cache")
    sources = [
        FileSource(
            {"vcf": folder / "sites.vcf.gz", "index": folder / "sites.vcf.gz.tbi"}
        )
        for folder in (tmp_path / "first", tmp_path / "second")
    ]
    with executor.build():
        calls = [
            gatk.mutect2(tumor, ref, alleles=source, realigned_out=realign)
            for source in (None, *sources)
            for realign in (False, True)
        ]
    assert len({call.key for call in calls}) == len(calls)
    executor.check_duplicate_outputs(executor.collect(calls))


@pytest.mark.parametrize("as_element", [False, True])
def test_linked_allele_pair(
    gatk: GATK, tmp_path: Path, tumor: MappedElement, as_element: bool
) -> None:
    """Keep the supplied VCF and index adjacent even with separate symlink targets."""
    ref = SimpleNamespace(fasta=tmp_path / "ref.fa")
    vcf = tmp_path / "sites.vcf.gz"
    index = tmp_path / "sites.vcf.gz.tbi"
    vcf.symlink_to(tmp_path / "data")
    index.symlink_to(tmp_path / "metadata")

    def source(sidecar: Path) -> Element | FileSource:
        if as_element:
            return Element(
                "sites",
                Runnable(lambda: None, ["synthetic"]),
                tumor.tag,
                ArtifactSet(vcf, primary_name="vcf", index=sidecar),
            )
        return FileSource({"vcf": vcf, "index": sidecar})

    known = source(index)
    calls = gatk.mutect2(tumor, ref, alleles=known)
    assert _value(calls.run.command, "--alleles") == str(vcf)
    assert known in calls.pres
    assert {vcf.resolve(), index.resolve()} <= set(calls.inputs)
    with pytest.raises(ValueError, match=r"\.index"):
        gatk.mutect2(tumor, ref, alleles=source(tmp_path / "other.vcf.gz.tbi"))
