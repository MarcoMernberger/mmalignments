"""Check reporting of force-called allele support."""

from pathlib import Path

import pandas as pd

from mmalignments.models.callers.gatk import GATK


def test_mutation_percentages(tmp_path: Path) -> None:
    """Verify percent units, filter flags and pre-split depth handling."""
    table = tmp_path / "candidates.tsv"
    table.write_text(
        "block\tmutation_id\tchrom\tpos\tref\talt\tcalled_S\n"
        + "".join(f"1\tm{i}\t17\t{i}\tG\tA\tTrue\n" for i in range(1, 6))
    )
    vcf = tmp_path / "test.vcf"
    vcf.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "17\t1\t.\tG\tA\t.\tweak_evidence\tTOTAL_FAD=11042\tAD:AF:FAD:FRAG_VAF\t18478,12:0.0004111:11034,8:0.000725\n"
        "17\t2\t.\tG\tA\t.\tPASS\tTOTAL_FAD=100\tAF:FAD\t0.03:70,5\n"
        "17\t3\t.\tG\tC,A\t.\tPASS\t.\tAF:FAD\t0.1,0:90,10,0\n"
        "17\t4\t.\tG\tA\t.\tPASS\t.\tFAD:FRAG_VAF\t0,0:0\n"
    )
    matrix = tmp_path / "vaf_matrix.tsv"
    counts = tmp_path / "counts.tsv"
    GATK.count_vaf_from_vcf(GATK.__new__(GATK), [vcf], table, matrix, counts)()
    frame = pd.read_table(counts)
    assert frame.loc[0, "af_percent"] == 0.04111
    assert frame.loc[0, "vaf_percent"] == 0.0725
    assert frame.loc[0, "alt_fragment_count"] == 8
    assert frame.loc[0, "fragment_depth"] == 11042
    assert frame.loc[0, "mutect_filter"] == "weak_evidence"
    assert not frame.loc[0, "called_by_mutect"]
    assert frame.loc[0, "historical_call"]
    assert frame.loc[1, "vaf_percent"] == 5
    assert frame.loc[2, "vaf_percent"] == 0
    assert frame.loc[3:, "vaf_percent"].isna().all()
    assert pd.read_table(matrix)["S"].equals(frame["af_percent"])
    assert pd.read_table(tmp_path / "frag_vaf_matrix.tsv")["S"].equals(
        frame["vaf_percent"]
    )
