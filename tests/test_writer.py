from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from models import AnnotationResult, TargetSequence
from writer import write_warnings


def test_warning_log_includes_reference_and_missing_gene_inventory(
    tmp_path: Path,
) -> None:
    target = TargetSequence(
        tmp_path / "target.fasta", SeqRecord(Seq("A" * 30), id="target")
    )
    record = SeqRecord(target.sequence, id=target.name)
    record.features.append(
        SeqFeature(
            SimpleLocation(0, 10, strand=1), type="gene", qualifiers={"gene": ["atpA"]}
        )
    )
    result = AnnotationResult(
        target=target,
        record=record,
        warnings=["Warning: example"],
        reference_gene_count=2,
    )
    warning_log = tmp_path / "warning.log"

    write_warnings(result, warning_log, reference_gene_names={"atpA", "psbA"})

    assert warning_log.read_text(encoding="utf-8") == (
        "target\n"
        "Warning: example\n"
        "Total number of genes in the reference plastome(s): 2.\n"
        "Total number of genes annotated in the target plastome: 1.\n"
        "All gene names from the reference plastome(s) that were not annotated in the target plastome:\n"
        "psbA\t\n\n"
    )
