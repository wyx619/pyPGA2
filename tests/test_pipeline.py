from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

import pipeline
from config import AnnotationConfig
from models import BlastHit
from output import OutputError


def _fixture(tmp_path: Path, *, overwrite: bool) -> AnnotationConfig:
    reference_dir = tmp_path / "reference"
    target_dir = tmp_path / "target"
    blast_dir = tmp_path / "blast"
    reference_dir.mkdir()
    target_dir.mkdir()
    blast_dir.mkdir()

    coding = "ATG" + "AAA" * 18 + "TAA"
    reference = SeqRecord(
        Seq("A" * 10 + coding + "A" * 230),
        id="reference",
        name="reference",
        description="reference",
    )
    reference.annotations["molecule_type"] = "DNA"
    reference.features.extend(
        [
            SeqFeature(
                SimpleLocation(10, 70, strand=1),
                type="gene",
                qualifiers={"gene": ["atpA"]},
            ),
            SeqFeature(
                SimpleLocation(10, 70, strand=1),
                type="CDS",
                qualifiers={"gene": ["atpA"], "product": ["ATP synthase CF1 alpha subunit"]},
            ),
        ]
    )
    SeqIO.write(reference, reference_dir / "reference.gb", "genbank")
    (target_dir / "target.fasta").write_text(">target\n" + "A" * 100 + coding + "A" * 140 + "\n", encoding="ascii")
    for executable in ("makeblastdb.exe", "blastn.exe", "tblastn.exe"):
        (blast_dir / executable).write_text("test", encoding="ascii")
    return AnnotationConfig(
        reference_dir=reference_dir,
        target_dir=target_dir,
        output_dir=tmp_path / "out",
        blast_dir=blast_dir,
        overwrite=overwrite,
    )


class _FakeBlastRunner:
    def __init__(self, paths) -> None:
        self.paths = paths

    def annotate_queries(self, *, target_fasta, query_groups, work_dir, log_path):
        del target_fasta, work_dir, log_path
        hits = []
        for features in query_groups.values():
            for feature in features:
                length = len(feature.sequence)
                subject_end = 100 + len(feature.nucleotide_sequence or feature.sequence)
                hits.append(
                    BlastHit(
                        query_id=feature.query_id,
                        subject_id="target",
                        identity=99.0,
                        alignment_length=length,
                        mismatches=0,
                        gap_opens=0,
                        query_start=1,
                        query_end=length,
                        subject_start=101,
                        subject_end=subject_end,
                        evalue=0.0,
                        bitscore=100.0,
                    )
                )
        return hits


class _FailingBlastRunner:
    def __init__(self, paths) -> None:
        self.paths = paths

    def annotate_queries(self, *, target_fasta, query_groups, work_dir, log_path):
        del target_fasta, query_groups, work_dir, log_path
        raise RuntimeError("simulated BLAST failure")


def test_annotate_writes_genbank_and_warning_log_after_all_targets_succeed(tmp_path: Path, monkeypatch) -> None:
    config = _fixture(tmp_path, overwrite=True)
    config.output_dir.mkdir()
    (config.output_dir / "old.txt").write_text("replace me", encoding="ascii")
    monkeypatch.setattr(pipeline, "BlastRunner", _FakeBlastRunner)
    monkeypatch.setattr(pipeline, "find_inverted_repeat", lambda *args, **kwargs: None)

    results = pipeline.annotate(config)

    assert len(results) == 1
    output_path = config.output_dir / "target.gb"
    assert output_path.is_file()
    assert not (config.output_dir / "old.txt").exists()
    record = SeqIO.read(output_path, "genbank")
    assert [feature.type for feature in record.features] == ["source", "gene", "CDS"]
    warning_text = (config.output_dir / "warning.log").read_text(encoding="utf-8")
    assert "target\n" in warning_text
    assert "Total number of genes annotated in the target plastome: 1." in warning_text


def test_annotate_replaces_existing_output_by_default(tmp_path: Path, monkeypatch) -> None:
    config = _fixture(tmp_path, overwrite=True)
    config.output_dir.mkdir()
    keep = config.output_dir / "keep.txt"
    keep.write_text("keep", encoding="ascii")
    monkeypatch.setattr(pipeline, "BlastRunner", _FakeBlastRunner)

    monkeypatch.setattr(pipeline, "find_inverted_repeat", lambda *args, **kwargs: None)
    pipeline.annotate(config)

    assert not keep.exists()
    assert (config.output_dir / "target.gb").is_file()


def test_annotate_preserves_existing_output_when_staged_run_fails(tmp_path: Path, monkeypatch) -> None:
    config = _fixture(tmp_path, overwrite=True)
    config.output_dir.mkdir()
    keep = config.output_dir / "keep.txt"
    keep.write_text("keep", encoding="ascii")
    monkeypatch.setattr(pipeline, "BlastRunner", _FailingBlastRunner)

    with pytest.raises(RuntimeError, match="simulated BLAST failure"):
        pipeline.annotate(config)

    assert keep.read_text(encoding="ascii") == "keep"


def test_annotate_rejects_output_inside_reference_tree(tmp_path: Path) -> None:
    config = _fixture(tmp_path, overwrite=True)
    unsafe = config.reference_dir / "out"
    unsafe_config = AnnotationConfig(
        reference_dir=config.reference_dir,
        target_dir=config.target_dir,
        output_dir=unsafe,
        blast_dir=config.blast_dir,
        overwrite=True,
    )

    with pytest.raises(OutputError, match="overlap"):
        pipeline.annotate(unsafe_config)



