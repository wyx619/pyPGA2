import threading
from dataclasses import replace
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


def _fixture(tmp_path: Path) -> AnnotationConfig:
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
                qualifiers={
                    "gene": ["atpA"],
                    "product": ["ATP synthase CF1 alpha subunit"],
                },
            ),
        ]
    )
    SeqIO.write(reference, reference_dir / "reference.gb", "genbank")
    (target_dir / "target.fasta").write_text(
        ">target\n" + "A" * 100 + coding + "A" * 140 + "\n", encoding="ascii"
    )
    for executable in ("makeblastdb.exe", "blastn.exe", "tblastn.exe"):
        (blast_dir / executable).write_text("test", encoding="ascii")
    return AnnotationConfig(
        reference_dir=reference_dir,
        target_dir=target_dir,
        output_dir=tmp_path / "out",
        blast_dir=blast_dir,
    )


class _FakeBlastRunner:
    def __init__(self, paths) -> None:
        self.paths = paths

    def build_target_database(self, target_fasta, work_dir):
        del target_fasta
        return work_dir / "target"

    def search_query_group(self, *, group_name, features, database_prefix, work_dir):
        del database_prefix, work_dir
        return _fake_hits({group_name: features})


def _fake_hits(query_groups) -> list[BlastHit]:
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


class _ParallelBlastRunner:
    def __init__(self, paths) -> None:
        self.paths = paths
        self.barrier = threading.Barrier(4)
        self.thread_ids: set[int] = set()
        self.target_names: set[str] = set()

    def build_target_database(self, target_fasta, work_dir):
        del target_fasta
        return work_dir / "target"

    def search_query_group(self, *, group_name, features, database_prefix, work_dir):
        del database_prefix
        self.thread_ids.add(threading.get_ident())
        self.target_names.add(work_dir.parent.name)
        self.barrier.wait(timeout=2)
        return _fake_hits({group_name: features})


class _FailingBlastRunner:
    def __init__(self, paths) -> None:
        self.paths = paths

    def build_target_database(self, target_fasta, work_dir):
        del target_fasta, work_dir
        raise RuntimeError("simulated BLAST failure")

    def search_query_group(self, *, group_name, features, database_prefix, work_dir):
        del group_name, features, database_prefix, work_dir
        raise RuntimeError("simulated BLAST failure")


def test_annotate_writes_genbank_and_warning_log_after_all_targets_succeed(
    tmp_path: Path, monkeypatch
) -> None:
    config = _fixture(tmp_path)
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


def test_annotate_replaces_existing_output_by_default(
    tmp_path: Path, monkeypatch
) -> None:
    config = _fixture(tmp_path)
    config.output_dir.mkdir()
    keep = config.output_dir / "keep.txt"
    keep.write_text("keep", encoding="ascii")
    monkeypatch.setattr(pipeline, "BlastRunner", _FakeBlastRunner)

    monkeypatch.setattr(pipeline, "find_inverted_repeat", lambda *args, **kwargs: None)
    pipeline.annotate(config)

    assert not keep.exists()
    assert (config.output_dir / "target.gb").is_file()


def test_annotate_runs_independent_targets_concurrently_in_input_order(
    tmp_path: Path, monkeypatch
) -> None:
    config = replace(_fixture(tmp_path), threads=2)
    target_source = config.target_dir / "target.fasta"
    (config.target_dir / "second.fasta").write_text(
        target_source.read_text(encoding="ascii"), encoding="ascii"
    )
    runners: list[_ParallelBlastRunner] = []

    def runner_factory(paths):
        runner = _ParallelBlastRunner(paths)
        runners.append(runner)
        return runner

    monkeypatch.setattr(pipeline, "BlastRunner", runner_factory)
    monkeypatch.setattr(pipeline, "find_inverted_repeat", lambda *args, **kwargs: None)
    monkeypatch.setattr(pipeline, "LOGICAL_PROCESSOR_COUNT", 8)

    results = pipeline.annotate(config)

    assert [result.target.name for result in results] == ["second", "target"]
    assert len(runners) == 1
    assert len(runners[0].thread_ids) == 4
    assert runners[0].target_names == {"second", "target"}
    assert (config.output_dir / "second.gb").is_file()
    assert (config.output_dir / "target.gb").is_file()
    warning_text = (config.output_dir / "warning.log").read_text(encoding="utf-8")
    assert warning_text.index("second\n") < warning_text.index("target\n")


def test_annotate_preserves_existing_output_when_staged_run_fails(
    tmp_path: Path, monkeypatch
) -> None:
    config = _fixture(tmp_path)
    config.output_dir.mkdir()
    keep = config.output_dir / "keep.txt"
    keep.write_text("keep", encoding="ascii")
    monkeypatch.setattr(pipeline, "BlastRunner", _FailingBlastRunner)

    with pytest.raises(RuntimeError, match="simulated BLAST failure"):
        pipeline.annotate(config)

    assert keep.read_text(encoding="ascii") == "keep"


def test_parallel_annotation_preserves_existing_output_when_a_worker_fails(
    tmp_path: Path, monkeypatch
) -> None:
    config = replace(_fixture(tmp_path), threads=2)
    target_source = config.target_dir / "target.fasta"
    (config.target_dir / "second.fasta").write_text(
        target_source.read_text(encoding="ascii"), encoding="ascii"
    )
    config.output_dir.mkdir()
    keep = config.output_dir / "keep.txt"
    keep.write_text("keep", encoding="ascii")
    monkeypatch.setattr(pipeline, "BlastRunner", _FailingBlastRunner)

    with pytest.raises(RuntimeError, match="simulated BLAST failure"):
        pipeline.annotate(config)

    assert keep.read_text(encoding="ascii") == "keep"


@pytest.mark.parametrize(
    ("logical_processors", "requested", "target_workers", "blast_workers"),
    [
        (12, 5, 3, 4),
        (4, 2, 1, 4),
        (3, 4, 3, 1),
    ],
)
def test_execution_plan_reserves_four_processors_per_target(
    tmp_path: Path,
    monkeypatch,
    logical_processors: int,
    requested: int,
    target_workers: int,
    blast_workers: int,
) -> None:
    monkeypatch.setattr(pipeline, "LOGICAL_PROCESSOR_COUNT", logical_processors)

    plan = pipeline.execution_plan(replace(_fixture(tmp_path), threads=requested))

    assert plan.target_workers == target_workers
    assert plan.blast_workers_per_target == blast_workers


def test_single_target_evidence_uses_at_most_four_blast_workers(
    tmp_path: Path, monkeypatch
) -> None:
    class TrackingRunner:
        def __init__(self) -> None:
            self.barrier = threading.Barrier(4)
            self.thread_ids: set[int] = set()

        def build_target_database(self, target_fasta, work_dir):
            del target_fasta
            return work_dir / "target"

        def search_query_group(
            self, *, group_name, features, database_prefix, work_dir
        ):
            del group_name, features, database_prefix, work_dir
            self.thread_ids.add(threading.get_ident())
            self.barrier.wait(timeout=2)
            return []

    config = _fixture(tmp_path)
    target = pipeline.read_targets(config.target_dir)[0]
    runner = TrackingRunner()
    query_groups = {name: [object()] for name in pipeline.QUERY_GROUP_ORDER}
    monkeypatch.setattr(pipeline, "find_inverted_repeat", lambda *args, **kwargs: None)

    hits, inverted_repeat = pipeline._find_target_evidence(
        target=target,
        target_fasta=config.target_dir / "target.fasta",
        runner=runner,
        query_groups=query_groups,
        config=config,
        workspace=tmp_path / "work",
        blast_workers=4,
    )

    assert hits == []
    assert inverted_repeat is None
    assert len(runner.thread_ids) == 4


def test_annotate_rejects_output_inside_reference_tree(tmp_path: Path) -> None:
    config = _fixture(tmp_path)
    unsafe = config.reference_dir / "out"
    unsafe_config = AnnotationConfig(
        reference_dir=config.reference_dir,
        target_dir=config.target_dir,
        output_dir=unsafe,
        blast_dir=config.blast_dir,
    )

    with pytest.raises(OutputError, match="overlap"):
        pipeline.annotate(unsafe_config)
