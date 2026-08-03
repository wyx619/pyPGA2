from pathlib import Path

from Bio import SeqIO
from conftest import require_local_fixture

from blast import BlastPaths, BlastRunner
from ir import InvertedRepeat, find_inverted_repeat


def test_inverted_repeat_maps_coordinates_between_copies() -> None:
    repeat = InvertedRepeat(10, 20, 100, 110)

    assert repeat.length == 11
    assert repeat.contains_first(12, 18)
    assert repeat.contains_second(102, 108)
    assert repeat.map_coordinate(12, from_first=True) == 102
    assert repeat.map_coordinate(108, from_first=False) == 18
    assert repeat.map_interval(12, 18, from_first=True) == (102, 108)
    assert repeat.map_interval(102, 108, from_first=False) == (12, 18)


def test_bundled_sample_repeat_matches_legacy_boundaries(tmp_path: Path) -> None:
    require_local_fixture("angiosperms", "target", "Rosa_roxburghii.fasta")
    project_dir = Path(__file__).resolve().parents[1]
    record = SeqIO.read(project_dir / "validation" / "angiosperms" / "target" / "Rosa_roxburghii.fasta", "fasta")

    repeat = find_inverted_repeat(
        record,
        BlastRunner(BlastPaths.from_directory(project_dir / "validation" / "blast")),
        tmp_path,
        minimum_length=1000,
    )

    assert repeat == InvertedRepeat(85853, 111905, 130697, 156749)



