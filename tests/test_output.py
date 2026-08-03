from pathlib import Path

import pytest

from output import OutputError, prepare_output_directory


def test_output_directory_is_replaced_by_default(tmp_path: Path) -> None:
    output = tmp_path / "out"
    output.mkdir()
    (output / "result.gb").write_text("existing", encoding="ascii")

    prepared = prepare_output_directory(output)
    assert prepared == output
    assert not list(output.iterdir())


def test_output_directory_rejects_existing_file(tmp_path: Path) -> None:
    output = tmp_path / "out"
    output.write_text("not a directory", encoding="ascii")

    with pytest.raises(OutputError, match="not a directory"):
        prepare_output_directory(output, overwrite=True)



