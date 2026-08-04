from pathlib import Path

import pytest

from output import OutputError, validate_output_directory


def test_output_directory_rejects_existing_file(tmp_path: Path) -> None:
    output = tmp_path / "out"
    output.write_text("not a directory", encoding="ascii")

    with pytest.raises(OutputError, match="not a directory"):
        validate_output_directory(output)
