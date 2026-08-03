from pathlib import Path

import pytest

PROJECT_DIR = Path(__file__).resolve().parents[1]


def require_local_fixture(*parts: str) -> Path:
    """Return an ignored local fixture path or skip the real-data regression."""
    path = PROJECT_DIR.joinpath("validation", *parts)
    if not path.exists():
        pytest.skip("local PGA2 real-data fixture is unavailable")
    return path



