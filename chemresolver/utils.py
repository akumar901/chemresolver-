"""Path helpers."""
from pathlib import Path


def get_data_dir() -> Path:
    return Path(__file__).parent / "data"


def get_test_compounds_path() -> str:
    """Path to the bundled sample input CSV."""
    return str(get_data_dir() / "test_compounds.csv")
