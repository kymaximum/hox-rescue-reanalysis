"""Shared paths, config loading and small helpers."""
from pathlib import Path
import yaml

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"      # immutable downloads
WORK = ROOT / "work"      # intermediates
RESULTS = ROOT / "results"


def load_config(path: Path | None = None) -> dict:
    path = path or ROOT / "config" / "config.yaml"
    with open(path) as fh:
        return yaml.safe_load(fh)


def ensure_dirs() -> None:
    for d in (DATA, WORK, RESULTS):
        d.mkdir(parents=True, exist_ok=True)


class QCFailure(RuntimeError):
    """Raised when a QC gate fails. The pipeline stops rather than producing
    numbers nobody has reason to trust."""
