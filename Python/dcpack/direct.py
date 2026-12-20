"""Optional access to the monoenergetic DCcalc executable."""

import math
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple


class KernelPoint(NamedTuple):
    """The five data columns from a DCcalc single-frequency run."""

    w2: float
    kernel: float
    error: float
    probability: float
    fail: int


def kernel(p, omega0, w2, *, component="low", wmin=1.e-4, executable="./DCcalc"):
    """Compute K = G_soft w2 H at fixed electron momentum p and w2 = omega2/omega0.

    Select 'low', 'high' or 'total' as in DCcalc. Inspect the returned integration
    diagnostics before using the result. Each call runs in its own output directory.
    """
    labels = {"low": ["-L", "1"], "high": ["-L", "2"], "total": []}
    if component not in labels:
        raise ValueError("Choose low, high or total")
    p, omega0, w2, wmin = map(float, (p, omega0, w2, wmin))
    if not math.isfinite(p) or p < 0:
        raise ValueError("p must be finite and nonnegative")
    if not all(math.isfinite(v) and v > 0 for v in (omega0, w2, wmin)):
        raise ValueError("omega0, w2 and wmin must be finite and positive")

    program = Path(executable).expanduser().resolve()
    if not program.is_file():
        raise FileNotFoundError(f"Build DCcalc or set executable to its path. Tried {program}")
    with TemporaryDirectory(prefix="dcpack-") as folder:
        work = Path(folder)
        (work / "output").mkdir()
        (work / "point.ini").write_text(
            f"p_momentum = {p:.17g}\nomega0 = {omega0:.17g}\n"
            f"w2 = {w2:.17g}\nwmin = {wmin:.17g}\n"
            "sampling_points = 1\niterations = 1\nshy = 1.01\n",
            encoding="ascii",
        )
        run = subprocess.run(
            [str(program), "-f", "point.ini", "-w", *labels[component]],
            cwd=work, capture_output=True, text=True,
        )
        files = list((work / "output").glob("OUTPUT_point_SingleW2*.dat"))
        if run.returncode or len(files) != 1:
            raise RuntimeError(f"DCcalc failed\n{run.stderr or run.stdout}")
        rows = [line.split() for line in files[0].read_text().splitlines()
                if line.strip() and not line.startswith("#")]
        if len(rows) != 1 or len(rows[0]) != 5:
            raise RuntimeError("Expected a single five-column result from DCcalc")
        row = rows[0]
        return KernelPoint(*map(float, row[:4]), int(row[4]))
