"""Verify GLOW status warnings and their location metadata."""
import subprocess
import sys

executable = sys.argv[1]
cases = (
    ("normal", None),
    ("ierr", "ETRANS IERR=2"),
    ("energy", "EFRAC="),
    ("nan", "nonfinite EFRAC"),
    ("inf", "nonfinite EFRAC"),
    ("both", "ETRANS IERR=1"),
)
if len(sys.argv) > 2 and sys.argv[2] == "wrapper":
    cases = (("normal", None), ("both", "ETRANS IERR=1"))
for mode, expected in cases:
    result = subprocess.run([executable, mode], capture_output=True, text=True, check=True, timeout=10)
    if expected is None:
        assert not result.stderr, result.stderr
    else:
        assert expected in result.stderr, result.stderr
        date = "20123" if len(sys.argv) > 2 else "2020123"
        assert f"date_doy={date}" in result.stderr, result.stderr
        assert "UTsec=     42.00" in result.stderr, result.stderr
        assert "65.000" in result.stderr and "210.000" in result.stderr, result.stderr
        if mode in ("energy", "both"):
            assert "GLOW warning: EFRAC=" in result.stderr, result.stderr
            assert "SZA/DIP(rad)=" in result.stderr, result.stderr
            assert "0.5000" in result.stderr and "0.6000" in result.stderr, result.stderr
