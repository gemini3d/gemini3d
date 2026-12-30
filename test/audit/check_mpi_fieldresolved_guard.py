"""Require a controlled multi-rank boundary-mode rejection."""
import subprocess
import sys

result = subprocess.run(sys.argv[1:], capture_output=True, text=True, timeout=20)
output = result.stdout + result.stderr
assert result.returncode > 0, (result.returncode, output)
assert "3D field-resolved potential: unsupported boundary mode" in output, output
assert "unsupported boundary mode reached electrodynamics" not in output, output
