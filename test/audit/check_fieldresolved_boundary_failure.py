"""Verify that the unsupported 3D boundary mode fails explicitly."""
import subprocess
import sys

result = subprocess.run([sys.argv[1], "unsupported"], capture_output=True, text=True, timeout=20)
output = result.stdout + result.stderr
assert result.returncode > 0, (result.returncode, output)
assert "3D field-resolved potential: unsupported boundary mode" in output, output
