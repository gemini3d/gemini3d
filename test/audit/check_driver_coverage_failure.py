"""Verify uncovered driver inputs fail with the spatial-coverage diagnostic."""
import subprocess
import sys

case, description = sys.argv[2], {
    "field-gap": "electric field boundary conditions",
    "precip-gap": "electron precipitation",
}[sys.argv[2]]
result = subprocess.run([sys.argv[1], case], capture_output=True, text=True, timeout=15)
output = result.stdout + result.stderr
assert result.returncode > 0, (result.returncode, output)
assert "Spatial coverage missing:" in output, output
assert description in output, output
assert "inputdata: uncovered target sites" in output, output
