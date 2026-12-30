"""Check identities, baseline illustrations and archived study controls."""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.linalg import expm

source = Path(__file__).resolve().parent
for angle in (np.arctan(1e-7), np.pi/8):
    for z in (0, 1, 1.5, .4+.7j, 1.5-2j):
        generator = np.array([[0, 1-z, 1, 0], [-1-z, 0, 0, 0],
                              [-4*z*z, 0, 0, 1-z], [0, 0, -1-z, 0]])
        transfer = expm(angle*generator)[2:, 2:]
        expected = np.cos(z*angle)**2 - (z*np.sin(angle))**2
        np.testing.assert_allclose(np.linalg.det(transfer), expected, rtol=0, atol=1e-12)
if not (12*81*14**2 < 250000 and 9*14**3*29 < 10**6
        and 11/(1/4096-1e-5) < 47000 and 2*10**15*(1+10**5) < 10**23):
    raise SystemExit("Gradient, divergence or absorption constant failed")
print("PASS edge transfer samples and diffusion constants", flush=True)
python = [sys.executable, "-B", "-E"]
for name in ("examples.py", "analysis_check.py", "diffusion_check.py", "stabilization_check.py"):
    print("Running", name, flush=True)
    subprocess.run([*python, name], cwd=source, check=True)

print("No field validation or continuum certification from numerical checks.")
