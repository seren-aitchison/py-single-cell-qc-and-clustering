import subprocess, sys, time
for scr in ["scripts/01_sc_qc_hvg_and_markers.py"]:
    t0 = time.perf_counter()
    res = subprocess.run([sys.executable, scr], check=False)
    if res.returncode != 0:
        raise RuntimeError(f"Failed running {scr}")
    print(f"Completed {scr} in {time.perf_counter() - t0:.2f}s")
