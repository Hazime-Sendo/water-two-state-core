import sys, pathlib
W = pathlib.Path(__file__).resolve().parent.parent
for p in (W / "code", W / "baseline_frozen" / "src"): sys.path.insert(0, str(p))
