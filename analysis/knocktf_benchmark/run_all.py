"""Run the KnockTF benchmark end to end: build_regulomes.py, run_ulm.py, evaluate.py.

The KnockTF files must be in the data folder first (python download_inputs.py).
Usage: python run_all.py [--repo-root DIR] [--data-dir DIR] [--out-dir DIR] [--collectri FILE] [--dorothea FILE]
"""
import benchlib as bl
import build_regulomes
import evaluate
import run_ulm

if __name__ == "__main__":
    paths = bl.parse_args(__doc__.splitlines()[0])
    bl.check_inputs(paths, *build_regulomes.INPUTS, *run_ulm.INPUTS, *evaluate.INPUTS)
    for step in (build_regulomes, run_ulm, evaluate):
        print(f"\n=== {step.__name__}.py", flush=True)
        step.main(paths)
