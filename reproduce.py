"""Reproduce the README checks without changing the source or reference files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

BASE = Path(__file__).resolve().parent
FLAGS = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
PY = ["-E", "-X", "utf8", "-B", "-u"]


def verify():
    files = []
    rows = (BASE / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for row in rows:
        digest, name = row.split("  ", 1)
        path = BASE / name
        if not path.resolve().is_relative_to(BASE) or not path.is_file():
            raise ValueError("Missing or invalid path: " + name)
        with path.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError("SHA-256 mismatch: " + name)
        files.append(Path(name))
    if not files:
        raise ValueError("Empty manifest")
    print(f"SHA-256 OK ({len(files)} files)", flush=True)
    return files


def setup(tmp, files):
    env = tmp / "venv"
    python = env / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    print("Creating a temporary Python environment ...", flush=True)
    subprocess.run([sys.executable, "-I", "-m", "venv", "--without-pip", env],
                   creationflags=FLAGS, check=True)
    cmd = [sys.executable, "-I", "-m", "pip", "--python", python,
           "--disable-pip-version-check", "--no-input", "install", "--only-binary=:all:",
           "--no-compile", "--progress-bar", "off", "-r", BASE / "requirements.txt"]
    wheels = [p for p in files if p.parts[0] == "wheels"]
    if wheels:
        if sys.platform != "win32" or sys.implementation.cache_tag != "cpython-313" or sys.maxsize <= 2**32:
            raise ValueError("Use the portable edition or install the requirements manually.")
        wheel_dir = tmp / "wheels"
        wheel_dir.mkdir()
        for wheel in wheels:
            shutil.copyfile(BASE / wheel, wheel_dir / wheel.name)
        cmd.extend(["--no-index", "--no-cache-dir", "--find-links", wheel_dir])
        print("Installing bundled Windows wheels offline ...", flush=True)
    subprocess.run(cmd, creationflags=FLAGS, check=True)
    return python


def run(python, work, *args):
    command = [python, *PY, *args]
    lines = []
    with subprocess.Popen(command, cwd=work, creationflags=FLAGS, stdout=subprocess.PIPE,
                          text=True, encoding="utf-8") as child:
        for line in child.stdout:
            print(line, end="", flush=True)
            lines.append(line.rstrip("\n"))
        if child.wait():
            raise subprocess.CalledProcessError(child.returncode, command)
    return lines


def require(condition, message):
    if not condition:
        raise ValueError(message)


def examples(python, work):
    print("\n[Examples] Comparing 13 and 14 sites", flush=True)
    lines = run(python, work, "generalN/compare_13_14.py", "--svg")
    require("N=14 crossing: Gamma/J = 20.88488" in lines, "Unexpected crossing")
    for name in ("fig_13_14.svg", "fig_13_14_en.svg"):
        rel = Path("generalN") / name
        require((work / rel).read_bytes() == (BASE / rel).read_bytes(), f"Different figure: {rel}")
        print(name, "matched", flush=True)

    print("\n[Examples] Four-site counterexample", flush=True)
    lines = run(python, work, "generalN/finite_gamma.py", "a")
    signs = re.findall(r"exact sign ([+-])", "\n".join(lines))
    require(signs == ["-", "+", "-"], f"Unexpected exact signs: {signs}")

    print("\n[Examples] Small-gradient bound", flush=True)
    lines = run(python, work, "generalN/codex_proof/check_small_gradient.py")
    require(any("65 transformed coefficients positive, minimum 8142" in s for s in lines),
            "Unexpected coefficient bound")

    print("\n[Examples] Exact positive root counts", flush=True)
    lines = run(python, work, "-c",
                "from generalN.exact_strong_noise import analyse_fast\n"
                "print([analyse_fast(n)['n_positive_roots'] for n in (13,14)])")
    require(lines[-1:] == ["[1, 0]"], "Unexpected root counts")
    print("PASS: 4 examples, including both SVGs", flush=True)


def proofs(python, work):
    for script, record, count in [("check", "checks", 6), ("previous", "previous", 11)]:
        print(f"\n[Proof checks] {script}.py ({count} checks)", flush=True)
        folder = Path("generalN/theta_proof")
        lines = run(python, work, folder / (script + ".py"))
        expected = (BASE / folder / (record + ".txt")).read_text(encoding="utf-8-sig")
        require(lines == expected.splitlines() and sum(" matched" in s for s in lines) == count,
                f"Unexpected summary for {script}.py")
    print("PASS: 17 proof checks matched the saved records", flush=True)


def couplings(python, work, jobs):
    lines = run(python, work, "verification/check_couplings.py", "--jobs", str(jobs))
    require(lines[-1:] == ["PASS 50 coupling checks"], "Incomplete coupling checks")


def critical_exponent(python, work, jobs, quick):
    """Build the interval programs in a temporary tree, then replay the latest chapter."""
    compiler = shutil.which("cl.exe")
    require(sys.platform == "win32" and compiler and
            os.environ.get("VSCMD_ARG_TGT_ARCH") == "x64",
            "Open an x64 Native Tools Command Prompt for Visual Studio 2022.")
    folder = Path("generalN/ratio_current")
    command = [folder / "run.py", "--jobs", str(jobs)]
    for name, source in [("central", "central/verify.cpp"), ("far", "far/check.cpp"),
                         ("depth", "far/depth.cpp")]:
        exe = work / (name + ".exe")
        subprocess.run([compiler, "/nologo", "/std:c++17", "/O2", "/fp:precise",
                        "/EHsc", folder / source, "/Fe:" + str(exe)],
                       cwd=work, creationflags=FLAGS, check=True)
        command.extend(["--" + name, exe])
    if quick:
        command.append("--quick")
    lines = run(python, work, *command)
    marker = "PASS smoke test only" if quick else "PASS current chapter, with the cited earlier lemmas"
    require(marker in lines, "Missing verification summary")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--setup", action="store_true", help="install dependencies into a temporary venv")
    parser.add_argument("--serial", action="store_true", help="run only one check at a time")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--verify-only", action="store_true", help="check SHA-256 only")
    modes.add_argument("--examples", action="store_true", help="run only the four README examples")
    modes.add_argument("--proofs", action="store_true", help="run only the 17 proof checks")
    modes.add_argument("--couplings", action="store_true", help="run only the 50 coupling checks")
    modes.add_argument("--current", action="store_true", help="replay the global minimizer proof (MSVC x64)")
    modes.add_argument("--current-quick", action="store_true", help="smoke test the global minimizer code (MSVC x64)")
    args = parser.parse_args()
    files = verify()
    if args.verify_only:
        print("PASS")
        return
    require(__debug__, "Run without -O or -OO (leave assertions enabled).")
    require(sys.version_info[:2] == (3, 13), "Use Python 3.13 with pip and venv.")
    with tempfile.TemporaryDirectory(prefix="qtr-") as folder:
        tmp = Path(folder).resolve()
        for parent in tmp.parents:
            if (parent / ".codex_math_dependencies").is_dir():
                raise ValueError("Choose a clean temporary directory (TMPDIR or TEMP).")
        work = tmp / "source"
        for rel in files:
            if rel.parts[0] == "generalN" or rel.as_posix() == "verification/check_couplings.py":
                (work / rel).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(BASE / rel, work / rel)
        python = setup(tmp, files) if args.setup else sys.executable
        versions = run(python, work, "-c",
                       "from importlib.metadata import version\n"
                       "for p in ('numpy', 'python-flint', 'sympy', 'mpmath'):\n"
                       "    print(p+'=='+version(p))")
        pins = (BASE / "requirements.txt").read_text(encoding="utf-8").splitlines()
        require(versions == pins, "Dependency versions differ. Run reproduce.py --setup.")
        if args.current or args.current_quick:
            critical_exponent(python, work, 1 if args.serial else 3, args.current_quick)
            print("\nPASS", flush=True)
            return
        all_groups = not (args.examples or args.proofs or args.couplings)
        if all_groups or args.examples:
            examples(python, work)
        # The coupling runner makes its own copies. The reversal checks use
        # only the original reference files and their own temporary outputs.
        with ThreadPoolExecutor(max_workers=1 if args.serial else 2) as pool:
            tasks = []
            if all_groups or args.couplings:
                tasks.append(pool.submit(couplings, python, work, 1 if args.serial else 3))
            if all_groups or args.proofs:
                tasks.append(pool.submit(proofs, python, work))
            for task in tasks:
                task.result()
    print("\nPASS", flush=True)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        sys.exit(f"FAIL: {exc}")
