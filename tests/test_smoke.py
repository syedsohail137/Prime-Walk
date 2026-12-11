import subprocess
import sys


def run(name, executable, args, expected):
    result = subprocess.run(
        [executable, *args],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=60,
        check=False,
    )
    if result.returncode != 0:
        raise AssertionError(
            f"{name} exited with {result.returncode}\n{result.stdout}"
        )
    for text in expected:
        if text not in result.stdout:
            raise AssertionError(f"{name} missing output: {text!r}")
    print(f"PASS {name}")


def main():
    if len(sys.argv) != 5:
        raise SystemExit(
            "usage: test_smoke.py prime_walk prime_walk_v0 prime_walk_v1a prime_walk_v1b"
        )

    main_exe, v0_exe, v1a_exe, v1b_exe = sys.argv[1:]

    run(
        "main",
        main_exe,
        [],
        [
            "Primes attempted:",
            "UNBIASED SO(3) INTEGRATION ERROR",
            "Empirical Convergence Exponent alpha",
        ],
    )
    run(
        "V0",
        v0_exe,
        ["--limit", "100000", "--sample", "1"],
        [
            "Prime Walk - 1B Test",
            "SUMMARY",
            "Total primes streamed:",
            "Balanced 4-square found:",
            "Det>1 violations:",
        ],
    )
    run(
        "V1/A",
        v1a_exe,
        [],
        [
            "S^3_+ HAAR-MEASURE QMC BENCHMARK",
            "Haar Prime Walk (S4 Orbit)",
            "Monte Carlo (Exact Haar)",
        ],
    )
    run(
        "V1/B",
        v1b_exe,
        [],
        [
            "SO(3) NUMERICAL INTEGRATION ERROR",
            "Haar Prime Walk",
            "Empirical Convergence Exponent alpha",
        ],
    )


if __name__ == "__main__":
    main()
