"""Check assertion messages and local termination when MPI_Abort returns."""

import argparse
from pathlib import Path
import re
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("assert_mode", choices=("enabled", "disabled"))
    args = parser.parse_args()
    executable = args.executable.resolve()
    status = 0
    scenarios = {
        "pass": "",
        "assert": "Debug assertion message" if args.assert_mode == "enabled" else "",
        "insist": "Always-on assertion message",
    }
    abort_marker = "ASSERT_MPI_ABORT_RETURNED"
    for scenario, message in scenarios.items():
        result = subprocess.run(
            [str(executable), scenario], capture_output=True, text=True, errors="replace")
        sys.stdout.write(result.stdout)
        sys.stderr.write(result.stderr)
        before_abort, aborted, _ = result.stderr.partition(abort_marker)
        if message:
            diagnostic = re.search(
                rf"Panic! Assertion failed at [^\r\n]*vtkhdf_assert_test\.F90:\d+: {re.escape(message)}$",
                before_abort, re.MULTILINE)
            valid = result.returncode != 0 and aborted and diagnostic
        else:
            valid = result.returncode == 0 and not aborted and "Panic!" not in result.stderr
        if not valid:
            sys.stderr.write(
                f"{scenario}: unexpected result (exit={result.returncode}, "
                f"MPI_Abort called={bool(aborted)}, expected message={message!r})\n")
            status = 1
    return status


if __name__ == "__main__":
    sys.exit(main())
