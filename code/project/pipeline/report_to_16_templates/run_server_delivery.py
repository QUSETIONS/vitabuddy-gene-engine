from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DEFAULT_REMOTE_USERS_ROOT = "/lakebase/opt/prewell-bgi/users"
DEFAULT_REMOTE_OUTPUT_NAME = "interpreted"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="One-command launcher for the local-to-server WGS phase1 delivery bridge."
    )
    parser.add_argument("plan", nargs="?", choices=("advice", "full"), default="advice")
    parser.add_argument("--case-id", default="100000000000")
    parser.add_argument(
        "--mutation-json",
        default=str(ROOT / "data" / "10010_report.json"),
        help="Local report JSON used as the phase1 input.",
    )
    parser.add_argument(
        "--remote-users-root",
        default=DEFAULT_REMOTE_USERS_ROOT,
        help="Remote root that contains the 12-digit testBoxNo directories.",
    )
    parser.add_argument(
        "--remote-output-name",
        default=DEFAULT_REMOTE_OUTPUT_NAME,
        help="Remote subdirectory under the case folder that receives the delivery package.",
    )
    parser.add_argument(
        "--remote-output-dir",
        default=None,
        help="Override the full remote output directory.",
    )
    parser.add_argument("--no-clean", action="store_true")
    parser.add_argument("--skip-upload", action="store_true")
    parser.add_argument("--clear-remote", action="store_true")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    cmd = [
        sys.executable,
        str(ROOT / "wgs_phase1_pipeline" / "run_server_case_bridge.py"),
        "--case-id",
        args.case_id,
        "--mutation-json",
        args.mutation_json,
        "--remote-users-root",
        args.remote_users_root,
        "--remote-output-name",
        args.remote_output_name,
        "--llm-plan",
        args.plan,
    ]
    if args.remote_output_dir:
        cmd.extend(["--remote-output-dir", args.remote_output_dir])
    if args.no_clean:
        cmd.append("--no-clean")
    if args.skip_upload:
        cmd.append("--skip-upload")
    if args.clear_remote:
        cmd.append("--clear-remote")
    print("RUN", " ".join(cmd))
    return subprocess.call(cmd, cwd=str(ROOT))


if __name__ == "__main__":
    raise SystemExit(main())
