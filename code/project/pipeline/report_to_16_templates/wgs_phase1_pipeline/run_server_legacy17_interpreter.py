from __future__ import annotations

import argparse
from collections.abc import Mapping
import json
import posixpath
import shlex
import sys
import time
from pathlib import Path
from typing import TypedDict, cast

import paramiko

from run_10010_acceptance_demo import PROJECT_ROOT, reset_run_root
from run_server_case_bridge import (
    DEFAULT_REMOTE_HOST,
    DEFAULT_REMOTE_PASSWORD,
    DEFAULT_REMOTE_PORT,
    DEFAULT_REMOTE_USER,
    DEFAULT_REMOTE_USERS_ROOT,
)


DEFAULT_REPORT_USER_ID = "10010"
DEFAULT_REMOTE_REPORTS_ROOT = "/mnt/oss/reports"
DEFAULT_LEGACY_CODE_ROOT = "/opt/prewell-bgi/legacy_local_imports/Gene2Report"
DEFAULT_LEGACY_TEMPLATE_ROOT = "/opt/prewell-bgi/legacy_local_imports/new2"
DEFAULT_LEGACY_PYTHONPATH = "/opt/prewell-bgi/legacy_local_imports/pydeps"
DEFAULT_LEGACY_PYTHON_BIN = "/opt/prewell-bgi/legacy_local_imports/venv_gene2report/bin/python"
DEFAULT_CASE_OUTPUT_NAME = "interpreted_legacy17_server_run"


class Legacy17Args(argparse.Namespace):
    case_id: str = ""
    report_user_id: str = ""
    report_json: str = ""
    ssh_host: str = ""
    ssh_port: int = 0
    ssh_user: str = ""
    ssh_password: str = ""
    remote_users_root: str = ""
    remote_reports_root: str = ""
    legacy_code_root: str = ""
    legacy_template_root: str = ""
    legacy_pythonpath: str = ""
    legacy_python_bin: str = ""
    case_output_name: str = ""
    monitor_interval_sec: int = 0
    timeout_sec: int = 0
    max_attempts: int = 0
    skip_run: bool = False
    clear_case_output: bool = False
    no_clean_local: bool = False


class RunSummary(TypedDict):
    status: str
    json_count: int
    expected_count: int
    elapsed_seconds: float
    process_alive: bool
    log_tail: str
    files: list[str]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Upload a local 10010_report.json to the remote legacy Gene2Report interpreter, "
            "run the 17-template server-side interpretation flow, and copy the results into "
            "the remote case directory."
        )
    )
    _ = parser.add_argument("--case-id", default="100000000000", help="Remote 12-digit testBoxNo.")
    _ = parser.add_argument(
        "--report-user-id",
        default=DEFAULT_REPORT_USER_ID,
        help="Legacy report user id used under /mnt/oss/reports/{user_id}.",
    )
    _ = parser.add_argument(
        "--report-json",
        default=str(PROJECT_ROOT / "data" / "10010_report.json"),
        help="Local report JSON sent to the legacy remote interpreter.",
    )
    _ = parser.add_argument("--ssh-host", default=DEFAULT_REMOTE_HOST)
    _ = parser.add_argument("--ssh-port", type=int, default=DEFAULT_REMOTE_PORT)
    _ = parser.add_argument("--ssh-user", default=DEFAULT_REMOTE_USER)
    _ = parser.add_argument("--ssh-password", default=DEFAULT_REMOTE_PASSWORD)
    _ = parser.add_argument("--remote-users-root", default=DEFAULT_REMOTE_USERS_ROOT)
    _ = parser.add_argument("--remote-reports-root", default=DEFAULT_REMOTE_REPORTS_ROOT)
    _ = parser.add_argument("--legacy-code-root", default=DEFAULT_LEGACY_CODE_ROOT)
    _ = parser.add_argument("--legacy-template-root", default=DEFAULT_LEGACY_TEMPLATE_ROOT)
    _ = parser.add_argument("--legacy-pythonpath", default=DEFAULT_LEGACY_PYTHONPATH)
    _ = parser.add_argument(
        "--legacy-python-bin",
        default=DEFAULT_LEGACY_PYTHON_BIN,
        help="Remote Python binary used to launch the legacy interpreter.",
    )
    _ = parser.add_argument(
        "--case-output-name",
        default=DEFAULT_CASE_OUTPUT_NAME,
        help="Remote subdirectory under the case folder that receives the 17 JSON files.",
    )
    _ = parser.add_argument("--monitor-interval-sec", type=int, default=20)
    _ = parser.add_argument("--timeout-sec", type=int, default=1800)
    _ = parser.add_argument(
        "--max-attempts",
        type=int,
        default=3,
        help="How many times to relaunch the legacy interpreter when it stops before producing all 17 templates.",
    )
    _ = parser.add_argument(
        "--skip-run",
        action="store_true",
        help="Do not launch the interpreter again; only reuse existing /mnt/oss/reports/{user_id}/interpreted results.",
    )
    _ = parser.add_argument(
        "--clear-case-output",
        action="store_true",
        help="Clear the remote case output directory before copying JSON results into it.",
    )
    _ = parser.add_argument(
        "--no-clean-local",
        action="store_true",
        help="Keep the local summary output directory instead of resetting it.",
    )
    return parser


def resolve_run_root(args: Legacy17Args) -> Path:
    return (PROJECT_ROOT / "outputs" / f"server_legacy17_case_{args.case_id}_{args.report_user_id}").resolve()


def quote(value: str) -> str:
    return shlex.quote(value)


def remote_exec(ssh: paramiko.SSHClient, command: str, timeout: int = 120) -> tuple[int, str, str]:
    _stdin, stdout, stderr = ssh.exec_command(command, timeout=timeout)
    out = stdout.read().decode("utf-8", "ignore")
    err = stderr.read().decode("utf-8", "ignore")
    status = stdout.channel.recv_exit_status()
    return status, out, err


def ensure_remote_dir(sftp: paramiko.SFTPClient, remote_dir: str) -> None:
    current = ""
    for segment in remote_dir.strip("/").split("/"):
        current = f"{current}/{segment}" if current else f"/{segment}"
        try:
            _ = sftp.stat(current)
        except FileNotFoundError:
            sftp.mkdir(current)


def list_remote_json_files(sftp: paramiko.SFTPClient, remote_dir: str) -> list[str]:
    try:
        names = sftp.listdir(remote_dir)
    except FileNotFoundError:
        return []
    return sorted(name for name in names if name.endswith(".json"))


def upload_report_json(sftp: paramiko.SFTPClient, local_report: Path, remote_report_dir: str, report_user_id: str) -> str:
    ensure_remote_dir(sftp, remote_report_dir)
    remote_report_path = posixpath.join(remote_report_dir, f"{report_user_id}_report.json")
    _ = sftp.put(str(local_report), remote_report_path)
    return remote_report_path


def get_template_count(sftp: paramiko.SFTPClient, remote_template_root: str) -> int:
    return len(list_remote_json_files(sftp, remote_template_root))


def verify_remote_runtime(ssh: paramiko.SSHClient, args: Legacy17Args) -> dict[str, str]:
    checks = {
        "legacy_code_root": args.legacy_code_root,
        "legacy_template_root": args.legacy_template_root,
        "legacy_pythonpath": args.legacy_pythonpath,
        "legacy_python_bin": args.legacy_python_bin,
    }
    lines = ["set -e"]
    for label, path in checks.items():
        path_kind = "-x" if label == "legacy_python_bin" else "-d"
        lines.append(f"test {path_kind} {quote(path)}")
        lines.append(f"printf '%s\\t%s\\n' {quote(label)} {quote(path)}")
    lines.append(f"{quote(args.legacy_python_bin)} -V")
    import_probe = 'import cyvcf2, jinja2, redis, openai; print("python_imports_ok")'
    lines.append(
        " ".join(
            [
                "env",
                f"PYTHONPATH={quote(args.legacy_pythonpath)}",
                quote(args.legacy_python_bin),
                "-c",
                quote(import_probe),
            ]
        )
    )
    status, out, err = remote_exec(ssh, "\n".join(lines), timeout=120)
    if status != 0:
        raise RuntimeError(f"Remote legacy runtime preflight failed.\nSTDOUT:\n{out}\nSTDERR:\n{err}")
    result: dict[str, str] = {}
    for line in out.splitlines():
        if "\t" in line:
            key, value = line.split("\t", 1)
            result[key.strip()] = value.strip()
            continue
        stripped = line.strip()
        if stripped.startswith("Python "):
            result["python_version"] = stripped
        elif stripped:
            _ = result.setdefault("preflight_notes", stripped)
    return result


def launch_remote_interpreter(ssh: paramiko.SSHClient, args: Legacy17Args, remote_report_dir: str) -> tuple[str, str]:
    log_path = posixpath.join(remote_report_dir, f"llm_interpreter_{args.report_user_id}.log")
    interpreted_dir = posixpath.join(remote_report_dir, "interpreted")
    launch_inner = (
        "set -e; "
        f"export PYTHONPATH={quote(args.legacy_pythonpath)}; "
        f"export PATH={quote(posixpath.dirname(args.legacy_python_bin))}:$PATH; "
        f"cd {quote(args.legacy_code_root)}; "
        f"exec {quote(args.legacy_python_bin)} llm_interpreter.py -u {quote(args.report_user_id)}"
    )
    command = "\n".join(
        [
            "set -e",
            f"ln -sfn {quote(args.legacy_template_root)} /root/workspace",
            f"mkdir -p {quote(interpreted_dir)}",
            f"rm -f {quote(interpreted_dir)}/*.json",
            f"nohup bash -lc {quote(launch_inner)} > {quote(log_path)} 2>&1 & echo $!",
        ]
    )
    status, out, err = remote_exec(ssh, command, timeout=120)
    if status != 0:
        raise RuntimeError(f"Failed to launch remote interpreter.\nSTDOUT:\n{out}\nSTDERR:\n{err}")
    pid = out.strip().splitlines()[-1].strip()
    return pid, log_path


def monitor_remote_run(
    ssh: paramiko.SSHClient,
    sftp: paramiko.SFTPClient,
    interpreted_dir: str,
    log_path: str,
    expected_count: int,
    pid: str | None,
    interval_sec: int,
    timeout_sec: int,
) -> RunSummary:
    started = time.time()
    last_count = -1
    last_log_tail = ""
    while True:
        current_files = list_remote_json_files(sftp, interpreted_dir)
        current_count = len(current_files)
        if current_count != last_count:
            print(f"REMOTE_PROGRESS json_files={current_count}/{expected_count}", flush=True)
            last_count = current_count

        process_alive = False
        if pid:
            status, out, _ = remote_exec(ssh, f"ps -p {quote(pid)} -o pid=", timeout=60)
            process_alive = status == 0 and bool(out.strip())

        status, out, _ = remote_exec(
            ssh,
            f"tail -n 20 {quote(log_path)} 2>/dev/null || true",
            timeout=60,
        )
        if status == 0:
            last_log_tail = out

        if current_count >= expected_count:
            return {
                "status": "completed",
                "json_count": current_count,
                "expected_count": expected_count,
                "elapsed_seconds": round(time.time() - started, 3),
                "process_alive": process_alive,
                "log_tail": last_log_tail,
                "files": current_files,
            }
        if pid and not process_alive:
            return {
                "status": "stopped_before_complete",
                "json_count": current_count,
                "expected_count": expected_count,
                "elapsed_seconds": round(time.time() - started, 3),
                "process_alive": process_alive,
                "log_tail": last_log_tail,
                "files": current_files,
            }
        if time.time() - started > timeout_sec:
            return {
                "status": "timeout",
                "json_count": current_count,
                "expected_count": expected_count,
                "elapsed_seconds": round(time.time() - started, 3),
                "process_alive": process_alive,
                "log_tail": last_log_tail,
                "files": current_files,
            }
        time.sleep(interval_sec)


def copy_results_to_case_dir(ssh: paramiko.SSHClient, args: Legacy17Args, interpreted_dir: str) -> dict[str, object]:
    remote_case_dir: str = posixpath.join(args.remote_users_root.rstrip("/"), args.case_id, args.case_output_name)
    clear_clause = f"rm -f {quote(remote_case_dir)}/*.json" if args.clear_case_output else "true"
    command = "\n".join(
        [
            "set -e",
            f"mkdir -p {quote(remote_case_dir)}",
            clear_clause,
            f"cp -f {quote(interpreted_dir)}/*.json {quote(remote_case_dir)}/",
            f"find {quote(remote_case_dir)} -maxdepth 1 -type f | sort",
        ]
    )
    status, out, err = remote_exec(ssh, command, timeout=120)
    if status != 0:
        raise RuntimeError(f"Failed to copy results into remote case directory.\nSTDOUT:\n{out}\nSTDERR:\n{err}")
    copied_files = [line.strip() for line in out.splitlines() if line.strip()]
    return {
        "remote_case_output_dir": remote_case_dir,
        "copied_file_count": len(copied_files),
        "copied_files": copied_files,
    }


def build_run_command(args: Legacy17Args) -> str:
    parts = [
        sys.executable,
        str((PROJECT_ROOT / "run_server_legacy17.py").resolve()),
        "--case-id",
        args.case_id,
        "--report-user-id",
        args.report_user_id,
    ]
    if args.skip_run:
        parts.append("--skip-run")
    if args.clear_case_output:
        parts.append("--clear-case-output")
    if args.no_clean_local:
        parts.append("--no-clean-local")
    if args.max_attempts != 3:
        parts.extend(["--max-attempts", str(args.max_attempts)])
    return " ".join(shlex.quote(part) for part in parts)


def write_delivery_artifacts(run_root: Path, payload: Mapping[str, object], run_command: str) -> None:
    summary = cast(RunSummary, payload["run_summary"])
    copy_summary = cast(dict[str, object], payload["copy_summary"])
    copied_files = cast(list[str], copy_summary["copied_files"])
    manifest = {
        "title": "legacy17_server_delivery",
        "run_command": run_command,
        "input": {
            "case_id": payload["case_id"],
            "report_user_id": payload["report_user_id"],
            "local_report_json": payload["local_report_json"],
            "remote_report_json": payload["remote_report_json"],
        },
        "runtime": payload["runtime"],
        "output": {
            "remote_interpreted_dir": payload["remote_interpreted_dir"],
            "remote_case_output_dir": copy_summary["remote_case_output_dir"],
            "expected_template_count": payload["expected_template_count"],
            "actual_json_count": summary["json_count"],
            "copied_file_count": copy_summary["copied_file_count"],
            "copied_files": copied_files,
        },
        "execution": {
            "status": summary["status"],
            "elapsed_seconds": summary["elapsed_seconds"],
            "attempt_count": len(cast(list[dict[str, object]], payload["attempts"])),
            "knowledge_base_uploaded": payload["knowledge_base_uploaded"],
            "knowledge_base_note": payload["knowledge_base_note"],
        },
    }
    manifest_path = run_root / "delivery_manifest.json"
    _ = manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")

    markdown_lines = [
        "# Legacy17 服务器交付摘要",
        "",
        "## 运行命令",
        "",
        "```bash",
        run_command,
        "```",
        "",
        "## 输入",
        "",
        f"- 检测编号: `{payload['case_id']}`",
        f"- 报告用户编号: `{payload['report_user_id']}`",
        f"- 本地输入 JSON: `{payload['local_report_json']}`",
        f"- 远端输入 JSON: `{payload['remote_report_json']}`",
        "",
        "## 运行时",
        "",
        f"- 远端 Python: `{cast(dict[str, str], payload['runtime'])['legacy_python_bin']}`",
        f"- 远端 PYTHONPATH: `{cast(dict[str, str], payload['runtime'])['legacy_pythonpath']}`",
        f"- Python 版本: `{cast(dict[str, str], payload['runtime']).get('python_version', 'unknown')}`",
        "",
        "## 输出",
        "",
        f"- 远端中间目录: `{payload['remote_interpreted_dir']}`",
        f"- 远端交付目录: `{copy_summary['remote_case_output_dir']}`",
        f"- 预期模板数: `{payload['expected_template_count']}`",
        f"- 实际 JSON 数: `{summary['json_count']}`",
        f"- 运行状态: `{summary['status']}`",
        f"- 总耗时: `{summary['elapsed_seconds']}` 秒",
        f"- 重试次数: `{len(cast(list[dict[str, object]], payload['attempts']))}`",
        "",
        "## 17 个输出文件",
        "",
    ]
    markdown_lines.extend(f"- `{Path(file_path).name}`" for file_path in copied_files)
    markdown_lines.extend(
        [
            "",
            "## 说明",
            "",
            f"- 知识库是否上传到服务器: `{payload['knowledge_base_uploaded']}`",
            f"- 备注: {payload['knowledge_base_note']}",
        ]
    )
    summary_path = run_root / "delivery_summary.md"
    _ = summary_path.write_text("\n".join(markdown_lines) + "\n", encoding="utf-8")


def main() -> int:
    args = cast(Legacy17Args, build_parser().parse_args())
    local_report = Path(args.report_json).resolve()
    if not local_report.exists():
        raise SystemExit(f"Missing local report JSON: {local_report}")

    run_root = resolve_run_root(args)
    if args.no_clean_local:
        run_root.mkdir(parents=True, exist_ok=True)
    else:
        reset_run_root(run_root, PROJECT_ROOT)

    local_report_copy = run_root / local_report.name
    _ = local_report_copy.write_bytes(local_report.read_bytes())

    remote_report_dir: str = posixpath.join(args.remote_reports_root.rstrip("/"), args.report_user_id)
    interpreted_dir: str = posixpath.join(remote_report_dir, "interpreted")

    ssh = paramiko.SSHClient()
    ssh.set_missing_host_key_policy(paramiko.AutoAddPolicy())
    ssh.connect(
        args.ssh_host,
        port=args.ssh_port,
        username=args.ssh_user,
        password=args.ssh_password,
        timeout=30,
    )
    sftp = ssh.open_sftp()
    try:
        runtime_info = verify_remote_runtime(ssh, args)
        remote_report_path = upload_report_json(sftp, local_report, remote_report_dir, args.report_user_id)
        expected_count = get_template_count(sftp, args.legacy_template_root)
        pid = None
        log_path = posixpath.join(remote_report_dir, f"llm_interpreter_{args.report_user_id}.log")
        attempts: list[dict[str, object]] = []
        if args.skip_run:
            summary = monitor_remote_run(
                ssh,
                sftp,
                interpreted_dir,
                log_path=log_path,
                expected_count=expected_count,
                pid=pid,
                interval_sec=args.monitor_interval_sec,
                timeout_sec=args.timeout_sec,
            )
            attempts.append(
                {
                    "attempt": 1,
                    "pid": pid,
                    "log_path": log_path,
                    "summary": summary,
                }
            )
        else:
            summary: RunSummary | None = None
            for attempt_index in range(1, args.max_attempts + 1):
                pid, log_path = launch_remote_interpreter(ssh, args, remote_report_dir)
                summary = monitor_remote_run(
                    ssh,
                    sftp,
                    interpreted_dir,
                    log_path=log_path,
                    expected_count=expected_count,
                    pid=pid,
                    interval_sec=args.monitor_interval_sec,
                    timeout_sec=args.timeout_sec,
                )
                attempts.append(
                    {
                        "attempt": attempt_index,
                        "pid": pid,
                        "log_path": log_path,
                        "summary": summary,
                    }
                )
                if summary["status"] == "completed":
                    break
            if summary is None:
                raise RuntimeError("Legacy interpreter did not produce any attempt summary.")
        copy_summary = copy_results_to_case_dir(ssh, args, interpreted_dir)
    finally:
        sftp.close()
        ssh.close()

    payload = {
        "case_id": args.case_id,
        "report_user_id": args.report_user_id,
        "local_report_json": str(local_report),
        "remote_report_json": remote_report_path,
        "remote_report_dir": remote_report_dir,
        "remote_interpreted_dir": interpreted_dir,
        "remote_log_path": log_path,
        "runtime": runtime_info,
        "expected_template_count": expected_count,
        "remote_pid": pid,
        "attempts": attempts,
        "run_summary": summary,
        "copy_summary": copy_summary,
        "knowledge_base_uploaded": False,
        "knowledge_base_note": "The legacy server run uploads only the sample report JSON. Knowledge-base files are not copied to the server.",
    }
    report_path = run_root / "server_legacy17_run_report.json"
    _ = report_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    write_delivery_artifacts(run_root, payload, build_run_command(args))

    print("Server legacy17 interpreter completed", flush=True)
    print(f"- case_id: {args.case_id}", flush=True)
    print(f"- report_user_id: {args.report_user_id}", flush=True)
    print(f"- remote_interpreted_dir: {interpreted_dir}", flush=True)
    print(f"- expected_template_count: {expected_count}", flush=True)
    print(f"- actual_json_count: {summary['json_count']}", flush=True)
    print(f"- run_status: {summary['status']}", flush=True)
    print(f"- copied_file_count: {copy_summary['copied_file_count']}", flush=True)
    print(f"- remote_case_output_dir: {copy_summary['remote_case_output_dir']}", flush=True)
    print(f"- report_json: {report_path}", flush=True)

    if summary["status"] != "completed":
        raise SystemExit(1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
