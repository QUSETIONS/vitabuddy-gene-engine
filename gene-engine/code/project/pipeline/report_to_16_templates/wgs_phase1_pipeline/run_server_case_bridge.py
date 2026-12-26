from __future__ import annotations

import argparse
import csv
import json
import posixpath
import stat
import subprocess
import sys
from pathlib import Path
from typing import Any

import paramiko

from run_10010_acceptance_demo import PROJECT_ROOT, load_json, reset_run_root


DEFAULT_REMOTE_HOST = "47.99.83.110"
DEFAULT_REMOTE_PORT = 22
DEFAULT_REMOTE_USER = "root"
DEFAULT_REMOTE_PASSWORD = ""
DEFAULT_REMOTE_USERS_ROOT = "/opt/prewell-bgi/users"
DEFAULT_REMOTE_OUTPUT_NAME = "interpreted_phase1_bridge"
DEFAULT_LLM_API_KEY_ENV = "DEEPSEEK_API_KEY"
DEFAULT_LLM_MODEL = "deepseek-v4-flash"
DEFAULT_LLM_PROVIDER = "openai_compat"
DEFAULT_LLM_BASE_URL = "https://mydamoxing.cn"

DEFAULT_TEXT_FILES = (
    "filled_templates.md",
    "pipeline_log.txt",
)
DEFAULT_JSON_FILES = (
    "filled_templates.json",
    "run_report.json",
    "token_usage.json",
    "llm_advice_report.json",
)
DEFAULT_CSV_FILES = ("evidence_trace.csv",)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run the local WGS phase1 backend pipeline, sanitize knowledge-base references, "
            "and upload only delivery artifacts to a remote server directory."
        )
    )
    parser.add_argument("--case-id", default="100000000000", help="Remote 12-digit testBoxNo.")
    parser.add_argument(
        "--mutation-json",
        default=str(PROJECT_ROOT / "data" / "10010_report.json"),
        help="Local personal mutation JSON used as pipeline input.",
    )
    parser.add_argument(
        "--backend-output-dir",
        default=None,
        help="Optional local output directory for the raw backend pipeline run.",
    )
    parser.add_argument(
        "--delivery-dir",
        default=None,
        help="Optional local directory for the sanitized delivery package.",
    )
    parser.add_argument(
        "--remote-users-root",
        default=DEFAULT_REMOTE_USERS_ROOT,
        help="Server root that contains per-case directories.",
    )
    parser.add_argument(
        "--remote-output-name",
        default=DEFAULT_REMOTE_OUTPUT_NAME,
        help="Remote subdirectory under the case folder for the uploaded delivery package.",
    )
    parser.add_argument(
        "--remote-output-dir",
        default=None,
        help="Override the full remote delivery directory. If empty, use users_root/case_id/remote_output_name.",
    )
    parser.add_argument("--ssh-host", default=DEFAULT_REMOTE_HOST)
    parser.add_argument("--ssh-port", type=int, default=DEFAULT_REMOTE_PORT)
    parser.add_argument("--ssh-user", default=DEFAULT_REMOTE_USER)
    parser.add_argument("--ssh-password", default=DEFAULT_REMOTE_PASSWORD)
    parser.add_argument("--llm-plan", choices=("advice", "full"), default="advice")
    parser.add_argument(
        "--llm-api-key-env",
        default=DEFAULT_LLM_API_KEY_ENV,
        help="Environment variable used to read the LLM API key.",
    )
    parser.add_argument("--llm-model", default=DEFAULT_LLM_MODEL)
    parser.add_argument("--llm-provider", default=DEFAULT_LLM_PROVIDER, choices=("auto", "anthropic", "openai_compat"))
    parser.add_argument("--llm-base-url", default=DEFAULT_LLM_BASE_URL)
    parser.add_argument("--llm-timeout-sec", type=int, default=240)
    parser.add_argument(
        "--llm-advice-max-items",
        type=int,
        default=None,
        help="Max final template items sent to advice generation. advice=1 by default; full=2 by default.",
    )
    parser.add_argument(
        "--llm-max-traits",
        type=int,
        default=2,
        help="Only for full mode: max traits reviewed by the controlled LLM. Use 0 for all.",
    )
    parser.add_argument("--sample-items-per-template", type=int, default=8)
    parser.add_argument("--no-clean", action="store_true", help="Keep existing local output folders.")
    parser.add_argument(
        "--skip-run",
        action="store_true",
        help="Skip the backend run and only sanitize/upload an existing backend-output-dir.",
    )
    parser.add_argument(
        "--skip-upload",
        action="store_true",
        help="Build the local delivery package but do not upload it to the remote server.",
    )
    parser.add_argument(
        "--clear-remote",
        action="store_true",
        help="Clear the remote target directory before uploading the new delivery package.",
    )
    return parser


def resolve_backend_output_dir(args: argparse.Namespace) -> Path:
    if args.backend_output_dir:
        return Path(args.backend_output_dir).resolve()
    suffix = f"server_case_{args.case_id}_{args.llm_plan}"
    return (PROJECT_ROOT / "outputs" / suffix).resolve()


def resolve_delivery_dir(args: argparse.Namespace, backend_output_dir: Path) -> Path:
    if args.delivery_dir:
        return Path(args.delivery_dir).resolve()
    return backend_output_dir / "delivery"


def resolve_remote_output_dir(args: argparse.Namespace) -> str:
    if args.remote_output_dir:
        return args.remote_output_dir.rstrip("/")
    return posixpath.join(args.remote_users_root.rstrip("/"), args.case_id, args.remote_output_name)


def build_backend_command(args: argparse.Namespace, backend_output_dir: Path) -> list[str]:
    max_advice_items = args.llm_advice_max_items
    if max_advice_items is None:
        max_advice_items = 1 if args.llm_plan == "advice" else 2

    cmd = [
        sys.executable,
        str(PROJECT_ROOT / "wgs_phase1_pipeline" / "run_backend_analysis_demo.py"),
        "--mutation-json",
        str(Path(args.mutation_json).resolve()),
        "--output-dir",
        str(backend_output_dir),
        "--llm-plan",
        args.llm_plan,
        "--llm-provider",
        args.llm_provider,
        "--llm-api-key-env",
        args.llm_api_key_env,
        "--llm-model",
        args.llm_model,
        "--llm-base-url",
        args.llm_base_url,
        "--llm-timeout-sec",
        str(args.llm_timeout_sec),
        "--llm-advice-max-items",
        str(max_advice_items),
        "--sample-items-per-template",
        str(args.sample_items_per_template),
    ]
    if args.llm_plan == "full":
        cmd.extend(["--llm-max-traits", str(args.llm_max_traits)])
    if args.no_clean:
        cmd.append("--no-clean")
    return cmd


def run_command(cmd: list[str], cwd: Path) -> None:
    print("RUN", " ".join(cmd), flush=True)
    result = subprocess.run(cmd, cwd=str(cwd), check=False)
    if result.returncode != 0:
        raise SystemExit(result.returncode)


def build_replacements(backend_output_dir: Path, delivery_dir: Path, mutation_json: Path) -> list[tuple[str, str]]:
    source_roots = [
        (PROJECT_ROOT / "outputs" / "knowledge_bases_all_expanded", "kb://knowledge_bases_all_expanded"),
        (PROJECT_ROOT / "outputs" / "trait_evidence_all_expanded", "evidence://trait_evidence_all_expanded"),
        (PROJECT_ROOT / "outputs", "project://outputs"),
        (backend_output_dir, "local_output://backend_delivery_source"),
        (delivery_dir, "local_output://delivery_package"),
        (mutation_json, f"input://{mutation_json.name}"),
        (PROJECT_ROOT, "project://wgs_phase1"),
    ]
    replacements: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for source, target in source_roots:
        variants = {str(source), str(source).replace("\\", "/")}
        for anchor in (PROJECT_ROOT, PROJECT_ROOT.parent):
            if source == PROJECT_ROOT and anchor == PROJECT_ROOT.parent:
                continue
            try:
                relative = source.relative_to(anchor)
            except ValueError:
                continue
            relative_text = str(relative)
            if not relative_text or relative_text in {".", "./"}:
                continue
            variants.add(relative_text)
            variants.add(relative_text.replace("\\", "/"))
        for variant in variants:
            if not variant:
                continue
            pair = (variant, target)
            if pair not in seen:
                replacements.append(pair)
                seen.add(pair)
    replacements.sort(key=lambda item: len(item[0]), reverse=True)
    return replacements


def sanitize_text(text: str, replacements: list[tuple[str, str]]) -> str:
    cleaned = text
    for source, target in replacements:
        cleaned = cleaned.replace(source, target)
    cleaned = cleaned.replace("project://project://", "project://")
    cleaned = cleaned.replace("kb://kb://", "kb://")
    cleaned = cleaned.replace("evidence://evidence://", "evidence://")
    cleaned = cleaned.replace("local_output://local_output://", "local_output://")
    return cleaned


def sanitize_value(value: Any, replacements: list[tuple[str, str]]) -> Any:
    if isinstance(value, dict):
        return {key: sanitize_value(item, replacements) for key, item in value.items()}
    if isinstance(value, list):
        return [sanitize_value(item, replacements) for item in value]
    if isinstance(value, str):
        return sanitize_text(value, replacements)
    return value


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def sanitize_json_file(source: Path, destination: Path, replacements: list[tuple[str, str]]) -> None:
    payload = load_json(source)
    payload = sanitize_value(payload, replacements)
    write_json(destination, payload)


def sanitize_text_file(source: Path, destination: Path, replacements: list[tuple[str, str]]) -> None:
    content = source.read_text(encoding="utf-8")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(sanitize_text(content, replacements), encoding="utf-8")


def sanitize_csv_file(source: Path, destination: Path, replacements: list[tuple[str, str]]) -> int:
    destination.parent.mkdir(parents=True, exist_ok=True)
    row_count = 0
    with source.open("r", encoding="utf-8-sig", newline="") as input_handle, destination.open(
        "w", encoding="utf-8", newline=""
    ) as output_handle:
        reader = csv.reader(input_handle)
        writer = csv.writer(output_handle)
        for row in reader:
            writer.writerow([sanitize_text(cell, replacements) for cell in row])
            if any(cell.strip() for cell in row):
                row_count += 1
    return row_count


def sanitize_template_dir(source_dir: Path, destination_dir: Path, replacements: list[tuple[str, str]]) -> list[str]:
    destination_dir.mkdir(parents=True, exist_ok=True)
    uploaded_files: list[str] = []
    for source in sorted(source_dir.glob("*.json")):
        destination = destination_dir / source.name
        sanitize_json_file(source, destination, replacements)
        uploaded_files.append(source.name)
    return uploaded_files


def build_delivery_package(
    backend_output_dir: Path,
    delivery_dir: Path,
    remote_output_dir: str,
    mutation_json: Path,
    llm_plan: str,
) -> dict[str, Any]:
    reset_run_root(delivery_dir, PROJECT_ROOT)
    delivery_dir.mkdir(parents=True, exist_ok=True)
    replacements = build_replacements(backend_output_dir, delivery_dir, mutation_json)

    for name in DEFAULT_JSON_FILES:
        sanitize_json_file(backend_output_dir / name, delivery_dir / name, replacements)
    for name in DEFAULT_TEXT_FILES:
        sanitize_text_file(backend_output_dir / name, delivery_dir / name, replacements)
    csv_rows = 0
    for name in DEFAULT_CSV_FILES:
        csv_rows += sanitize_csv_file(backend_output_dir / name, delivery_dir / name, replacements)

    template_files = sanitize_template_dir(
        backend_output_dir / "filled_templates",
        delivery_dir / "filled_templates",
        replacements,
    )

    run_report = load_json(delivery_dir / "run_report.json")
    token_usage = load_json(delivery_dir / "token_usage.json")
    summary = run_report.get("summary", {}) if isinstance(run_report, dict) else {}
    manifest = {
        "case_id": run_report.get("case_id", "10010") if isinstance(run_report, dict) else "10010",
        "delivery_rule": (
            "Run local phase1 backend -> sanitize local KB/evidence paths -> upload only delivery artifacts "
            "to the remote case directory."
        ),
        "knowledge_base_policy": {
            "knowledge_base_uploaded": False,
            "evidence_packets_uploaded": False,
            "knowledge_base_paths_sanitized": True,
            "local_kb_resolution": "The knowledge base stays local. Remote JSON files keep logical KB identifiers only.",
        },
        "local_backend_output_dir": str(backend_output_dir),
        "local_delivery_dir": str(delivery_dir),
        "remote_output_dir": remote_output_dir,
        "input_file": f"input://{mutation_json.name}",
        "llm_plan": llm_plan,
        "summary": {
            "template_count": summary.get("template_count"),
            "filled_template_count": summary.get("filled_template_count"),
            "template_item_count": summary.get("template_item_count"),
            "variants_read": summary.get("total_variants_read"),
            "unmatched_variants": summary.get("unmatched_variants"),
            "evidence_trace_rows": summary.get("evidence_trace_rows", csv_rows),
            "total_tokens": ((token_usage.get("usage") or {}) if isinstance(token_usage, dict) else {}).get("total_tokens"),
            "elapsed_seconds": run_report.get("elapsed_seconds") if isinstance(run_report, dict) else None,
        },
        "deliverables": {
            "json_files": list(DEFAULT_JSON_FILES),
            "text_files": list(DEFAULT_TEXT_FILES),
            "csv_files": list(DEFAULT_CSV_FILES),
            "template_json_dir": "filled_templates",
            "template_json_files": template_files,
        },
    }
    write_json(delivery_dir / "delivery_manifest.json", manifest)
    return manifest


def ensure_remote_dir(sftp: paramiko.SFTPClient, remote_dir: str) -> None:
    parts = [part for part in remote_dir.split("/") if part]
    current = "/"
    for part in parts:
        current = posixpath.join(current, part)
        try:
            sftp.stat(current)
        except FileNotFoundError:
            sftp.mkdir(current)


def remove_remote_tree(sftp: paramiko.SFTPClient, remote_dir: str) -> None:
    try:
        entries = sftp.listdir_attr(remote_dir)
    except FileNotFoundError:
        return
    for entry in entries:
        remote_path = posixpath.join(remote_dir, entry.filename)
        mode = entry.st_mode or 0
        if stat.S_ISDIR(mode):
            remove_remote_tree(sftp, remote_path)
        else:
            sftp.remove(remote_path)
    sftp.rmdir(remote_dir)


def upload_directory(sftp: paramiko.SFTPClient, local_dir: Path, remote_dir: str) -> list[str]:
    uploaded: list[str] = []
    ensure_remote_dir(sftp, remote_dir)
    for item in sorted(local_dir.iterdir(), key=lambda path: path.name):
        remote_path = posixpath.join(remote_dir, item.name)
        if item.is_dir():
            uploaded.extend(upload_directory(sftp, item, remote_path))
        else:
            sftp.put(str(item), remote_path)
            uploaded.append(remote_path)
    return uploaded


def list_remote_dir(sftp: paramiko.SFTPClient, remote_dir: str) -> list[str]:
    try:
        return sorted(sftp.listdir(remote_dir))
    except FileNotFoundError:
        return []


def upload_delivery(
    args: argparse.Namespace,
    delivery_dir: Path,
    remote_output_dir: str,
) -> dict[str, Any]:
    transport = paramiko.Transport((args.ssh_host, args.ssh_port))
    try:
        transport.connect(username=args.ssh_user, password=args.ssh_password)
        sftp = paramiko.SFTPClient.from_transport(transport)
        if sftp is None:
            raise RuntimeError("Failed to create SFTP client.")
        before_files = list_remote_dir(sftp, remote_output_dir)
        if args.clear_remote:
            remove_remote_tree(sftp, remote_output_dir)
        ensure_remote_dir(sftp, remote_output_dir)
        uploaded_files = upload_directory(sftp, delivery_dir, remote_output_dir)
        after_files = list_remote_dir(sftp, remote_output_dir)
    finally:
        transport.close()

    return {
        "remote_output_dir": remote_output_dir,
        "files_before_upload": before_files,
        "uploaded_file_count": len(uploaded_files),
        "uploaded_files": uploaded_files,
        "files_after_upload": after_files,
    }


def main() -> int:
    args = build_parser().parse_args()
    backend_output_dir = resolve_backend_output_dir(args)
    delivery_dir = resolve_delivery_dir(args, backend_output_dir)
    remote_output_dir = resolve_remote_output_dir(args)
    mutation_json = Path(args.mutation_json).resolve()

    if not args.skip_run:
        if not args.no_clean and backend_output_dir.exists():
            reset_run_root(backend_output_dir, PROJECT_ROOT)
        backend_output_dir.mkdir(parents=True, exist_ok=True)
        cmd = build_backend_command(args, backend_output_dir)
        run_command(cmd, PROJECT_ROOT)

    required = [
        backend_output_dir / "filled_templates.json",
        backend_output_dir / "filled_templates",
        backend_output_dir / "run_report.json",
        backend_output_dir / "token_usage.json",
        backend_output_dir / "evidence_trace.csv",
        backend_output_dir / "pipeline_log.txt",
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Backend output is incomplete. Missing: {missing}")

    manifest = build_delivery_package(
        backend_output_dir=backend_output_dir,
        delivery_dir=delivery_dir,
        remote_output_dir=remote_output_dir,
        mutation_json=mutation_json,
        llm_plan=args.llm_plan,
    )

    remote_upload_report: dict[str, Any] = {
        "remote_output_dir": remote_output_dir,
        "status": "skipped",
    }
    if not args.skip_upload:
        remote_upload_report = upload_delivery(args, delivery_dir, remote_output_dir)
        remote_upload_report["status"] = "uploaded"

    write_json(
        delivery_dir / "remote_upload_report.json",
        {
            "case_id": args.case_id,
            "remote": remote_upload_report,
            "delivery_manifest": manifest,
        },
    )

    print("Server bridge delivery completed", flush=True)
    print(f"- case_id: {args.case_id}", flush=True)
    print(f"- mutation_json: {mutation_json}", flush=True)
    print(f"- backend_output_dir: {backend_output_dir}", flush=True)
    print(f"- delivery_dir: {delivery_dir}", flush=True)
    print(f"- remote_output_dir: {remote_output_dir}", flush=True)
    print(f"- template_json_count: {len(manifest['deliverables']['template_json_files'])}", flush=True)
    print(f"- uploaded: {remote_upload_report.get('status')}", flush=True)
    print(f"- uploaded_file_count: {remote_upload_report.get('uploaded_file_count', 0)}", flush=True)
    print(f"- remote_upload_report: {delivery_dir / 'remote_upload_report.json'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
