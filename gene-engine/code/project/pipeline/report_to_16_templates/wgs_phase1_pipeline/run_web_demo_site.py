from __future__ import annotations

import argparse
import http.server
import os
import socketserver
import webbrowser
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Serve the unified WGS phase-1 demo site.")
    parser.add_argument(
        "--site-dir",
        default=str(PROJECT_ROOT / "outputs" / "web_demo_10010"),
        help="Directory that contains index.html for the unified demo site.",
    )
    parser.add_argument("--host", default="127.0.0.1", help="Host to bind.")
    parser.add_argument("--port", type=int, default=8766, help="Port to bind.")
    parser.add_argument("--open-browser", action="store_true", help="Open the browser after the server starts.")
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    site_dir = Path(args.site_dir).resolve()
    if not site_dir.exists():
        raise FileNotFoundError(f"Site directory not found: {site_dir}")

    os.chdir(site_dir)
    handler = http.server.SimpleHTTPRequestHandler
    with socketserver.TCPServer((args.host, args.port), handler) as httpd:
        url = f"http://{args.host}:{args.port}/index.html"
        print(f"Serving {site_dir}")
        print(f"Open {url}")
        if args.open_browser:
            webbrowser.open(url)
        httpd.serve_forever()


if __name__ == "__main__":
    main()
