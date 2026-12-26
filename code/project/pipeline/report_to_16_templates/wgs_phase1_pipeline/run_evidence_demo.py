from __future__ import annotations

import argparse
import http.server
import os
import socketserver
import webbrowser
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Serve the trait evidence demo locally.")
    parser.add_argument(
        "--demo-dir",
        default=str(PROJECT_ROOT / "outputs" / "demo"),
        help="Directory that contains trait_evidence_demo.html",
    )
    parser.add_argument("--host", default="127.0.0.1", help="Host to bind.")
    parser.add_argument("--port", type=int, default=8765, help="Port to bind.")
    parser.add_argument("--open-browser", action="store_true", help="Open the browser after the server starts.")
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    demo_dir = Path(args.demo_dir).resolve()
    if not demo_dir.exists():
        raise FileNotFoundError(f"Demo directory not found: {demo_dir}")

    os.chdir(demo_dir)
    handler = http.server.SimpleHTTPRequestHandler
    with socketserver.TCPServer((args.host, args.port), handler) as httpd:
      url = f"http://{args.host}:{args.port}/trait_evidence_demo.html"
      print(f"Serving {demo_dir}")
      print(f"Open {url}")
      if args.open_browser:
          webbrowser.open(url)
      httpd.serve_forever()


if __name__ == "__main__":
    main()
