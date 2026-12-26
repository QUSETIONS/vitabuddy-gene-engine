"""Ephemeral loopback relay for fixed public IGSR files, never private data.

No upload methods, arbitrary upstream URLs, disk cache or unbounded VCF reads.
Use an SSH loopback reverse forward; stop the process at the end of the run.
"""
import argparse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import re
import urllib.request
from urllib.parse import urlsplit

from fetch_public_pgs_panel_v1 import RELEASES

CAP = 2 * 1024 * 1024

# Source-coordinate probes only. This GRCh37 release is NOT admitted by the
# GRCh38 model fetcher or reference builder; it only establishes original
# allele identity in the two reviewed lung indels.
RELAY_RELEASES = {**RELEASES, "phase3_GRCh37_probe": {
    "base": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/",
    "filename": "ALL.chr{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
    "document": "README_phase3_callset_20150220", "chromosomes": (6, 9),
}, "highcoverage_2020_probe": {
    "base": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/",
    "filename": "CCDG_14151_B01_GRM_WGS_2020-08-05_chr{chrom}.filtered.shapeit2-duohmm-phased.vcf.gz",
    "document": "README_SNV_INDEL_phasing_111822.pdf", "chromosomes": (9, 14, 19),
}}


def allowed_path(path, release="2022"):
    config = RELAY_RELEASES[release]
    parts = urlsplit(path)
    if parts.query or parts.fragment or parts.netloc or parts.scheme or "%" in parts.path:
        raise ValueError("invalid_public_path")
    name = parts.path.removeprefix("/")
    if "/" in name or ".." in name:
        raise ValueError("invalid_public_path")
    if name == "" or name == config["document"] or re.fullmatch(r"[A-Za-z0-9_.-]*(?:md5|MD5|manifest|MANIFEST)[A-Za-z0-9_.-]*", name):
        return name
    if name in {config["filename"].format(chrom=chrom)+suffix for chrom in config.get("chromosomes", range(1, 23)) for suffix in ("", ".tbi")}:
        return name
    raise ValueError("public_path_not_allowed")


def bounded_range(value):
    if value is None:
        return 0, CAP-1
    match = re.fullmatch(r"bytes=(\d+)-(\d*)", value)
    if not match:
        raise ValueError("unsupported_range")
    start = int(match[1])
    end = min(int(match[2]), start+CAP-1) if match[2] else start+CAP-1
    if end < start:
        raise ValueError("invalid_range")
    return start, end


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def do_GET(self):
        try:
            name = allowed_path(self.path, self.server.release)
            is_vcf = name.endswith(".vcf.gz")
            start, end = bounded_range(self.headers.get("Range"))
            headers = {"Range": f"bytes={start}-{end}"} if is_vcf else {}
            data = None
            for attempt in range(3):
                try:
                    with urllib.request.urlopen(urllib.request.Request(RELAY_RELEASES[self.server.release]["base"]+name, headers=headers), timeout=30) as response:
                        content_range = response.headers.get("Content-Range")
                        if is_vcf and (response.status != 206 or not content_range or not content_range.startswith(f"bytes {start}-")):
                            raise ValueError("upstream_range_not_honored")
                        data = response.read(CAP+1)
                        if len(data) > CAP:
                            raise ValueError("public_response_exceeds_cap")
                        code = response.status
                        break
                except Exception:
                    if attempt == 2:
                        raise
            initial_vcf = is_vcf and self.headers.get("Range") is None
            self.send_response(200 if initial_vcf else code)
            # HTSlib learns the seekable file size from the initial response.
            # Supply the real upstream total, not the bounded transport block.
            # Only a bounded prefix is sent; seek clients then reopen with Range.
            length = content_range.rsplit("/", 1)[1] if initial_vcf else str(len(data))
            self.send_header("Content-Length", length)
            self.send_header("Accept-Ranges", "bytes")
            if content_range and not initial_vcf:
                self.send_header("Content-Range", content_range)
            self.end_headers()
            self.wfile.write(data)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as error:
            self.send_error(502, type(error).__name__)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=0)
    parser.add_argument("--release", choices=sorted(RELAY_RELEASES), default="2022")
    args = parser.parse_args()
    server = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    server.release = args.release
    print(json.dumps({"public_loopback_port": server.server_port}), flush=True)
    try:
        server.serve_forever()
    finally:
        server.server_close()
