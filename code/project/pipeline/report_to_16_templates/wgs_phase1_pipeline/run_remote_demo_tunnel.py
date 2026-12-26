from __future__ import annotations

import argparse
import select
import socket
import socketserver
from typing import cast, override

import paramiko


DEFAULT_HOST = "px-cloud2.matpool.com"
DEFAULT_PORT = 29844
DEFAULT_USER = "root"
DEFAULT_PASSWORD = ""
DEFAULT_REMOTE_HOST = "127.0.0.1"
DEFAULT_REMOTE_PORT = 8878
DEFAULT_LOCAL_HOST = "127.0.0.1"
DEFAULT_LOCAL_PORT = 8890


class TunnelArgs(argparse.Namespace):
    ssh_host: str = DEFAULT_HOST
    ssh_port: int = DEFAULT_PORT
    ssh_user: str = DEFAULT_USER
    ssh_password: str = DEFAULT_PASSWORD
    remote_host: str = DEFAULT_REMOTE_HOST
    remote_port: int = DEFAULT_REMOTE_PORT
    local_host: str = DEFAULT_LOCAL_HOST
    local_port: int = DEFAULT_LOCAL_PORT


class TunnelHandler(socketserver.BaseRequestHandler):
    ssh_host: str = DEFAULT_HOST
    ssh_port: int = DEFAULT_PORT
    ssh_user: str = DEFAULT_USER
    ssh_password: str = DEFAULT_PASSWORD
    remote_host: str = DEFAULT_REMOTE_HOST
    remote_port: int = DEFAULT_REMOTE_PORT

    @override
    def handle(self) -> None:
        request = cast(socket.socket, self.request)
        source_addr = cast(tuple[str, int], request.getpeername())
        client = paramiko.SSHClient()
        client.set_missing_host_key_policy(paramiko.AutoAddPolicy())
        client.connect(
            hostname=self.ssh_host,
            port=self.ssh_port,
            username=self.ssh_user,
            password=self.ssh_password,
            timeout=20,
        )
        transport = client.get_transport()
        if transport is None:
            client.close()
            return
        transport.set_keepalive(30)
        channel = transport.open_channel(
            "direct-tcpip",
            (self.remote_host, self.remote_port),
            source_addr,
        )

        try:
            while True:
                readable, _, _ = select.select([request, channel], [], [])
                if request in readable:
                    data = request.recv(65536)
                    if not data:
                        break
                    channel.sendall(data)
                if channel in readable:
                    data = channel.recv(65536)
                    if not data:
                        break
                    request.sendall(data)
        finally:
            channel.close()
            request.close()
            client.close()


class ThreadedTCPServer(socketserver.ThreadingTCPServer):
    daemon_threads: bool = True
    allow_reuse_address: bool = True


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Expose the remote WGS demo running on the server to a local browser."
    )
    _ = parser.add_argument("--ssh-host", default=DEFAULT_HOST)
    _ = parser.add_argument("--ssh-port", type=int, default=DEFAULT_PORT)
    _ = parser.add_argument("--ssh-user", default=DEFAULT_USER)
    _ = parser.add_argument("--ssh-password", default=DEFAULT_PASSWORD)
    _ = parser.add_argument("--remote-host", default=DEFAULT_REMOTE_HOST)
    _ = parser.add_argument("--remote-port", type=int, default=DEFAULT_REMOTE_PORT)
    _ = parser.add_argument("--local-host", default=DEFAULT_LOCAL_HOST)
    _ = parser.add_argument("--local-port", type=int, default=DEFAULT_LOCAL_PORT)
    args = parser.parse_args(namespace=TunnelArgs())

    handler = type(
        "BoundTunnelHandler",
        (TunnelHandler,),
        {
            "ssh_host": args.ssh_host,
            "ssh_port": args.ssh_port,
            "ssh_user": args.ssh_user,
            "ssh_password": args.ssh_password,
            "remote_host": args.remote_host,
            "remote_port": args.remote_port,
        },
    )

    with ThreadedTCPServer((args.local_host, args.local_port), handler) as server:
        url = f"http://{args.local_host}:{args.local_port}/index.html"
        print(f"Remote demo tunnel ready at {url}", flush=True)
        forwarding_desc = (
            f"Forwarding -> {args.remote_host}:{args.remote_port} "
            f"via {args.ssh_user}@{args.ssh_host}:{args.ssh_port}"
        )
        print(forwarding_desc, flush=True)
        try:
            server.serve_forever()
        finally:
            server.server_close()


if __name__ == "__main__":
    main()
