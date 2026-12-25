"""A stand-in of the address the web app is published at, for the tests of both packages.

It serves a build as app.cellucid.com does: text compressed for a client that
takes gzip, each file under a tag that names its version, connections kept.
The build is a folder of files with one record beside them, ``site.json``::

    {"build_id": "build-1", "pages": ["assets/auth/google.html"], "offline": ["assets/app.js"],
     "viewer_protocol": 1000, "wrong": [], "missing": [], "gzip": true, "requests_a_connection": 0,
     "still": 3, "back": true, "cut": {"assets/app.js": 100}, "moved": null}

``pages`` are served without the isolation headers, ``offline`` is what the app
needs with no network (absent: a build that says nothing of it),
``viewer_protocol`` is the number the page speaks (no package here speaks one as
high as the default; null: the build's list says none), a ``wrong`` file is sent with other bytes than the
build's list declares, a ``missing`` one is answered 404, a connection is
closed after ``requests_a_connection`` answers (0: never), the whole line stands
``still`` once in the middle of an answer, after so many requests: for good, or
with ``back`` until a file is asked for a second time (the client gave it up,
however long that took), with FOLDER/.still there meanwhile, a file in ``cut``
always ends after so many bytes, and with ``moved`` every one leads there (301). The list of the
build's files and the list of the offline ones are made from the folder at
each request, so a test publishes a new build by writing the files.

cellucid-python's tests run it in their own process (:func:`web_site`);
cellucid-r's as a program (``python web_site.py FOLDER PORT_FILE``, the port
written to PORT_FILE, until FOLDER/.stop exists or FOLDER is gone), with what was asked in
FOLDER/.asked. cellucid-r holds a copy (``tests/testthat/python/web_site.py``).
"""

import contextlib
import gzip
import hashlib
import json
import os
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from socketserver import TCPServer

LIST = "cellucid-web-assets.json"
OFFLINE = "assets/offline-files.json"
TYPES = {
    ".css": "text/css; charset=utf-8",
    ".html": "text/html; charset=utf-8",
    ".js": "text/javascript; charset=utf-8",
    ".json": "application/json; charset=utf-8",
    ".map": "application/json; charset=utf-8",
    ".png": "image/png",
    ".wasm": "application/wasm",
}


class WebSite:
    """The build in ``folder``, and what was asked of it: ``asked``, each path in
    turn with the status it was answered, and the number of ``connections``."""

    def __init__(self, folder):
        self.folder = Path(folder)
        self.asked = []
        self.connections = 0
        self.url = ""
        #: Whether the line stands still; None before it ever did. Each request has a thread of its own.
        self.still = None
        self.one_at_a_time = threading.Lock()

    def publish(self, files, **record):
        """Write ``files`` (text or bytes by path) as the build; ``record`` is ``site.json``'s."""
        for path, content in files.items():
            place = self.folder / path
            place.parent.mkdir(parents=True, exist_ok=True)
            place.write_bytes(content if isinstance(content, bytes) else content.encode())
        for place in self.folder.rglob("*"):
            path = place.relative_to(self.folder).as_posix()
            if place.is_file() and path not in files and not path.startswith(".") and path != "site.json":
                place.unlink()
        (self.folder / "site.json").write_text(json.dumps(record), encoding="utf-8")

    def record(self):
        return json.loads((self.folder / "site.json").read_text(encoding="utf-8"))

    def wait_while_still(self, record, amid=False):
        """Nothing goes over any connection while the line stands still, which it begins to amid an answer."""
        with self.one_at_a_time:
            if "still" not in record:
                self.stand(None)
            elif amid and self.still is None and len(self.asked) > record["still"]:
                self.stand(True)
        while self.still:
            with self.one_at_a_time:
                paths = [path for path, _ in self.asked]
                if self.still and record.get("back") and len(set(paths)) < len(paths):
                    self.stand(False)
            time.sleep(0.02)

    def stand(self, still):
        """Let the line stand still, come back (False), or be as one that never stood (None)."""
        if still:
            (self.folder / ".still").touch()
        elif self.still:
            (self.folder / ".still").unlink()
        self.still = still

    def files(self):
        """The build's files, the two lists it makes itself among them."""
        found = {
            place.relative_to(self.folder).as_posix(): place.read_bytes()
            for place in self.folder.rglob("*")
            if place.is_file() and not place.relative_to(self.folder).as_posix().startswith(".")
        }
        record = json.loads(found.pop("site.json"))
        if "offline" in record:
            found[OFFLINE] = json.dumps([f"{path}?v={sha256(found[path])[:12]}" for path in record["offline"]]).encode()
        found[LIST] = json.dumps(self.inventory(found, record)).encode()
        return found, record

    @staticmethod
    def inventory(files, record):
        protocol = record.get("viewer_protocol", 1000)
        return {
            "version": 1,
            "build_id": record.get("build_id", "build-1"),
            **({} if protocol is None else {"viewer_protocol": protocol}),
            "pages_without_isolation_headers": sorted(record.get("pages", [])),
            "assets": [
                {"path": path, "sha256": sha256(files[path]), "bytes": len(files[path]), "content_type": TYPES[Path(path).suffix]}
                for path in sorted(files)
            ],
        }


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def _handler(site):
    class Handler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"
        disable_nagle_algorithm = True
        answered = 0

        def setup(self):
            super().setup()
            site.connections += 1

        def do_GET(self):
            path = self.path.lstrip("/").partition("?")[0]
            files, record = site.files()
            status, body, headers = 404, b"", {}
            if path in files and path not in record.get("missing", []):
                body = files[path]
                tag = f'W/"{sha256(body)[:16]}"'
                headers = {"Content-Type": TYPES[Path(path).suffix], "ETag": tag, "Vary": "Accept-Encoding"}
                if path in record.get("wrong", []):
                    body += b" "
                status = 200
                if self.headers.get("If-None-Match") == tag:
                    status, body = 304, b""
                elif record.get("gzip", True) and not path.endswith(".png") and "gzip" in self.headers.get("Accept-Encoding", ""):
                    body = gzip.compress(body, mtime=0)
                    headers["Content-Encoding"] = "gzip"
            if record.get("moved"):
                status, body, headers = 301, b"", {"Location": f"{record['moved']}/{path}"}
            # In turn: of two threads that append to one file at the same moment, Windows may keep one line.
            with site.one_at_a_time:
                site.asked.append((path, status))
                with contextlib.suppress(OSError), open(site.folder / ".asked", "a", encoding="utf-8") as log:
                    log.write(f"{path} {status}\n")
            self.answered += 1
            limit = record.get("requests_a_connection", 0)
            site.wait_while_still(record)
            self.send_response(status)
            for name, value in headers.items():
                self.send_header(name, value)
            if status != 304:
                self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            cut = record.get("cut", {}).get(path)
            sent = body[:cut]
            # A client that stopped a download is gone.
            with contextlib.suppress(ConnectionError):
                self.wfile.write(sent[: len(sent) // 2])
                site.wait_while_still(record, amid=True)
                self.wfile.write(sent[len(sent) // 2 :])
            # Closed without a word, as a host closes a connection it kept long enough.
            self.close_connection = cut is not None or 0 < limit <= self.answered

        def log_message(self, *args):
            pass

    return Handler


class LocalServer(ThreadingHTTPServer):
    """A server of this computer alone, for a test."""

    def server_bind(self):
        """Take the address and no more. The standard library's server also asks for the name of it, and a Mac that
        nobody tells it waits half a minute."""
        TCPServer.server_bind(self)
        self.server_name, self.server_port = self.server_address[:2]

    def handle_error(self, request, client_address):
        """A client that gave a connection up is no fault of the server."""
        if not isinstance(sys.exc_info()[1], ConnectionError):
            super().handle_error(request, client_address)


@contextlib.contextmanager
def web_site(folder):
    """The build in ``folder``, served on this computer until the block ends."""
    site = WebSite(folder)
    site.folder.mkdir(parents=True, exist_ok=True)
    server = LocalServer(("127.0.0.1", 0), _handler(site))
    site.url = f"http://127.0.0.1:{server.server_address[1]}"
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield site
    finally:
        server.shutdown()
        server.server_close()
        thread.join()


if __name__ == "__main__":
    with web_site(sys.argv[1]) as published:
        Path(sys.argv[2] + ".tmp").write_text(published.url.rpartition(":")[2], encoding="utf-8")
        os.replace(sys.argv[2] + ".tmp", sys.argv[2])
        while published.folder.exists() and not (published.folder / ".stop").exists():
            time.sleep(0.05)
