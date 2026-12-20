#!/usr/bin/env python3
"""Fetch partial live logs from a running Kaggle kernel session stream.

The GetKernelSessionLogsStream endpoint holds the connection open while the
run is live, so a plain read() blocks forever. This reads incrementally with
a short window and dumps whatever log bytes arrive (SSE `data:` lines).
Saved in the workspace (persistent) because /tmp gets wiped.

Usage: fetch_live_log.py <owner> <slug> [wait_seconds] [collect_seconds] [outfile]
Writes raw SSE bytes to outfile (or stdout if omitted) and a summary to stderr.
"""
import json, socket, sys, time, urllib.request, urllib.error
sys.path.insert(0, "/home/hatch/workspace/custom-connectors/custom.kaggle/bin")
from dynamic_credentials import add_surrogate_to_request
import kaggle_svc

BASE = "https://www.kaggle.com/api/v1"

def main():
    owner, slug = sys.argv[1], sys.argv[2]
    wait = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    secs = int(sys.argv[4]) if len(sys.argv) > 4 else 45
    outfile = sys.argv[5] if len(sys.argv) > 5 else None
    body = {"userName": owner, "kernelSlug": slug,
            "waitForLogsUrlSeconds": wait}
    url = f"{BASE}/kernels.KernelsApiService/GetKernelSessionLogsStream"
    data = json.dumps(body).encode("utf-8")
    req = urllib.request.Request(url, data=data, method="POST")
    req.add_header("Content-Type", "application/json")
    add_surrogate_to_request(req, "custom.kaggle", allowed_hosts=["www.kaggle.com"])
    chunks = []
    try:
        resp = kaggle_svc._opener().open(req, timeout=secs + 15)
        print("HTTP", resp.status, resp.headers.get("Content-Type"), file=sys.stderr)
        try:
            resp.fp.raw._sock.settimeout(300)
        except Exception as e:
            print("could not set sock timeout:", e, file=sys.stderr)
        deadline = time.time() + secs
        while time.time() < deadline:
            try:
                b = resp.read(65536)
            except (socket.timeout, TimeoutError):
                break
            except Exception as e:
                partial = getattr(e, "partial", None)
                if partial:
                    chunks.append(partial)
                    print(f"saved partial chunk: {len(partial)} bytes", file=sys.stderr)
                print("read err:", type(e).__name__, e, file=sys.stderr)
                break
            if not b:
                break
            chunks.append(b)
    except Exception as e:
        print("open err:", type(e).__name__, e, file=sys.stderr)
    out = b"".join(chunks)
    if outfile:
        with open(outfile, "wb") as fh:
            fh.write(out)
    else:
        sys.stdout.buffer.write(out)
    print(f"[stream bytes collected: {len(out)}]", file=sys.stderr)

if __name__ == "__main__":
    main()
