#!/usr/bin/env python3
"""Download Foxtail Kaggle v4 kernel outputs once the run finishes.

Polls the kernel session status (RUNNING -> COMPLETE/FAILED), then downloads
/api/v1/kernels/output/arafatvai/foxtail-te-lncrna-full-batch (a zip) into
runs/v4/, unzips it, and writes DOWNLOAD_STATUS.md with the file list.

Run by cron foxtail-kaggle-v4-download at ~10:05 Dhaka 7 Dec 2026.
"""
import json, os, subprocess, sys, time, urllib.request, urllib.error, zipfile

from dynamic_credentials import add_surrogate_to_request

BASE = "https://www.kaggle.com/api/v1"
OUTDIR = os.path.expanduser("~/workspace/goals/finish-phd-applications-and-document-on-time/hidden_files/foxtail-te-lncrna/runs/v4")
SVC = os.path.expanduser("~/workspace/custom-connectors/custom.kaggle/bin/kaggle_svc.py")

def session_status():
    out = subprocess.run([sys.executable, SVC, "kernel-session-status",
                          "arafatvai", "foxtail-te-lncrna-full-batch"],
                         capture_output=True, text=True, timeout=120)
    try:
        return json.loads(out.stdout).get("status", "UNKNOWN")
    except Exception:
        return "UNKNOWN:" + out.stdout[:200] + out.stderr[:200]

def download_output():
    url = f"{BASE}/kernels/output/arafatvai/foxtail-te-lncrna-full-batch"
    req = urllib.request.Request(url, method="GET")
    add_surrogate_to_request(req, "custom.kaggle", allowed_hosts=["www.kaggle.com"])
    opener = urllib.request.build_opener()
    with opener.open(req, timeout=600) as resp:
        data = resp.read()
    path = os.path.join(OUTDIR, "kernel_output.zip")
    with open(path, "wb") as f:
        f.write(data)
    return path, len(data)

def main():
    os.makedirs(OUTDIR, exist_ok=True)
    lines = []
    status = session_status()
    lines.append(f"first check: {status} at {time.strftime('%H:%M %Z')}")
    waited = 0
    while status == "RUNNING" and waited < 3600:
        time.sleep(120)
        waited += 120
        status = session_status()
        lines.append(f"after {waited//60} min: {status}")
    lines.append(f"final status: {status}")
    if status == "RUNNING":
        lines.append("STILL RUNNING after 60 min of polling — download not attempted; run again later.")
    else:
        try:
            path, nbytes = download_output()
            lines.append(f"downloaded {nbytes} bytes -> {path}")
            with zipfile.ZipFile(path) as z:
                names = z.namelist()
                z.extractall(OUTDIR)
            lines.append(f"unzipped {len(names)} files")
            total = 0
            for root, _, files in os.walk(OUTDIR):
                for fn in sorted(files):
                    if fn == "kernel_output.zip":
                        continue
                    fp = os.path.join(root, fn)
                    sz = os.path.getsize(fp)
                    total += sz
                    lines.append(f"  {os.path.relpath(fp, OUTDIR)} ({sz} bytes)")
            lines.append(f"total extracted (excl. zip): {total} bytes")
            # progress.csv sample count if present
            prog = os.path.join(OUTDIR, "progress.csv")
            if os.path.exists(prog):
                with open(prog) as f:
                    rows = [r for r in f.read().strip().splitlines()]
                lines.append(f"progress.csv: {len(rows)-1} samples done (of 24)")
        except urllib.error.HTTPError as e:
            lines.append(f"DOWNLOAD FAILED: HTTP {e.code} — {e.read()[:300]!r}")
            lines.append("Fallback: download from the kernel Output tab in the browser.")
        except Exception as e:
            lines.append(f"DOWNLOAD FAILED: {type(e).__name__}: {e}")
    with open(os.path.join(OUTDIR, "DOWNLOAD_STATUS.md"), "w") as f:
        f.write("# Foxtail Kaggle v4 output download\n\n" + "\n".join(lines) + "\n")
    print("\n".join(lines))

if __name__ == "__main__":
    main()
