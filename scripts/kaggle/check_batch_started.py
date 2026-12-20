#!/usr/bin/env python3
"""Wait for the Foxtail v4 Kaggle batch loop to start, then verify from the live log.

Usage: check_batch_started.py [wait_minutes] [fetch_seconds]
- Sleeps wait_minutes, then fetches the live log stream for fetch_seconds,
  parses it for the batch-loop markers, and prints a verdict.
- Writes the raw log to the runs/v4 folder (persistent) as v4_log_check.txt.
- Exit 0 if the batch loop started (first sample line seen), 1 otherwise.
"""
import json, re, subprocess, sys, time

ROOT = "/home/hatch/workspace/goals/finish-phd-applications-and-document-on-time/hidden_files/foxtail-te-lncrna"
OUT = f"{ROOT}/runs/v4/v4_log_check.txt"
FETCH = f"{ROOT}/scripts/kaggle/fetch_live_log.py"

wait_min = int(sys.argv[1]) if len(sys.argv) > 1 else 25
fetch_sec = int(sys.argv[2]) if len(sys.argv) > 2 else 300

print(f"Waiting {wait_min} min for the batch loop to start...", flush=True)
time.sleep(wait_min * 60)

print(f"Fetching live log for {fetch_sec}s...", flush=True)
r = subprocess.run(
    ["python3", FETCH, "arafatvai",
     "foxtail-te-lncrna-full-batch", "0", str(fetch_sec), OUT],
    capture_output=True, text=True, timeout=fetch_sec + 120)
print(r.stderr.strip(), flush=True)

raw = open(OUT, errors="replace").read()
lines = []
for m in re.finditer(r'data: (\{.*\})', raw):
    try:
        d = json.loads(m.group(1))
        lines.append((d.get("time", 0), d.get("data", "")))
    except Exception:
        pass
max_t = max((t for t, _ in lines), default=0)
print(f"events: {len(lines)} | max session time: {max_t:.1f}s ({max_t/60:.1f} min)", flush=True)
text = "".join(d for _, d in lines)
markers = {
    "rstats deferred": "foxtail-rstats install deferred",
    "batch sample 1": "=== JG21_CK_12h_rep1",
    "any sample ===": "=== JG21",
    "fastp running": "fastp",
    "hisat2 running": "hisat2",
    "StringTie2": "StringTie2",
    "DONE sample": "DONE JG21",
    "batch finished": "Batch loop finished",
}
found = {}
for k, pat in markers.items():
    n = text.count(pat)
    if n:
        found[k] = n
        print(f"  {n:4d}x  {k} ({pat})", flush=True)
for t, d in lines:
    if "===" in d and ("JG21" in d or "rdm12" in d):
        print(f"  [{t:.0f}s] {d.strip()[:120]}", flush=True)
print("--- last 3 log lines ---", flush=True)
for t, d in lines[-3:]:
    print(f"  [{t:.0f}s] {d.rstrip()[:140]}", flush=True)

if "batch sample 1" in found or "any sample ===" in found:
    print("VERDICT: BATCH LOOP STARTED", flush=True)
    sys.exit(0)
print("VERDICT: batch loop NOT yet seen in the fetched log window", flush=True)
sys.exit(1)
