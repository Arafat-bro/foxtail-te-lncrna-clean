#!/usr/bin/env python3
"""Upload the recovered Foxtail v4 outputs as a private Kaggle dataset.

Source: runs/v4/ (45 files, ~482 MB, excluding signed_urls tsvs).
Target: arafatvai/foxtail-v4-gtfs, private, CC0-1.0.
Uses the blob pipeline (kaggle_svc.blob_upload) + dataset_create.
State (blob tokens) is saved incrementally to v4_dataset_upload_state.json
so a crash resumes without re-uploading finished files.
Per-file retry: 3 attempts; a 429 stops the whole run immediately.
"""
import json, os, sys, time

sys.path.insert(0, "/home/hatch/workspace/custom-connectors/custom.kaggle/bin")
from kaggle_svc import blob_upload, dataset_create, dataset_status, dataset_files

BASE = "/home/hatch/workspace/goals/finish-phd-applications-and-document-on-time/hidden_files/foxtail-te-lncrna/runs/v4"
STATE = os.path.join(BASE, "v4_dataset_upload_state.json")
OWNER = "arafatvai"
SLUG = "foxtail-v4-gtfs"
TITLE = "Foxtail v4 recovered outputs"
EXCLUDE = {"signed_urls_part1.tsv", "signed_urls_part2.tsv"}

def inventory():
    out = []
    for root, _dirs, names in os.walk(BASE):
        for n in sorted(names):
            if n in EXCLUDE:
                continue
            p = os.path.join(root, n)
            rel = os.path.relpath(p, BASE)
            out.append((rel, p, os.path.getsize(p)))
    return sorted(out)

def load_state():
    if os.path.exists(STATE):
        with open(STATE) as f:
            return json.load(f)
    return {"tokens": {}, "dataset": None}

def save_state(s):
    tmp = STATE + ".tmp"
    with open(tmp, "w") as f:
        json.dump(s, f, indent=2)
    os.replace(tmp, STATE)

def main():
    files = inventory()
    print(f"inventory: {len(files)} files, {sum(s for _, _, s in files)} bytes", flush=True)
    state = load_state()
    tokens = state.get("tokens", {})

    for rel, path, size in files:
        if rel in tokens:
            print(f"skip (have token): {rel}", flush=True)
            continue
        ok = False
        for attempt in (1, 2, 3):
            try:
                print(f"upload {rel} ({size} B) attempt {attempt} ...", flush=True)
                tok = blob_upload(path, blob_type=1)
                tokens[rel] = tok
                save_state({"tokens": tokens, "dataset": state.get("dataset")})
                print(f"  ok: {rel}", flush=True)
                ok = True
                break
            except Exception as e:
                msg = str(e)
                print(f"  FAILED attempt {attempt}: {msg[:300]}", flush=True)
                if "429" in msg or "rate" in msg.lower():
                    print("RATE LIMIT — stopping whole run", flush=True)
                    save_state({"tokens": tokens, "dataset": state.get("dataset")})
                    raise SystemExit("stopped: rate limit (429)")
                time.sleep(5 * attempt)
        if not ok:
            print(f"GIVING UP on {rel} after 3 attempts", flush=True)
            raise SystemExit(f"failed: {rel}")

    if not state.get("dataset"):
        ordered = [tokens[rel] for rel, _, _ in files]
        print(f"creating dataset {OWNER}/{SLUG} from {len(ordered)} tokens ...", flush=True)
        resp = dataset_create(
            OWNER, SLUG, TITLE, ordered, license_name="CC0-1.0", is_private=True,
            description="Recovered outputs of the Foxtail TE-lncRNA Kaggle full batch v4 (7 Dec 2026): 9 StringTie GTFs, 10 flagstats, 20 fastp reports, progress.csv, run table, hexamer file, download logs. No BAMs (not saved by v4). For the final merge session once chunks 1-3 finish.",
        )
        print(json.dumps(resp, indent=2), flush=True)
        state["dataset"] = resp
        save_state(state)

    print("waiting for READY ...", flush=True)
    for i in range(30):
        st = dataset_status(OWNER, SLUG)
        print(f"  status poll {i+1}: {json.dumps(st)}", flush=True)
        if st.get("status") == "READY":
            break
        time.sleep(20)
    else:
        print("dataset not READY after 10 min of polling", flush=True)

    fl = dataset_files(OWNER, SLUG)
    print("dataset files response:", json.dumps(fl)[:2000], flush=True)
    print("DONE", flush=True)

if __name__ == "__main__":
    main()
