#!/usr/bin/env python3
"""Gather Neon gaze, eye states, events and IMU into one zip per subject.

Run on the lab MacStudio, which sees the NAS:

    python3 tools/gatherGazeIMU.py

For each subject folder FLIC_<ID> in the raw root (FLIC_28 or FLIC_0028), and
each activity and numbered recording beneath it, the script finds the Pupil
Cloud "Timeseries Data + Scene Video" export, as the upstream pipeline does
(lightLoggerAnalysis preprocessing_pipeline.py):

    <raw>/FLIC_<ID>/<activity>/Neon/<n>/timeseries_and_video_export/.../gaze.csv

and copies its CSV files and info.json, unchanged, into

    <data>/FLIC_<0000>/FLIC_<0000>_gazeIMU.zip
        manifest.csv     one row per recording and file: status, rows, time span
        manifest.json    script version, sources (size, mtime) and issues
        <activity>/<n>/gaze.csv, 3d_eye_states.csv, imu.csv, blinks.csv,
                       fixations.csv, saccades.csv, events.csv,
                       world_timestamps.csv, info.json

The files are Neon's own CSVs: Neon's clock (Unix ns), no resampling, no
alignment, no video. gaze.csv holds the cyclopean and both monocular gaze
(200 Hz) and fixation ids; imu.csv the gyro, accelerometer, roll/pitch/yaw
and quaternion.

Safety:
  * The raw root is only read.
  * In the data root the script only creates <subject>/<subject>_gazeIMU.zip
    and, for a subject not yet processed, its folder FLIC_<0000> (named as
    the pipeline names it; --no-create skips such subjects instead). It
    never changes another file. The zip is built in a local temporary folder and
    copied once to its final name (the NAS does not allow edits or renames).
  * An existing zip whose sources are unchanged is skipped ("current"). One
    whose sources changed, or that cannot be read, is reported ("stale") and
    left alone unless --force is given, which replaces it.

Uses only the Python standard library (3.8 or later), so the pipeline's
environment or the system python3 both work.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import io
import json
import os
import re
import shutil
import sys
import tempfile
import zipfile

FORMAT_VERSION = 1

DEFAULT_RAW = "/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects"
DEFAULT_DATA = "/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia"

ACTIVITIES = ("chat", "dark", "read", "sitBiopond", "walkBiopond", "walkIndoor", "walkOutdoor")

# Files taken from each export. Required ones are reported as problems when
# missing; optional ones are noted.
FILES = (
    ("gaze.csv", True),
    ("imu.csv", True),
    ("3d_eye_states.csv", True),
    ("blinks.csv", True),
    ("fixations.csv", True),
    ("saccades.csv", True),
    ("info.json", True),
    ("events.csv", False),
    ("world_timestamps.csv", False),
)
SAMPLED = ("gaze.csv", "imu.csv", "3d_eye_states.csv", "world_timestamps.csv")
EXPORT_MARKERS =("gaze.csv", "world_timestamps.csv", "3d_eye_states.csv")

MANIFEST_FIELDS = ("subject", "activity", "recording", "file", "status", "rows",
                   "t_start_ns", "t_end_ns", "span_s", "rate_hz", "bytes", "sha1", "source")


def log(msg: str) -> None:
    print(msg, flush=True)


def subject_number(name: str) -> int | None:
    m = re.fullmatch(r"FLIC_(\d+)", name)
    return int(m.group(1)) if m else None


def find_export_dirs(export_root: str) -> list[str]:
    """Folders under export_root holding an export (skips partial downloads
    and native data, as the pipeline does)."""
    found = []
    for root, dirs, files in os.walk(export_root):
        dirs[:] = sorted(d for d in dirs if d != "native_recording_data"
                         and not d.startswith(".pupil-download-"))
        if any(f in files for f in EXPORT_MARKERS):
            found.append(root)
    return found


def csv_stats(data: bytes) -> dict:
    """Row count and span of the timestamp columns (any header ending in
    'timestamp [ns]'). Rate only for single-timestamp streams."""
    text = io.StringIO(data.decode("utf-8-sig", errors="replace"), newline="")
    reader = csv.reader(text)
    header = next(reader, None)
    out = {"rows": 0, "t_start_ns": "", "t_end_ns": "", "span_s": "", "rate_hz": ""}
    if header is None:
        return out
    cols = [i for i, h in enumerate(header) if h.strip().endswith("timestamp [ns]")]
    lo = hi = None
    n = 0
    for row in reader:
        if not row:
            continue
        n += 1
        for i in cols:
            if i < len(row):
                try:
                    v = int(float(row[i])) if "." in row[i] or "e" in row[i].lower() else int(row[i])
                except ValueError:
                    continue
                lo = v if lo is None or v < lo else lo
                hi = v if hi is None or v > hi else hi
    out["rows"] = n
    if lo is not None:
        span = (hi - lo) / 1e9
        out.update(t_start_ns=str(lo), t_end_ns=str(hi), span_s=f"{span:.3f}")
        if len(cols) == 1 and span > 0 and n > 1:
            out["rate_hz"] = f"{(n - 1) / span:.3f}"
    return out


def json_stats(data: bytes) -> dict:
    out = {"rows": "", "t_start_ns": "", "t_end_ns": "", "span_s": "", "rate_hz": ""}
    try:
        j = json.loads(data.decode("utf-8-sig"))
        t0, d = int(j["start_time"]), int(j["duration"])
        out.update(t_start_ns=str(t0), t_end_ns=str(t0 + d), span_s=f"{d / 1e9:.3f}")
    except Exception:
        pass
    return out


def survey_subject(raw_subject: str, subject: str, activities) -> tuple[list[dict], list[str]]:
    """List every (activity, recording, file) with its source path or a status."""
    items: list[dict] = []
    issues: list[str] = []
    for activity in activities:
        neon = os.path.join(raw_subject, activity, "Neon")
        if not os.path.isdir(os.path.join(raw_subject, activity)):
            issues.append(f"{subject}/{activity}: activity folder missing")
            items.append(dict(activity=activity, recording="", file="", status="no activity folder", source=""))
            continue
        if not os.path.isdir(neon):
            issues.append(f"{subject}/{activity}: no Neon folder")
            items.append(dict(activity=activity, recording="", file="", status="no Neon folder", source=""))
            continue
        numbers = sorted((n for n in os.listdir(neon) if n.isdigit() and os.path.isdir(os.path.join(neon, n))),
                         key=int)
        if not numbers:
            issues.append(f"{subject}/{activity}: no numbered Neon recordings")
            items.append(dict(activity=activity, recording="", file="", status="no recordings", source=""))
            continue
        for n in numbers:
            export_root = os.path.join(neon, n, "timeseries_and_video_export")
            dirs = find_export_dirs(export_root) if os.path.isdir(export_root) else []
            label = f"{subject}/{activity}/{n}"
            if len(dirs) != 1:
                native = os.path.isdir(os.path.join(neon, n, "native_recording_data"))
                why = ("no timeseries export" + (" (native data only; not converted)" if native else "")
                       if not dirs else f"{len(dirs)} exports found: " + "; ".join(dirs))
                issues.append(f"{label}: {why}")
                items.append(dict(activity=activity, recording=n, file="", status=why, source=export_root))
                continue
            for fname, required in FILES:
                p = os.path.join(dirs[0], fname)
                if os.path.isfile(p):
                    items.append(dict(activity=activity, recording=n, file=fname, status="ok", source=p))
                else:
                    items.append(dict(activity=activity, recording=n, file=fname, status="missing",
                                      source=dirs[0]))
                    if required:
                        issues.append(f"{label}: {fname} missing")
    return items, issues


def signature(items: list[dict]) -> list[list]:
    sig = []
    for it in items:
        if it["status"] == "ok":
            st = os.stat(it["source"])
            sig.append([f"{it['activity']}/{it['recording']}/{it['file']}", st.st_size, st.st_mtime_ns])
        else:
            sig.append([f"{it['activity']}/{it['recording']}/{it['file']}", it["status"]])
    return sig


def existing_state(zip_path: str, sig: list[list]) -> str:
    """'absent', 'current' or 'stale: <why>'."""
    if not os.path.exists(zip_path):
        return "absent"
    try:
        with zipfile.ZipFile(zip_path) as z:
            m = json.loads(z.read("manifest.json"))
    except Exception as e:
        return f"stale: cannot read ({e.__class__.__name__})"
    if m.get("format_version") != FORMAT_VERSION:
        return "stale: older format"
    if m.get("signature") != sig:
        return "stale: sources changed"
    return "current"


def build_zip(zip_path: str, subject: str, items: list[dict], issues: list[str],
              sig: list[list], raw_root: str) -> dict:
    rows = []
    counts = {"files": 0, "bytes": 0}
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for it in items:
            row = {k: "" for k in MANIFEST_FIELDS}
            row.update(subject=subject, activity=it["activity"], recording=it["recording"],
                       file=it["file"], status=it["status"],
                       source=os.path.relpath(it["source"], raw_root) if it["source"] else "")
            if it["status"] == "ok":
                with open(it["source"], "rb") as fh:
                    data = fh.read()
                stats = json_stats(data) if it["file"].endswith(".json") else csv_stats(data)
                if it["file"] not in SAMPLED:
                    stats["rate_hz"] = ""
                row.update(stats, bytes=len(data), sha1=hashlib.sha1(data).hexdigest())
                if it["file"].endswith(".csv") and stats["rows"] == 0:
                    row["status"] = "empty"
                mtime = dt.datetime.fromtimestamp(os.stat(it["source"]).st_mtime)
                zi = zipfile.ZipInfo(f"{it['activity']}/{it['recording']}/{it['file']}",
                                     date_time=max(mtime, dt.datetime(1980, 1, 1)).timetuple()[:6])
                zi.compress_type = zipfile.ZIP_DEFLATED
                z.writestr(zi, data, compresslevel=6)
                counts["files"] += 1
                counts["bytes"] += len(data)
            rows.append(row)
        buf = io.StringIO(newline="")
        w = csv.DictWriter(buf, fieldnames=MANIFEST_FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        z.writestr("manifest.csv", buf.getvalue())
        meta = dict(format_version=FORMAT_VERSION, subject=subject,
                    created=dt.datetime.now().isoformat(timespec="seconds"),
                    script="visualDietAnalysis/tools/gatherGazeIMU.py",
                    raw_root=raw_root, clock="Neon (Unix ns); unaligned, not resampled",
                    issues=issues, signature=sig)
        z.writestr("manifest.json", json.dumps(meta, indent=1))
    with zipfile.ZipFile(zip_path) as z:
        bad = z.testzip()
        if bad:
            raise RuntimeError(f"zip check failed at {bad}")
    return counts


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--raw", default=DEFAULT_RAW, help=f"raw root (default {DEFAULT_RAW})")
    ap.add_argument("--data", default=DEFAULT_DATA, help=f"FLIC_data experiment root (default {DEFAULT_DATA})")
    ap.add_argument("--subjects", nargs="*", type=int, help="subject numbers (default: all in the raw root)")
    ap.add_argument("--activities", nargs="*", default=list(ACTIVITIES), help="activities (default: all 7)")
    ap.add_argument("--force", action="store_true", help="replace existing zips, current or not")
    ap.add_argument("--dry-run", action="store_true", help="survey and report; write nothing")
    ap.add_argument("--no-create", action="store_true",
                    help="skip subjects with no folder in the data root instead of creating it")
    args = ap.parse_args(argv)

    for root in (args.raw, args.data):
        if not os.path.isdir(root):
            log(f"ERROR: not a folder: {root}")
            return 2

    subjects = {}
    for name in sorted(os.listdir(args.raw)):
        num = subject_number(name)
        if num is not None and os.path.isdir(os.path.join(args.raw, name)):
            if num in subjects:
                log(f"WARNING: two raw folders for subject {num}: {subjects[num]} and {name}; using the first")
                continue
            subjects[num] = name
    wanted = sorted(subjects) if not args.subjects else args.subjects
    summary: dict[str, list[str]] = {"written": [], "current": [], "stale": [], "skipped": [], "failed": []}
    all_issues: list[str] = []

    for num in wanted:
        subject = f"FLIC_{num:04d}"
        if num not in subjects:
            log(f"{subject}: no raw folder")
            summary["skipped"].append(f"{subject} (no raw folder)")
            continue
        out_dir = os.path.join(args.data, subject)
        zip_path = os.path.join(out_dir, f"{subject}_gazeIMU.zip")
        try:
            items, issues = survey_subject(os.path.join(args.raw, subjects[num]), subject, args.activities)
            all_issues += issues
            for msg in issues:
                log(f"  ! {msg}")
            n_ok = sum(it["status"] == "ok" for it in items)
            if n_ok == 0:
                log(f"{subject}: no Neon files found; skipped")
                summary["skipped"].append(f"{subject} (no files)")
                continue
            new_folder = not os.path.isdir(out_dir)
            if new_folder and args.no_create:
                log(f"{subject}: no subject folder in the data root; skipped")
                summary["skipped"].append(f"{subject} (no data folder)")
                continue
            sig = signature(items)
            state = existing_state(zip_path, sig)
            if state == "current" and not args.force:
                log(f"{subject}: zip is current")
                summary["current"].append(subject)
                continue
            if state.startswith("stale") and not args.force:
                log(f"{subject}: existing zip {state}; left alone (use --force to replace)")
                summary["stale"].append(f"{subject} ({state})")
                continue
            if args.dry_run:
                log(f"{subject}: would write {n_ok} files ({state})"
                    + ("; would create the subject folder" if new_folder else ""))
                continue
            with tempfile.TemporaryDirectory(prefix="gazeIMU_") as tmp:
                local = os.path.join(tmp, os.path.basename(zip_path))
                counts = build_zip(local, subject, items, issues, sig, args.raw)
                if new_folder:
                    os.mkdir(out_dir)   # the subject folder only; the data root must exist
                    log(f"{subject}: created subject folder")
                if os.path.exists(zip_path):
                    os.remove(zip_path)
                shutil.copyfile(local, zip_path)
                if os.path.getsize(zip_path) != os.path.getsize(local):
                    raise RuntimeError("copied zip differs in size from the local one")
                size = os.path.getsize(zip_path)
            log(f"{subject}: wrote {counts['files']} files, {counts['bytes'] / 1e6:.0f} MB -> "
                f"{size / 1e6:.0f} MB zip")
            summary["written"].append(subject)
        except Exception as e:
            log(f"{subject}: FAILED: {e.__class__.__name__}: {e}")
            summary["failed"].append(f"{subject} ({e})")

    log("\nSummary")
    for k, v in summary.items():
        log(f"  {k}: {len(v)}" + (f"  {', '.join(v)}" if v and k != "current" else ""))
    log(f"  recording or stream problems: {len(all_issues)}")
    for msg in all_issues:
        log(f"    {msg}")
    return 1 if summary["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
