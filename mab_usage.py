#!/usr/bin/env python3
"""Shared MAB job history and SES alerts. Vendored identically in each worker repo.

Runtime history lives outside the repositories in ~/MAB/usage/usage.sqlite3.
Only picked_up and failed events generate mail; completed events update history.
"""
from __future__ import annotations

import argparse
import base64
import csv
import fcntl
import json
import logging
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import time
from datetime import datetime, timezone
from email.message import EmailMessage

VERSION = "1.0.0"
STATES = ("picked_up", "completed", "failed")


def usage_dir():
    return Path(os.environ.get("MAB_USAGE_DIR", str(Path.home() / "MAB" / "usage"))).expanduser()


def connect():
    root = usage_dir()
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    db = root / "usage.sqlite3"
    conn = sqlite3.connect(str(db), timeout=10)
    conn.row_factory = sqlite3.Row
    db.chmod(0o600)
    conn.executescript("""
        CREATE TABLE IF NOT EXISTS jobs (
            tool TEXT NOT NULL, source TEXT NOT NULL, job_id TEXT NOT NULL,
            state TEXT NOT NULL, first_seen TEXT NOT NULL, updated_at TEXT NOT NULL,
            detail TEXT NOT NULL, log_path TEXT NOT NULL,
            PRIMARY KEY (tool, source, job_id)
        );
        CREATE TABLE IF NOT EXISTS events (
            id INTEGER PRIMARY KEY, tool TEXT NOT NULL, source TEXT NOT NULL,
            job_id TEXT NOT NULL, state TEXT NOT NULL, at TEXT NOT NULL,
            detail TEXT NOT NULL, log_path TEXT NOT NULL, notify INTEGER NOT NULL,
            notified_at TEXT, retry_at REAL NOT NULL DEFAULT 0,
            last_error TEXT NOT NULL DEFAULT '',
            UNIQUE (tool, source, job_id, state)
        );
    """)
    return conn


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _mail(subject, body):
    """Use the same SES region and credential chain as the existing workers."""
    sender = os.environ.get("MAB_USAGE_SENDER", "ark@midauthorbio.com")
    recipient = os.environ.get("MAB_USAGE_EMAIL", "ark@midauthorbio.com")
    region = os.environ.get("MAB_USAGE_REGION", "us-east-2")
    message = EmailMessage()
    message["From"], message["To"], message["Subject"] = sender, recipient, subject
    message.set_content(body)
    raw = message.as_bytes()
    try:
        import boto3
        from botocore.config import Config
    except ImportError:
        # BASIL already has the AWS CLI, even when its Python lacks boto3.
        aws = shutil.which("aws")
        if not aws:
            raise RuntimeError("SES delivery needs boto3 or the AWS CLI in this environment")
        payload = {"Source": sender, "Destinations": [recipient],
                   "RawMessage": {"Data": base64.b64encode(raw).decode("ascii")}}
        subprocess.run(
            [aws, "ses", "send-raw-email", "--region", region,
             "--cli-input-json", json.dumps(payload)],
            check=True, capture_output=True, text=True, timeout=30,
        )
    else:
        ses = boto3.client("ses", region_name=region, config=Config(
            connect_timeout=5, read_timeout=10,
            retries={"max_attempts": 1, "mode": "standard"},
        ))
        ses.send_raw_email(Source=sender, Destinations=[recipient], RawMessage={"Data": raw})


def flush_notifications(limit=50):
    """Serialize senders across all workers; retain failed deliveries for retry."""
    if os.environ.get("MAB_USAGE_NOTIFY", "1") == "0":
        return 0
    conn = None
    try:
        conn = connect()
        with (usage_dir() / "notify.lock").open("a+") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return 0
            rows = conn.execute(
                "SELECT * FROM events WHERE notify=1 AND notified_at IS NULL "
                "AND retry_at<=? ORDER BY id LIMIT ?", (time.time(), limit),
            ).fetchall()
            sent = 0
            for row in rows:
                label = "new job picked up" if row["state"] == "picked_up" else "job failed"
                subject = f"[MAB] {row['tool']}: {label} ({row['job_id']})"
                body = (
                    f"Tool: {row['tool']}\nJob: {row['job_id']}\n"
                    f"Event: {label}\nTime (UTC): {row['at']}\n"
                    f"Input: {row['source']}/{row['job_id']}\n"
                    f"Log: {row['log_path'] or '(see worker cron log)'}\n"
                    f"Details: {row['detail'] or '(none)'}\n"
                )
                try:
                    _mail(subject, body)
                except Exception as exc:
                    error = str(exc)
                    if isinstance(exc, subprocess.CalledProcessError):
                        error = (exc.stderr or error).strip()
                    with conn:
                        conn.execute("UPDATE events SET retry_at=?, last_error=? WHERE id=?",
                                     (time.time() + 300, error[:2000], row["id"]))
                    logging.warning("MAB usage email queued for retry: %s", error)
                else:
                    with conn:
                        conn.execute("UPDATE events SET notified_at=?, last_error='' WHERE id=?",
                                     (utc_now(), row["id"]))
                    sent += 1
            return sent
    except Exception:
        logging.exception("MAB usage notification retry failed")
        return 0
    finally:
        if conn is not None:
            conn.close()


def record_event(tool, job_id, source, state, detail="", log_path=""):
    """Record one logical job event; tracking errors never stop an analysis.

    A job is identified by tool + S3 bucket + full prefix, including any user
    subdirectory. Duplicate polls/retries do not resend the same job/state alert.
    """
    if os.environ.get("MAB_USAGE_DISABLED") == "1":
        return True
    conn = None
    try:
        if state not in STATES:
            raise ValueError(f"Unknown usage state: {state}")
        tool, source, job_id = str(tool), str(source).rstrip("/"), str(job_id).strip("/")
        now = utc_now()
        detail, log_path = str(detail)[:4000], str(log_path)
        conn = connect()
        with conn:
            conn.execute("""
                INSERT INTO jobs VALUES (?,?,?,?,?,?,?,?)
                ON CONFLICT(tool,source,job_id) DO UPDATE SET
                  state=excluded.state, updated_at=excluded.updated_at,
                  detail=excluded.detail, log_path=excluded.log_path
            """, (tool, source, job_id, state, now, now, detail, log_path))
            conn.execute("""
                INSERT INTO events (tool,source,job_id,state,at,detail,log_path,notify)
                VALUES (?,?,?,?,?,?,?,?)
                ON CONFLICT(tool,source,job_id,state) DO NOTHING
            """, (tool, source, job_id, state, now, detail, log_path,
                  int(state in ("picked_up", "failed"))))
        conn.close()
        conn = None
        flush_notifications(limit=5)
        return True
    except Exception:
        logging.exception("MAB usage tracking failed for %s/%s", tool, job_id)
        return False
    finally:
        if conn is not None:
            conn.close()


class UsageJob:
    """Wrap claimed jobs, recording exceptions as well as explicit failures."""
    def __init__(self, tool, job_id, source, log_path=""):
        self.tool, self.job_id, self.source = tool, job_id, source
        self.log_path = log_path
        self.failed = False

    def event(self, state, detail=""):
        return record_event(self.tool, self.job_id, self.source, state, detail, self.log_path)

    def __enter__(self):
        self.event("picked_up")
        return self

    def fail(self, detail):
        self.failed = True
        self.event("failed", detail)

    def __exit__(self, kind, value, traceback):
        if kind is not None:
            if not self.failed:
                self.fail(f"{kind.__name__}: {value}")
        elif not self.failed:
            self.event("completed")
        return False


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("summary", help="Job counts by tool and current state")
    recent = sub.add_parser("list", help="Recent jobs")
    recent.add_argument("--limit", type=int, default=30)
    sub.add_parser("export", help="Write all jobs as CSV to stdout")
    sub.add_parser("pending", help="Show unsent email alerts and delivery errors")
    flush = sub.add_parser("flush", help="Retry queued email alerts")
    flush.add_argument("--limit", type=int, default=50)
    sub.add_parser("test-email", help="Send a test alert without recording a job")
    event = sub.add_parser("event", help="Record an event from a shell worker")
    for flag in ("tool", "job-id", "source"):
        event.add_argument("--" + flag, required=True)
    event.add_argument("--state", choices=STATES, required=True)
    event.add_argument("--detail", default="")
    event.add_argument("--log", default="")
    args = parser.parse_args(argv)
    if args.command == "event":
        return 0 if record_event(args.tool, args.job_id, args.source, args.state, args.detail, args.log) else 1
    if args.command == "flush":
        print(f"Sent {flush_notifications(args.limit)} queued alert(s).")
        return 0
    if args.command == "test-email":
        try:
            _mail("[MAB] Usage notification test", "MAB worker usage email delivery is working.")
        except Exception as exc:
            parser.exit(1, f"Email delivery failed: {exc}\n")
        print("Test email accepted by SES.")
        return 0
    conn = connect()
    try:
        if args.command == "summary":
            rows = conn.execute("SELECT tool,state,COUNT(*) AS jobs FROM jobs GROUP BY tool,state ORDER BY tool,state")
        elif args.command == "pending":
            rows = conn.execute("SELECT tool,source,job_id,state,at,last_error FROM events WHERE notify=1 AND notified_at IS NULL ORDER BY id")
        elif args.command == "export":
            rows = conn.execute("SELECT * FROM jobs ORDER BY first_seen")
        else:
            rows = conn.execute("SELECT tool,job_id,state,updated_at,source,detail FROM jobs ORDER BY updated_at DESC LIMIT ?", (args.limit,))
        writer = csv.writer(sys.stdout, delimiter="," if args.command == "export" else "\t")
        writer.writerow([column[0] for column in rows.description])
        writer.writerows(tuple(row) for row in rows)
    finally:
        conn.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
