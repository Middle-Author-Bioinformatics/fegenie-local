"""Run with python3 -m unittest test_usage_tracking; never sends live mail."""
import builtins
import base64
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
import io
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from email import message_from_bytes
from unittest.mock import Mock, patch

import mab_usage as usage


class UsageTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.env = patch.dict(os.environ, {
            "MAB_USAGE_DIR": self.tmp.name, "MAB_USAGE_NOTIFY": "1",
            "MAB_USAGE_DISABLED": "0", "MAB_USAGE_EMAIL": "ark@midauthorbio.com",
        })
        self.env.start()
        self.addCleanup(self.env.stop)
        self.mail = patch.object(usage, "_mail").start()
        self.addCleanup(patch.stopall)

    def rows(self, table):
        conn = usage.connect()
        try:
            return [dict(row) for row in conn.execute("SELECT * FROM " + table)]
        finally:
            conn.close()

    def test_pickup_sends_once_and_completion_is_history_only(self):
        for _ in range(2):
            with usage.UsageJob("MagicLamp", "sample/", "s3://inputs/", "run.log"):
                pass
        self.assertEqual(self.mail.call_count, 1)
        self.assertIn("new job picked up", self.mail.call_args.args[0])
        self.assertEqual(self.rows("jobs")[0]["state"], "completed")
        self.assertEqual(len(self.rows("events")), 2)

    def test_exception_records_failure_and_propagates(self):
        with self.assertRaisesRegex(ValueError, "analysis broke"):
            with usage.UsageJob("FeGenie", "job", "s3://inputs", "run.log"):
                raise ValueError("analysis broke")
        self.assertEqual(self.mail.call_count, 2)
        job = self.rows("jobs")[0]
        self.assertEqual(job["state"], "failed")
        self.assertIn("analysis broke", job["detail"])

    def test_swallowed_and_partial_failures_do_not_become_completed(self):
        with usage.UsageJob("breseq", "job", "s3://inputs") as job:
            job.fail("Failed samples: sample_2")
        self.assertEqual(self.rows("jobs")[0]["state"], "failed")
        self.assertEqual([row["state"] for row in self.rows("events")], ["picked_up", "failed"])

    def test_identical_job_ids_in_different_queues_are_distinct(self):
        for source in ("s3://legacy", "s3://new"):
            with usage.UsageJob("MagicLamp", "job", source):
                pass
        self.assertEqual(len(self.rows("jobs")), 2)
        self.assertEqual(self.mail.call_count, 2)

    def test_repeated_failure_is_deduplicated_and_full_prefix_preserved(self):
        for _ in range(3):
            with usage.UsageJob("breseq", "person/run/", "s3://legacy") as job:
                job.fail("same error")
        self.assertEqual(self.mail.call_count, 2)
        self.assertEqual(self.rows("jobs")[0]["job_id"], "person/run")

    def test_email_failure_is_queued_and_retried_without_reprocessing_job(self):
        self.mail.side_effect = RuntimeError("SES unavailable")
        with usage.UsageJob("FeGenie", "job", "s3://inputs"):
            pass
        pending = [row for row in self.rows("events") if row["notify"]]
        self.assertEqual(len(pending), 1)
        self.assertIsNone(pending[0]["notified_at"])
        self.assertIn("SES unavailable", pending[0]["last_error"])
        self.assertEqual(usage.flush_notifications(), 0)  # respects retry delay
        conn = usage.connect()
        with conn:
            conn.execute("UPDATE events SET retry_at=0")
        conn.close()
        self.mail.side_effect = None
        self.assertEqual(usage.flush_notifications(), 1)
        self.assertIsNotNone(self.rows("events")[0]["notified_at"])

    def test_busy_sender_leaves_alert_queued(self):
        with patch.dict(os.environ, {"MAB_USAGE_NOTIFY": "0"}):
            usage.record_event("BASIL", "job", "s3://inputs", "picked_up")
        with (usage.usage_dir() / "notify.lock").open("a+") as handle:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            self.assertEqual(usage.flush_notifications(), 0)
        self.mail.assert_not_called()
        self.assertEqual(usage.flush_notifications(), 1)

    def test_tracking_failure_does_not_fail_analysis_or_hide_its_exception(self):
        with patch.object(usage, "connect", side_effect=OSError("disk full")):
            with usage.UsageJob("Tool", "job", "s3://inputs"):
                result = 42
            self.assertEqual(result, 42)
            with self.assertRaisesRegex(RuntimeError, "real error"):
                with usage.UsageJob("Tool", "job2", "s3://inputs"):
                    raise RuntimeError("real error")

    def test_concurrent_workers_share_history_without_lost_events(self):
        def run(i):
            with usage.UsageJob("Tool", f"job-{i}", "s3://inputs"):
                pass
        with patch.dict(os.environ, {"MAB_USAGE_NOTIFY": "0"}):
            with ThreadPoolExecutor(max_workers=8) as pool:
                list(pool.map(run, range(24)))
        self.assertEqual(len(self.rows("jobs")), 24)
        self.assertEqual(len(self.rows("events")), 48)
        self.assertTrue(all(row["state"] == "completed" for row in self.rows("jobs")))

    def test_cli_summary_export_and_pending(self):
        with usage.UsageJob("FeGenie", "job", "s3://inputs"):
            pass
        for command in ("summary", "export", "pending", "list"):
            result = subprocess.run([sys.executable, str(Path(usage.__file__)), command],
                                    check=True, text=True, capture_output=True)
            self.assertIn("tool", result.stdout)
            if command == "export":
                row = next(csv.DictReader(io.StringIO(result.stdout)))
                self.assertEqual(row["job_id"], "job")
                self.assertEqual(row["state"], "completed")

    def test_private_database_permissions(self):
        usage.record_event("Tool", "job", "s3://inputs", "picked_up")
        self.assertEqual((usage.usage_dir() / "usage.sqlite3").stat().st_mode & 0o777, 0o600)


class TransportTests(unittest.TestCase):
    def test_boto3_delivery_uses_owner_destination_and_existing_ses_region(self):
        client = Mock()
        with patch("boto3.client", return_value=client), patch.dict(os.environ, {
            "MAB_USAGE_EMAIL": "ark@midauthorbio.com", "MAB_USAGE_SENDER": "ark@midauthorbio.com",
            "MAB_USAGE_REGION": "us-east-2",
        }):
            usage._mail("test subject", "test body")
        payload = client.send_raw_email.call_args.kwargs
        self.assertEqual(payload["Destinations"], ["ark@midauthorbio.com"])
        message = message_from_bytes(payload["RawMessage"]["Data"])
        self.assertEqual(message["Subject"], "test subject")
        self.assertEqual(message.get_payload(decode=True).decode().strip(), "test body")

    def test_aws_cli_fallback_for_basil_without_boto3(self):
        real_import = builtins.__import__
        def no_boto(name, *args, **kwargs):
            if name == "boto3":
                raise ImportError("boto3 unavailable")
            return real_import(name, *args, **kwargs)
        with patch("builtins.__import__", side_effect=no_boto), \
             patch.object(usage.shutil, "which", return_value="/env/bin/aws"), \
             patch.object(usage.subprocess, "run") as run:
            usage._mail("subject", "body")
        argv = run.call_args.args[0]
        self.assertEqual(argv[:3], ["/env/bin/aws", "ses", "send-raw-email"])
        payload = json.loads(argv[-1])
        message = message_from_bytes(base64.b64decode(payload["RawMessage"]["Data"]))
        self.assertEqual(message["Subject"], "subject")


if __name__ == "__main__":
    unittest.main()
