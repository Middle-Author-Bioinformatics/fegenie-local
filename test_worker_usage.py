"""Worker pickup/failure integration tests; all external services are mocked."""
import builtins
import importlib.util
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

ROOT = Path(__file__).resolve().parent

class TrackingCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.env = patch.dict(os.environ, {
            "MAB_USAGE_DIR": str(self.root / "usage"), "MAB_USAGE_NOTIFY": "0",
            "MAB_USAGE_DISABLED": "0", "AWS_EC2_METADATA_DISABLED": "true",
        })
        self.env.start(); self.addCleanup(self.env.stop)

    def load(self, path):
        spec = importlib.util.spec_from_file_location("worker_under_test", ROOT / path)
        worker = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = worker
        real_open = builtins.open
        def local_lock(path, *args, **kwargs):
            if str(path) == "/home/ark/MAB/houndsleuth/houndsleuth.lock":
                path = self.root / "hound.lock"
            return real_open(path, *args, **kwargs)
        with patch("boto3.client", return_value=Mock()), patch("logging.basicConfig"), \
             patch("builtins.open", side_effect=local_lock), patch("atexit.register"):
            spec.loader.exec_module(worker)
        if hasattr(worker, "lock_handle"):
            self.addCleanup(worker.lock_handle.close)
        return worker

    def events(self):
        db = self.root / "usage" / "usage.sqlite3"
        if not db.exists():
            return []
        with sqlite3.connect(db) as conn:
            return conn.execute("SELECT state,detail FROM events ORDER BY id").fetchall()

class ModernWorkerTests(TrackingCase):
    PATH = 'fegenie_worker.py'
    PREFIX = 'fegenie-Example123/'
    def setUp(self):
        super().setUp()
        self.worker = self.load(self.PATH)
        self.args = SimpleNamespace(
            input_bucket="inputs", results_bucket="results", force=False,
            work_root=str(self.root / "work"), job=None, retry_failed=False,
            continue_on_error=True, clean=False, ses_sender="", app_url="",
        )

    def test_completed_job_is_skipped_without_usage(self):
        s3 = Mock()
        s3.get_object.return_value = {"Body": Mock(read=lambda: b'{"state":"complete"}')}
        with patch.object(self.worker, "s3_key_exists", return_value=True):
            self.worker.process_job(self.args, s3, self.PREFIX)
        self.assertEqual(self.events(), [])

    def test_claimed_job_download_failure_is_recorded(self):
        with patch.object(self.worker, "s3_key_exists", side_effect=[False, True]), \
             patch.object(self.worker, "put_json"), \
             patch.object(self.worker, "download_prefix", side_effect=RuntimeError("download failed")):
            with patch.object(self.worker, "find_manifest_key", return_value="fegenie-Example123/form-data.txt"):
                self.worker.process_job(self.args, Mock(), self.PREFIX)
        self.assertEqual([e[0] for e in self.events()], ["picked_up", "failed"])
        self.assertIn("download failed", self.events()[-1][1])

