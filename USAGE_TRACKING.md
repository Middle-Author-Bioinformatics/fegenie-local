# Shared worker usage tracking

All nine scheduled worker entries across the seven repositories call the same
vendored `mab_usage.py` helper when they actually pick up a job. Pulling these
changes enables owner notifications by default. Idle polls and skipped jobs do
not generate usage events or email.

- One pickup alert and one failure alert per logical job go to
  **ark@midauthorbio.com**. Completion is recorded without an email.
- The job key includes the tool, input bucket, and complete job prefix. Legacy
  and modern queues remain distinct, including breseq user subdirectories.
- Repeated pickup/failure events for the same job are deduplicated, including
  automatic retries. The current job status still updates on a retry.
- Partial MagicLamp Genie failures and partial breseq sample failures trigger
  owner failure alerts while preserving the worker's existing results behavior.
- HoundSleuth records the selected subtool, for example `HoundSleuth/fegenie`.
- Pickup emails include the tool, job ID, timestamp, input location and log
  location. Failure emails also include the reported error. No scientific
  uploads, attachments, or submitter mailing lists are sent to the tracker.

History is stored privately in **`/home/ark/MAB/usage/usage.sqlite3`** when using
the supplied cron environment. It lives outside the worker output directories
and is unaffected by the existing HoundSleuth cleanup commands. Tracking begins
with future pickups; it does not import past usage.

## Deploy on TheBelly

Pull when the existing worker processes are idle so the older file-lock
implementation can finish before the updated one starts. Run as the same user
who owns the crontab and existing AWS credentials:

```bash
for repo in magiclamp-local HoundSleuth crystalomics-local breseq-local fegenie-local basil-local gtotree-local; do
    git -C "/home/ark/MAB/bin/$repo" pull --ff-only || break
done
mkdir -p /home/ark/MAB/bin/cronlogs /home/ark/MAB/usage
chmod 700 /home/ark/MAB/usage
export MAB_USAGE_DIR=/home/ark/MAB/usage
/home/ark/miniconda3/bin/python3 /home/ark/MAB/bin/magiclamp-local/mab_usage.py test-email
```

The test command sends a clearly labelled owner test message, without creating
a fake usage record. SES acceptance confirms submission to SES; verify receipt
in the inbox as well. It does not change any customer notifications.

Open `crontab -e`, replace the nine worker entries with the block in
[`mab_workers.cron`](https://github.com/Middle-Author-Bioinformatics/magiclamp-local/blob/main/mab_workers.cron),
and retain the two nightly cleanup entries. The block adds `flock -n` and log
files to the first three workers, retains the other six locks and schedules a
separate retry of queued emails every five minutes. The supplied GToTree
command is preserved.

Do not install this fragment with `crontab mab_workers.cron`: that would replace
the rest of the existing crontab. A backup can be made with `crontab -l > cron.backup`.
The new fragment is intended for manual substitution.

HoundSleuth and modern MagicLamp also use kernel-managed internal locks.
Their lock files intentionally remain in place; they must not be deleted to
unlock a running worker. The MagicLamp shell entry point now preserves the
Python worker's exit status. The legacy MagicLamp status check also preserves
the actual analysis exit code. Crystalomics stops after failed analysis,
packaging, and upload commands so they reach its failure handler.

## Email configuration

SES reuses each worker's existing AWS credential chain. No new password or mail
server is needed. The helper uses the same `ses:SendRawEmail` API as the existing
Python mail scripts. Those credentials need `ses:SendRawEmail` permission and the
sender identity must be verified in the selected SES region. If SES is in its
sandbox, the owner recipient must also be verified. The dry/local tests do not
verify the live server credentials, IAM policy, or inbox delivery.

| Environment variable | Default |
|---|---|
| `MAB_USAGE_DIR` | `~/MAB/usage` |
| `MAB_USAGE_EMAIL` | `ark@midauthorbio.com` |
| `MAB_USAGE_SENDER` | `ark@midauthorbio.com` |
| `MAB_USAGE_REGION` | `us-east-2` |
| `MAB_USAGE_NOTIFY=0` | Record history without attempting email |
| `MAB_USAGE_DISABLED=1` | Disable tracking entirely |

The helper uses `boto3`, already used by the Python S3 workers. BASIL can use its
existing AWS CLI when its Python environment lacks `boto3`. All database work
uses Python's standard library. The same helper is vendored in each repo so no
additional shared package installation or `PYTHONPATH` setting is required.
The canonical copy is in `magiclamp-local`; keep the copies identical when
maintaining them.

Tracking and mail errors are logged without failing an analysis. Failed email
deliveries stay in the database with their latest delivery error and are retried
after five minutes. A shared OS lock prevents concurrent senders from sending
the same queued event. As with most email queues, a crash after SES accepts a
message but before the database records acceptance can cause a duplicate on retry.
Power loss, SIGKILL, and processes that never return cannot run a failure handler;
their last recorded state remains `picked_up` for inspection.

## Inspect usage

Any repo's identical helper can inspect the same database:

```bash
export MAB_USAGE_DIR=/home/ark/MAB/usage
/home/ark/miniconda3/bin/python3 /home/ark/MAB/bin/magiclamp-local/mab_usage.py summary
/home/ark/miniconda3/bin/python3 /home/ark/MAB/bin/magiclamp-local/mab_usage.py list --limit 50
/home/ark/miniconda3/bin/python3 /home/ark/MAB/bin/magiclamp-local/mab_usage.py pending
/home/ark/miniconda3/bin/python3 /home/ark/MAB/bin/magiclamp-local/mab_usage.py export > usage.csv
```

`summary` counts unique jobs by tool and latest state. `list` shows recent jobs.
`pending` shows unsent alerts and delivery errors. `export` writes the complete
job table as CSV. `flush` retries any currently due messages; it does not rerun
analyses.

## Local verification

```bash
python3 -m unittest -q test_usage_tracking test_worker_usage
```

The tests mock external email and S3 calls. They exercise shared database
concurrency, deduplication, failure handling, notification retries, and each
worker's pickup/failure hooks. They send no real owner or customer mail and do
not run scientific tools.
