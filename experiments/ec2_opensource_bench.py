"""Launch the one arm of the open-source benchmark this container cannot hold.

WHY THERE IS AN INSTANCE IN THIS BENCHMARK AT ALL. geNomad's marker search is `mmseqs
prefilter` against 227,897 profiles, and the index table for it does not allocate in the
15 GB container: it dies in `IndexTable::initMemory`, with `--split`/`--split-mode 1`
making no difference because mmseqs does not split a profile target, and with 20 GB of
swap turning the failure into an hour of thrashing. geNomad's reduced marker set (42,098
profiles) does fit and is what the container's arm uses - but geNomad's own documentation
says the reduced set costs sensitivity, so a benchmark that scored the tool only there
would publish a handicapped number for somebody else's tool. That is the defect
`cognate`'s "serve the baseline" rule exists to catch, pointed outward.

WHAT IS AND IS NOT ON THE INSTANCE. geNomad only. Jaeger needs no database and finishes
the whole library in 33 s here; VirSorter2's database is already staged in the container
and its cost is CPU time rather than memory. Putting those two on the instance would add
failure modes to a launch nobody can log into, for no measurement that the container
cannot make.

Everything structural here - the dead man's switch before anything that can fail, the
regional S3 client, the allowed instance types, the cost gate, the refusal to launch
uncommitted code, the per-instance launch record - is `ec2_reach.py`'s, imported rather
than re-typed. Only the tokens, the shipped-file list and the arm upload differ.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import subprocess
import sys
import tarfile
import time
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))

import ec2_common as ec2lib
from ec2_reach import HEARTBEAT_SECONDS, projected_cost, render, watch

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "experiments/opensource_bench_userdata.sh"
BOOTSTRAP = ROOT / "experiments/bigindex_bootstrap.sh"

#: r6i rather than c6i, which is the opposite of `ec2_reach.py`'s choice and for the
#: opposite reason: this run is memory-bound and nothing else. 8 vCPU is the account
#: ceiling - every 4xlarge came back `UnauthorizedOperation` - so 64 GB is the most memory
#: available, and the measurement is whether the full profile index fits in it.
DEFAULT_INSTANCE_TYPE = "r6i.2xlarge"
#: The bioconda build this benchmark's container arm also ran, so the two columns differ in
#: the database they searched and in nothing else.
GENOMAD_VERSION = "1.9.0"
MICROMAMBA_URL = "https://micro.mamba.pm/api/micromamba/linux-64/latest"
#: GB, gp3. The database is 1.4 GB, the conda environment about 4, the arms 60 MB, and
#: geNomad's per-arm working directories are small once `--cleanup` has run.
DEFAULT_VOLUME_GB = 60
DEFAULT_HARD_STOP_MINUTES = 180
#: Imo's standing rule is $20 across this benchmark, so a single launch is gated well under
#: it; the projection below is the timer's worst case, not the expected bill.
AUTO_APPROVED_USD = 4.0

PAYLOAD_MODULES = ("experiments/opensource_bench.py",
                   "experiments/opensource_bench_report.py")
#: The arms the instance will not start without. Named individually because
#: `aws s3 cp --recursive` over an empty prefix exits 0, and because a run with no shuffled
#: arm produces a table nothing in this repo may quote.
ARMS = ("panel_ladder.fa", "holdout_contigs.fa", "all.fa", "shuffled.fa")


def build_payload(root: Path) -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        for rel in PAYLOAD_MODULES:
            tar.add(root / rel, arcname=rel)
    return buf.getvalue()


def git_head(root: Path) -> tuple[str, bool, bool]:
    shipped = [*PAYLOAD_MODULES, "experiments/ec2_opensource_bench.py",
               "experiments/opensource_bench_userdata.sh",
               "experiments/bigindex_bootstrap.sh", "experiments/ec2_common.py"]

    def git(*a: str) -> str:
        return subprocess.run(["git", "-C", str(root), *a], capture_output=True,
                              text=True, check=True).stdout.strip()

    try:
        return (git("rev-parse", "HEAD"),
                bool(git("status", "--porcelain", "--", *shipped)),
                bool(git("status", "--porcelain")))
    except Exception:
        return "unknown", True, True


def upload_arms(s3: Any, bucket: str, prefix: str, work: Path, name: str) -> int:
    """Put the arms under `scratch/`, never under `results/`: the bucket has no delete."""
    sent = 0
    for fname in ARMS:
        path = work / fname
        if not path.exists() and fname == "holdout_contigs.fa":
            path = ROOT / "results/holdout_cascade/holdout_contigs.fa"
        if not path.exists():
            raise SystemExit(
                f"{fname} is not in {work}: run `opensource_bench.py --out {work}` first. "
                f"The instance would start on nothing, and `aws s3 cp --recursive` over an "
                f"empty prefix exits 0, so it would start quietly.")
        key = f"{prefix}/scratch/opensource-arms-{name}/{fname}"
        s3.put_object(Bucket=bucket, Key=key, Body=path.read_bytes())
        print(f"  {key}  {path.stat().st_size / 1e6:.1f} MB", flush=True)
        sent += 1
    return sent


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--instance-type", default=DEFAULT_INSTANCE_TYPE,
                    choices=ec2lib.ALLOWED_TYPES)
    ap.add_argument("--work", type=Path, default=Path("/home/user/bench/work"),
                    help="the directory `opensource_bench.py` wrote the arms to")
    ap.add_argument("--arms-set", default="a1",
                    help="names the scratch prefix the arms go to. Change it rather than "
                         "overwriting: the bucket has no delete, so a second upload under "
                         "one name leaves two objects and the instance reads whichever won")
    ap.add_argument("--skip-arms-upload", action="store_true")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--volume-size", type=int, default=DEFAULT_VOLUME_GB)
    ap.add_argument("--volume-throughput", type=int, default=250)
    ap.add_argument("--volume-iops", type=int, default=3000)
    ap.add_argument("--hard-stop-minutes", type=int, default=DEFAULT_HARD_STOP_MINUTES)
    ap.add_argument("--profile", default="AmazebioStager")
    ap.add_argument("--owner", default="hapax")
    ap.add_argument("--spot", action="store_true",
                    help="spot was reclaimed twice in four hours on this account, and this "
                         "run is cheap enough that the insurance is not worth the exposure")
    ap.add_argument("--allow-price-change", action="store_true")
    ap.add_argument("--timeout-minutes", type=float, default=190.0)
    ap.add_argument("--poll-seconds", type=float, default=300.0)
    ap.add_argument("--attach")
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--allow-dirty", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="authorize only, launch nothing")
    ap.add_argument("--print-user-data", action="store_true")
    args = ap.parse_args(argv)

    if args.threads > ec2lib.VCPUS[args.instance_type]:
        raise SystemExit(f"--threads {args.threads} exceeds {args.instance_type}'s "
                         f"{ec2lib.VCPUS[args.instance_type]} vCPU")

    cost, cost_note = projected_cost(args.instance_type, args.hard_stop_minutes,
                                     args.spot, args.volume_size)
    if args.attach:
        cost, cost_note = 0.0, f"watching {args.attach}; this launches nothing"
    print(f"projected worst case: {cost_note}")
    if not (cost == cost):
        raise SystemExit(cost_note)
    if cost > AUTO_APPROVED_USD and not args.allow_price_change:
        raise SystemExit(
            f"refusing to launch: {cost_note}, over the ${AUTO_APPROVED_USD:.0f} this "
            f"benchmark pre-approved for a single run. Put the figure in front of Imo and "
            f"pass --allow-price-change once he has said yes; shortening "
            f"--hard-stop-minutes is the other way down.")

    commit, shipped_dirty, tree_dirty = git_head(ROOT)
    if shipped_dirty and not args.allow_dirty:
        raise SystemExit(
            "refusing to launch: the code that would run on the instance is not committed. "
            "The instance has no checkout, so the commit is the only thing that makes its "
            "tables traceable.")

    bucket, prefix = ec2lib.BUCKET, ec2lib.PREFIX
    code_key = f"{prefix}/code/osbench-{commit}.tar.gz"
    tokens = dict(
        COMMIT=commit, BUCKET=bucket, PREFIX=prefix, REGION=ec2lib.REGION,
        HARD_STOP_MINUTES=args.hard_stop_minutes, HEARTBEAT_SECONDS=HEARTBEAT_SECONDS,
        THREADS=args.threads, SEED=args.seed, ARMS_SET=args.arms_set,
        CODE_KEY=Path(code_key).name, GENOMAD_VERSION=GENOMAD_VERSION,
        MICROMAMBA_URL=MICROMAMBA_URL,
    )
    run_script = render(TEMPLATE, None, **tokens)
    run_key = (f"{prefix}/code/osbench-run-{commit[:12]}-"
               f"{hashlib.sha256(run_script.encode()).hexdigest()[:12]}.sh")
    script = render(BOOTSTRAP, 16_384, COMMIT=commit, BUCKET=bucket, REGION=ec2lib.REGION,
                    HARD_STOP_MINUTES=args.hard_stop_minutes, RUN_SCRIPT_KEY=run_key)

    if args.print_user_data:
        print(script)
        print(f"\n### ---- run script, fetched from s3://{bucket}/{run_key} ----\n")
        print(run_script)
        return 0

    import boto3

    s3 = ec2lib.s3_client()
    ec2 = boto3.client("ec2", region_name=ec2lib.REGION)
    print(f"commit {commit[:12]}, arms set {args.arms_set}, seed {args.seed}", flush=True)

    if args.attach:
        return watch(ec2, args.attach, args)

    if not args.dry_run:
        s3.put_object(Bucket=bucket, Key=code_key, Body=build_payload(ROOT))
        s3.put_object(Bucket=bucket, Key=run_key, Body=run_script.encode())
        print(f"run script at s3://{bucket}/{run_key}", flush=True)
        if not args.skip_arms_upload:
            n = upload_arms(s3, bucket, prefix, args.work, args.arms_set)
            print(f"{n} arm(s) uploaded as set {args.arms_set}", flush=True)

    ssm = boto3.client("ssm", region_name=ec2lib.REGION)
    ami = ssm.get_parameter(Name=ec2lib.AMI_PARAMETER)["Parameter"]["Value"]
    market = ec2lib.market_options(args.spot)

    kwargs: dict[str, Any] = dict(
        ImageId=ami, InstanceType=args.instance_type, MinCount=1, MaxCount=1,
        IamInstanceProfile={"Name": args.profile},
        InstanceInitiatedShutdownBehavior="terminate",
        BlockDeviceMappings=[{"DeviceName": "/dev/xvda",
                              "Ebs": {"VolumeSize": args.volume_size,
                                      "VolumeType": "gp3", "Iops": args.volume_iops,
                                      "Throughput": args.volume_throughput,
                                      "DeleteOnTermination": True}}],
        TagSpecifications=[{"ResourceType": "instance",
                            "Tags": [{"Key": "Project", "Value": "ClaudeSpike"},
                                     {"Key": "Owner", "Value": args.owner},
                                     {"Key": "Task", "Value": "hapax-opensource-bench"}]}],
        UserData=script,
    )
    if market is not None:
        kwargs["InstanceMarketOptions"] = market

    if args.dry_run:
        try:
            ec2.run_instances(DryRun=True, **kwargs)
        except Exception as exc:
            print(f"dry run: {exc}")
        return 0

    try:
        reply = ec2.run_instances(**kwargs)
    except Exception as exc:
        message = ec2lib.spot_refusal(str(exc)) if args.spot else None
        if message:
            raise SystemExit(message) from exc
        raise
    iid = reply["Instances"][0]["InstanceId"]
    print(f"launched {iid}", flush=True)

    out = ROOT / "results/opensource_bench"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"launch_{iid}.json").write_text(json.dumps({
        "instance_id": iid, "commit": commit, "shipped_dirty": shipped_dirty,
        "wider_tree_dirty": tree_dirty, "instance_type": args.instance_type,
        "arms_set": args.arms_set, "seed": args.seed, "threads": args.threads,
        "volume_gb": args.volume_size, "spot": args.spot,
        "hard_stop_minutes": args.hard_stop_minutes,
        "projected_worst_case_usd": round(cost, 2),
        "genomad_version": GENOMAD_VERSION,
        "launched": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "results_prefix": f"s3://{bucket}/{prefix}/opensource_bench/{args.arms_set}/"
                          f"s{args.seed}/",
        "run_script": f"s3://{bucket}/{run_key}",
    }, indent=2) + "\n")

    if args.detach:
        print(f"detached: {iid} is held by its own {args.hard_stop_minutes}-minute timer "
              f"and by terminate-on-shutdown.\n  watch with --attach {iid}.", flush=True)
        return 0

    try:
        return watch(ec2, iid, args)
    finally:
        try:
            ec2.terminate_instances(InstanceIds=[iid])
            print(f"terminate requested for {iid}", flush=True)
        except Exception as exc:
            print(f"terminate failed for {iid}: {exc}", file=sys.stderr)


if __name__ == "__main__":
    raise SystemExit(main())
