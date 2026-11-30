#!/usr/bin/python3
"""Run the PanExplorer Galaxy tool (pangenome_explorer) and download its outputs into the project directory.

Robust to long jobs (PGGB on eukaryotic genomes: > 12 h):
  - the job is followed with our own polling loop: network errors / Galaxy 5xx do not stop the script,
  - the Galaxy ids (history, job, outputs) are written in <output dir>/galaxy_job.json as soon as the
    job is submitted, so that the results can be fetched again later with:
        python PanExplorer_galaxy_bioblend.py --resume --o <output dir>
  - each output is downloaded to a .part file with a network timeout and retries, checked against the size
    announced by Galaxy, then renamed (an interrupted download never leaves a truncated file),
  - gzip / zip outputs are decompressed transparently: the Galaxy wrapper can produce
    all_genomes.vcf.gz / pangenome.gfa.gz to speed up the transfer without any change in panexplorer2.py,
  - messages are timestamped and flushed immediately in the log (tmp/panexplorer_<session>.log).
"""

import argparse
import datetime
import gzip
import json
import os
import shutil
import sys
import time
import zipfile

import yaml
from bioblend import galaxy

CONFIG_YAML = "panexplorer_config.yaml"
JOB_FILE = "galaxy_job.json"

# index of the output in the tool outputs -> file name in the project directory.
# Order of the downloads: small files first, the big VCF / GFA at the end.
OUTPUTS = [
    (0, "1.Orthologs_Cluster.txt"),
    (1, "heatmap.svg.complete.pdf.distance_matrix.hclust.newick"),
    (2, "functions_of_clusters.tsv"),
    (7, "vntr_matrix.tsv"),
    (8, "kegg_of_clusters.txt"),
    (9, "cog_category_2_counts.txt"),
    (10, "cog_of_clusters.txt"),
    (11, "fastani.out.matrix.complete.xls"),
    (20, "panexplorer_workflow.log"),
    (17, "variants.vcf"),
    (18, "pangenome.gfa"),
]

TERMINAL_JOB_STATES = {"ok", "error", "deleted", "deleting", "failed", "skipped", "stopped", "paused"}
POLL_SECONDS = 60                 # interval between two checks of the job state
DOWNLOAD_ATTEMPTS = 6             # attempts per output
NETWORK_TIMEOUT = 900             # seconds without receiving data before a request is considered as dead


def log(*msg):
    print(datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"), *msg, flush=True)


def read_job_file(outdir):
    path = os.path.join(outdir, JOB_FILE)
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh)
    return {}


def write_job_file(outdir, info):
    path = os.path.join(outdir, JOB_FILE)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(info, fh, indent=2)
    os.replace(tmp, path)


def galaxy_call(what, func, *args, attempts=None, delay=60, **kwargs):
    """Call a Galaxy API function, retrying on any error (network, 5xx...).
    attempts=None: retry without limit (used while waiting for the job)."""
    n = 0
    while True:
        n += 1
        try:
            return func(*args, **kwargs)
        except Exception as e:
            if attempts is not None and n >= attempts:
                raise
            log(f"WARNING: {what} failed (attempt {n}): {type(e).__name__}: {e}. Retrying in {delay} s")
            time.sleep(delay)


def connect(conf):
    gi = galaxy.GalaxyInstance(url=conf.get("galaxy_instance"), key=conf.get("galaxy_apikey"), verify=True)
    # network timeout of each request (also the maximal silence during a streamed download)
    try:
        gi.timeout = NETWORK_TIMEOUT
    except Exception:
        pass
    gi.max_get_attempts = 5
    gi.get_retry_delay = 30
    return gi


def submit(gi, args):
    history = galaxy_call("create history", gi.histories.create_history, str(args.n), attempts=5)
    log("History:", history["id"])

    if str(args.z) != "None":
        zip_genbanks = galaxy_call("upload " + str(args.z), gi.tools.upload_file, str(args.z), history["id"], attempts=3)
        if str(args.f) != "None":
            zip_fasta = galaxy_call("upload " + str(args.f), gi.tools.upload_file, str(args.f), history["id"], attempts=3)
            inputs = {
                "mode|mode": "fasta",
                "mode|private_genomes": {"id": zip_genbanks["outputs"][0]["id"], "src": "hda"},
                "mode|private_genomes_fasta": {"id": zip_fasta["outputs"][0]["id"], "src": "hda"},
                "mode|input": str(args.i),
                "min_identity": str(args.p),
                "generate_core_genes_alignment": args.a,
                "mode|software": str(args.s),
            }
        else:
            inputs = {
                "mode|mode": "genbanks",
                "mode|private_genomes": {"id": zip_genbanks["outputs"][0]["id"], "src": "hda"},
                "mode|input": str(args.i),
                "min_identity": str(args.p),
                "generate_core_genes_alignment": args.a,
                "mode|software": str(args.s),
            }
    else:
        inputs = {
            "mode|mode": "accessions",
            "mode|input": str(args.i),
            "min_identity": str(args.p),
            "generate_core_genes_alignment": args.a,
            "mode|software": str(args.s),
        }

    # no automatic retry: a retry could launch the (very long) job twice
    run = gi.tools.run_tool(history["id"], "pangenome_explorer", inputs)
    jobs = run.get("jobs") or []
    info = {
        "galaxy_instance": gi.base_url if hasattr(gi, "base_url") else "",
        "history_id": history["id"],
        "job_id": jobs[0]["id"] if jobs else None,
        "software": str(args.s),
        "submitted_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "outputs": [{"index": i, "id": o["id"], "output_name": o.get("output_name", ""), "name": o.get("name", "")}
                    for i, o in enumerate(run["outputs"])],
        "job_state": "new",
        "downloaded": {},
    }
    log("Job:", info["job_id"], "-", len(info["outputs"]), "outputs")
    return info


def wait_for_job(gi, info, outdir, max_hours):
    """Follow the job until a terminal state; network errors only delay the polling."""
    start = time.time()
    last_state = None
    output_ids = [o["id"] for o in info["outputs"]]
    while True:
        try:
            if info.get("job_id"):
                state = gi.jobs.show_job(info["job_id"]).get("state")
            else:
                # no job id (old submission): state of the first output
                state = gi.datasets.show_dataset(output_ids[0]).get("state")
                state = {"ok": "ok", "error": "error", "discarded": "deleted", "failed_metadata": "ok"}.get(state, state)
        except Exception as e:
            log(f"WARNING: could not get the job state ({type(e).__name__}: {e}), retrying in {POLL_SECONDS} s")
            state = None
        if state and state != last_state:
            log("Job state:", state)
            last_state = state
            info["job_state"] = state
            info["job_state_at"] = datetime.datetime.now().isoformat(timespec="seconds")
            write_job_file(outdir, info)
        if state in TERMINAL_JOB_STATES:
            return state
        if time.time() - start > max_hours * 3600:
            log(f"ERROR: job still running after {max_hours} h. Results can be fetched later with: "
                f"{sys.executable} {os.path.abspath(__file__)} --resume --o {outdir}")
            return None
        time.sleep(POLL_SECONDS)


def _magic(path, n=4):
    with open(path, "rb") as fh:
        return fh.read(n)


def finalize(part, dest):
    """Move the downloaded file to dest, decompressing it if Galaxy sent it gzipped or zipped."""
    head = _magic(part)
    if head[:2] == b"\x1f\x8b" and not dest.endswith(".gz"):
        log(f"  gzip output -> decompressing to {os.path.basename(dest)}")
        tmp = dest + ".unz"
        with gzip.open(part, "rb") as fin, open(tmp, "wb") as fout:
            shutil.copyfileobj(fin, fout, 16 * 1024 * 1024)
        os.replace(tmp, dest)
        os.remove(part)
    elif head[:4] == b"PK\x03\x04" and not dest.endswith(".zip"):
        with zipfile.ZipFile(part) as z:
            members = [m for m in z.infolist() if not m.is_dir()]
            if len(members) != 1:
                raise ValueError(f"zip output with {len(members)} files, 1 expected")
            log(f"  zip output -> extracting {members[0].filename} to {os.path.basename(dest)}")
            tmp = dest + ".unz"
            with z.open(members[0]) as fin, open(tmp, "wb") as fout:
                shutil.copyfileobj(fin, fout, 16 * 1024 * 1024)
        os.replace(tmp, dest)
        os.remove(part)
    else:
        os.replace(part, dest)


def download_outputs(gi, info, outdir):
    by_index = {o["index"]: o for o in info["outputs"]}
    failed = []
    for index, filename in OUTPUTS:
        out = by_index.get(index)
        if out is None:
            log(f"Output #{index} ({filename}) not produced by this version of the tool, skipped")
            continue
        dest = os.path.join(outdir, filename)
        if info["downloaded"].get(filename) and os.path.exists(dest):
            log(f"{filename}: already downloaded")
            continue
        part = dest + ".part"
        for attempt in range(1, DOWNLOAD_ATTEMPTS + 1):
            try:
                meta = gi.datasets.show_dataset(out["id"])
                expected = meta.get("file_size")
                log(f"Downloading {filename} (output '{out.get('output_name')}', state {meta.get('state')}, "
                    f"{expected if expected is not None else '?'} bytes), attempt {attempt}")
                t0 = time.time()
                gi.datasets.download_dataset(out["id"], file_path=part, use_default_filename=False,
                                             require_ok_state=False, maxwait=600)
                size = os.path.getsize(part)
                if expected and size != expected:
                    raise IOError(f"incomplete download: {size} bytes received, {expected} expected")
                finalize(part, dest)
                log(f"  {filename}: {os.path.getsize(dest)} bytes in {time.time() - t0:.0f} s")
                info["downloaded"][filename] = datetime.datetime.now().isoformat(timespec="seconds")
                write_job_file(outdir, info)
                break
            except Exception as e:
                log(f"WARNING: download of {filename} failed: {type(e).__name__}: {e}")
                for f in (part, dest + ".unz"):
                    if os.path.exists(f):
                        os.remove(f)
                if attempt == DOWNLOAD_ATTEMPTS:
                    failed.append(filename)
                else:
                    time.sleep(min(30 * attempt, 300))
    return failed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--i", help="List of Genbank ids of bacteria full genomes")
    parser.add_argument("--o", help="Output path")
    parser.add_argument("--p", help="Minimum percentage identity for BlastP")
    parser.add_argument("--a", help="Alignment of coregenes must be activated")
    parser.add_argument("--z", help="Zip of genbank files")
    parser.add_argument("--f", help="Zip of genome FASTA files")
    parser.add_argument("--s", help="Software to use for pan-genome construction")
    parser.add_argument("--n", help="Name of analysis")
    parser.add_argument("--resume", action="store_true",
                        help="Do not submit: wait for / download the job recorded in <output path>/galaxy_job.json")
    parser.add_argument("--max_hours", type=float, default=96, help="Maximal waiting time for the Galaxy job (hours)")
    args = parser.parse_args()

    with open(CONFIG_YAML, "r") as f:
        conf = yaml.safe_load(f)
    outdir = str(args.o)
    os.makedirs(outdir, exist_ok=True)
    gi = connect(conf)

    if args.resume:
        info = read_job_file(outdir)
        if not info:
            log(f"ERROR: no {JOB_FILE} in {outdir}, nothing to resume")
            sys.exit(1)
        info.setdefault("downloaded", {})
        log("Resuming job", info.get("job_id"), "of history", info.get("history_id"))
    else:
        info = submit(gi, args)
        write_job_file(outdir, info)

    state = wait_for_job(gi, info, outdir, args.max_hours)
    if state is None:
        sys.exit(2)
    if state != "ok":
        log(f"WARNING: the Galaxy job ended in state '{state}': downloading what is available (see the log)")

    print("Downloading results...", flush=True)
    failed = download_outputs(gi, info, outdir)
    if failed:
        log("ERROR: outputs not downloaded:", ", ".join(failed),
            f"- retry with: {sys.executable} {os.path.abspath(__file__)} --resume --o {outdir}")
    info["finished_at"] = datetime.datetime.now().isoformat(timespec="seconds")
    write_job_file(outdir, info)
    print("Done.", flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
