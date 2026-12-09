"""Unit and script tests (pixi run -e test test). The end-to-end pipeline run is separate: pixi run -e test test-pipeline."""
import csv
import glob
import os
import shutil
import subprocess
import sys

import pytest
import yaml

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


# ---------------------------------------------------------------- shell
def test_shellcheck_clean():
    files = sorted(glob.glob(os.path.join(REPO, "setup", "*.sh")) + glob.glob(os.path.join(REPO, "setup", "*.sbatch"))
                   + glob.glob(os.path.join(REPO, "bin", "*.sh")) + glob.glob(os.path.join(REPO, "tests", "*.sh"))
                   + [os.path.join(REPO, "run_slurm.sh"), os.path.join(REPO, "scripts", "build_containers.sh")])
    r = run(["shellcheck", "-S", "warning"] + files)
    assert r.returncode == 0, r.stdout + r.stderr


@pytest.mark.parametrize("script", ["run_setup_lift_test.sh", "run_setup_blacklist_test.sh"])
def test_setup_script_suites(script, tmp_path):
    r = run(["bash", os.path.join(REPO, "tests", script), str(tmp_path / "w")])
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]


# ---------------------------------------------------------------- make_manifest: durations
def write_sheet(path, durations):
    cols = ["Sample ID", "Library Role", "Cell Type / Lineage", "Corresponding Input Sample ID", "Agent",
            "Duration (h)", "Reference Assembly", "Aligner + Version", "Peak Caller Mode"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        w.writerow(["IN1", "input", "X", "", "", "", "GCA_009914755.4_T2T-CHM13v2.0_genomic.fna", "bowtie2 2.5.2", "narrow_peak"])
        for i, d in enumerate(durations):
            w.writerow([f"IP{i}", "IP", "X", "IN1", "DrugA" if i else "Mock", d,
                        "GCA_009914755.4_T2T-CHM13v2.0_genomic.fna", "bowtie2 2.5.2", "narrow_peak"])


def test_manifest_blank_duration_stays_blank(tmp_path):
    sheet = tmp_path / "sheet.tsv"
    write_sheet(sheet, ["NA", "36", "24h"])
    out = tmp_path / "m.tsv"
    r = run([sys.executable, os.path.join(REPO, "setup", "make_manifest.py"), "--sheet", str(sheet),
             "--results-dir", str(tmp_path), "--allow-missing-results", "--out", str(out)])
    assert r.returncode == 0, r.stderr
    rows = list(csv.DictReader(open(out), delimiter="\t"))
    assert [x["hours"] for x in rows] == ["", "36", "24"]


def test_manifest_rejects_nonnumeric_duration(tmp_path):
    sheet = tmp_path / "sheet.tsv"
    write_sheet(sheet, ["overnight"])
    r = run([sys.executable, os.path.join(REPO, "setup", "make_manifest.py"), "--sheet", str(sheet),
             "--results-dir", str(tmp_path), "--allow-missing-results", "--out", str(tmp_path / "m.tsv")])
    assert r.returncode != 0 and "not a number of hours" in r.stderr


# ---------------------------------------------------------------- task_config
def test_task_config_points_at_staged_files_and_clears_the_rest(tmp_path):
    os.chdir(tmp_path)
    (tmp_path / "refs").mkdir()
    (tmp_path / "refs" / "g.fna").write_text(">c\nACGT\n")
    (tmp_path / "bams").mkdir()
    (tmp_path / "bams" / "s1.bam").write_text("x")
    cfg = {"genome_fasta": "/cluster/g.fna", "censat": "/cluster/censat.bb", "known_motif_dbs": ["/cluster/a.meme"],
           "qc": {"mappability_bedgraph": "/cluster/m.bg", "mappability_k": 150}, "bins": {"size": None},
           "extra_plots": {"enabled": True, "coverage_bands": "/cluster/bands.bed"}, "outdir": "/cluster/out"}
    yaml.safe_dump(cfg, open("cfg.yaml", "w"))
    with open("ss.tsv", "w") as fh:
        fh.write("sample_id\tbam_file\tcontrol_bam\tpeaks_file\n")
        fh.write("s1\t/cluster/run/s1.bam\t/cluster/run/in.bam\t/cluster/run/s1_peaks.narrowPeak\n")
    r = run([sys.executable, os.path.join(REPO, "bin", "task_config.py"), "--config", "cfg.yaml", "--samplesheet", "ss.tsv",
             "--ref", "genome_fasta=refs/g.fna", "--staged", "bams", "--set", "bins.size=200",
             "--out-config", "t.yaml", "--out-samplesheet", "t.tsv"])
    assert r.returncode == 0, r.stderr
    t = yaml.safe_load(open("t.yaml"))
    assert t["genome_fasta"] == str(tmp_path / "refs" / "g.fna")
    assert t["censat"] is None and t["known_motif_dbs"] == [] and t["qc"]["mappability_bedgraph"] is None
    assert t["qc"]["mappability_k"] == 150 and t["bins"]["size"] == 200
    assert t["extra_plots"]["enabled"] is False and t["extra_plots"]["coverage_bands"] is None
    assert t["outdir"] == str(tmp_path) and t["manifest"] == str(tmp_path / "t.tsv")
    row = next(csv.DictReader(open("t.tsv"), delimiter="\t"))
    assert row["bam_file"] == str(tmp_path / "bams" / "s1.bam")          # staged: rewritten
    assert row["control_bam"] == "/cluster/run/in.bam"                   # not staged: left as given


def test_task_config_refuses_unknown_or_missing_ref(tmp_path):
    os.chdir(tmp_path)
    yaml.safe_dump({}, open("cfg.yaml", "w"))
    open("ss.tsv", "w").write("sample_id\tbam_file\tpeaks_file\ns1\ta.bam\tp\n")
    base = [sys.executable, os.path.join(REPO, "bin", "task_config.py"), "--config", "cfg.yaml", "--samplesheet",
            "ss.tsv", "--out-config", "t.yaml", "--out-samplesheet", "t.tsv"]
    r = run(base + ["--ref", "not_a_file_key=x"])
    assert r.returncode != 0 and "not a file setting" in r.stderr
    r = run(base + ["--ref", "genome_fasta=refs/missing.fna"])
    assert r.returncode != 0 and "staged file not found" in r.stderr


# ---------------------------------------------------------------- assemble_bins
def make_bins(tmp_path, libs):
    a = tmp_path / "annot"
    a.mkdir()
    (a / "manifest.tsv").write_text("chrom\tlength\tbin_size\tn_bins\nchr1\t1000\t200\t5\n")
    for n in libs:
        d = tmp_path / "libs" / n
        d.mkdir(parents=True)
        (d / "library.json").write_text("{}")
    return a


def test_assemble_bins_links_and_writes_libraries(tmp_path):
    a = make_bins(tmp_path, ["S1", "IN"])
    ss = tmp_path / "s.tsv"
    ss.write_text("sample_id\tbam_file\tcontrol_bam\nS1\t/x/S1.mLb.clN.sorted.bam\t/y/IN.mLb.clN.sorted.bam\n")
    out = tmp_path / "w200"
    r = run([sys.executable, os.path.join(REPO, "bin", "assemble_bins.py"), "--annot", str(a), "--lib",
             str(tmp_path / "libs" / "S1"), str(tmp_path / "libs" / "IN"), "--samplesheet", str(ss), "--out", str(out)])
    assert r.returncode == 0, r.stderr
    assert os.path.islink(out / "manifest.tsv") and os.path.islink(out / "S1")
    rows = list(csv.DictReader(open(out / "libraries.tsv"), delimiter="\t"))
    assert [(x["sample_id"], x["library"], x["name"]) for x in rows] == [("S1", "IP", "S1"), ("S1", "control", "IN")]


def test_assemble_bins_refuses_a_missing_library(tmp_path):
    a = make_bins(tmp_path, ["S1"])
    ss = tmp_path / "s.tsv"
    ss.write_text("sample_id\tbam_file\tcontrol_bam\nS1\t/x/S1.bam\t/y/IN.bam\n")
    r = run([sys.executable, os.path.join(REPO, "bin", "assemble_bins.py"), "--annot", str(a), "--lib",
             str(tmp_path / "libs" / "S1"), "--samplesheet", str(ss), "--out", str(tmp_path / "w200")])
    assert r.returncode != 0 and "no bin signal for: S1 control IN" in r.stderr


# ---------------------------------------------------------------- stage_work
def test_stage_work_link_copies_appended_files(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    (src / "genome.sizes").write_text("chr1\t10\n")
    (src / "rename_log.tsv").write_text("h\n")
    r = run(["bash", os.path.join(REPO, "bin", "stage_work.sh"), "--link", str(src), str(tmp_path / "w" / "annot")])
    assert r.returncode == 0, r.stderr
    assert os.path.islink(tmp_path / "w" / "annot" / "genome.sizes")
    assert not os.path.islink(tmp_path / "w" / "annot" / "rename_log.tsv")
    with open(tmp_path / "w" / "annot" / "rename_log.tsv", "a") as fh:
        fh.write("appended\n")
    assert (src / "rename_log.tsv").read_text() == "h\n"


@pytest.mark.skipif(shutil.which("nextflow") is None, reason="nextflow not on PATH")
def test_nextflow_lint():
    r = run(["nextflow", "lint", "main.nf", "modules", "nextflow.config"], cwd=REPO)
    assert r.returncode == 0 and "had no errors" in r.stdout, r.stdout + r.stderr
