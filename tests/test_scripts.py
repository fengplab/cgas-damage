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
    ss.write_text("sample_id\tbam_file\tcontrol_bam\tbam_library\tcontrol_library\n"
                  "S1\t/x/S1.mLb.clN.sorted.bam\t/y/IN.mLb.clN.sorted.bam\tS1\tIN\n")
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
    ss.write_text("sample_id\tbam_file\tcontrol_bam\tbam_library\tcontrol_library\nS1\t/x/S1.bam\t/y/IN.bam\tS1\tIN\n")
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


def test_assemble_bins_refuses_a_sheet_without_library_columns(tmp_path):
    a = make_bins(tmp_path, ["S1", "IN"])
    ss = tmp_path / "s.tsv"
    ss.write_text("sample_id\tbam_file\tcontrol_bam\nS1\t/x/S1.bam\t/y/IN.bam\n")
    r = run([sys.executable, os.path.join(REPO, "bin", "assemble_bins.py"), "--annot", str(a), "--lib",
             str(tmp_path / "libs" / "S1"), str(tmp_path / "libs" / "IN"), "--samplesheet", str(ss), "--out", str(tmp_path / "w")])
    assert r.returncode != 0 and "no bam_library column" in r.stderr


# ---------------------------------------------------------------- library names (setup/resolve_samplesheet.py)
sys.path.insert(0, os.path.join(REPO, "setup"))
import resolve_samplesheet as rs  # noqa: E402


def test_library_names_keep_unique_names_and_split_shared_ones():
    R = "/n/results"
    ip = f"{R}/MDA_Cis_IP/bowtie2/merged_library/MDA_Cis_18h_IP_REP1.mLb.clN.sorted.bam"
    cis = f"{R}/MDA_Cis_IP/bowtie2/merged_library/MDAinput_REP1.mLb.clN.sorted.bam"
    tax = f"{R}/MDA_Tax_IP/bowtie2/merged_library/MDAinput_REP1.mLb.clN.sorted.bam"
    u937 = f"{R}/U937_Dox_IP/bowtie2/merged_library/U937input_REP1.mLb.clN.sorted.bam"
    names, groups = rs.library_names([ip, cis, tax, u937, cis])
    assert names == {ip: "MDA_Cis_18h_IP_REP1", cis: "MDAinput_REP1__MDA_Cis_IP", tax: "MDAinput_REP1__MDA_Tax_IP",
                     u937: "U937input_REP1"}
    assert groups == {"MDAinput_REP1": sorted([cis, tax])}


def resolver_case(tmp_path, stale):
    """Two run folders, each with an IP and a different input BAM of one file name; explicit-path sheet."""
    fa = tmp_path / "g.fna"
    fa.write_text(">c1\n" + "ACGT" * 50 + "\n")
    (tmp_path / "g.fna.fai").write_text("c1\t200\t4\t200\t201\n")
    (tmp_path / "g.sizes").write_text("c1\t200\n")
    rows = []
    for rn in ("runX", "runY"):
        d = tmp_path / "results" / rn
        d.mkdir(parents=True)
        for f, body in ((f"{rn}_IP.mLb.clN.sorted.bam", rn), ("IN.mLb.clN.sorted.bam", rn * 2)):
            (d / f).write_text(body)
            (d / (f + ".bai")).write_text("i")
        (d / f"{rn}_peaks.narrowPeak").write_text("c1\t10\t50\tp\t1\t.\t1\t1\t1\t20\n")
        rows.append([f"{rn}_IP", "r1", "", "IN", "X", str(d / f"{rn}_IP.mLb.clN.sorted.bam"),
                     str(d / "IN.mLb.clN.sorted.bam"), str(d / f"{rn}_peaks.narrowPeak")])
    if stale:   # runY's input was rewritten after it was indexed
        bam = tmp_path / "results" / "runY" / "IN.mLb.clN.sorted.bam"
        t = os.path.getmtime(bam)
        os.utime(str(bam) + ".bai", (t - 3600, t - 3600))
    man = tmp_path / "manifest.tsv"
    with open(man, "w") as fh:
        fh.write("sample_id\trun_id\tresults_dir\tcontrol_id\tcell_type\tbam_file\tcontrol_bam\tpeaks_file\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    cfg = tmp_path / "cfg.yaml"
    yaml.safe_dump({"genome_build": "SYN", "genome_fasta": str(fa), "chrom_sizes": str(tmp_path / "g.sizes"),
                    "outdir": str(tmp_path / "o"), "categorical_covariates": ["cell_type"]}, open(cfg, "w"))
    return run([sys.executable, os.path.join(REPO, "setup", "resolve_samplesheet.py"), "--config", str(cfg),
                "--manifest", str(man), "--out", str(tmp_path / "ss.tsv")])


def test_resolver_gives_each_ip_its_own_runs_input(tmp_path):
    r = resolver_case(tmp_path, stale=False)
    assert r.returncode == 0, r.stdout + r.stderr
    ss = {x["sample_id"]: x for x in csv.DictReader(open(tmp_path / "ss.tsv"), delimiter="\t")}
    assert ss["runX_IP"]["control_library"] == "IN__runX" and ss["runY_IP"]["control_library"] == "IN__runY"
    assert ss["runX_IP"]["bam_library"] == "runX_IP"
    assert "2 different BAMs are named IN" in r.stdout and "2 input libraries" in r.stdout


def test_resolver_refuses_an_index_older_than_its_bam(tmp_path):
    r = resolver_case(tmp_path, stale=True)
    assert r.returncode != 0 and "index is older than the BAM" in r.stderr
    assert not (tmp_path / "ss.tsv").exists()


# ---------------------------------------------------------------- stage_bams / task_config --staged-libs
def test_stage_bams_links_by_library_and_checks_pairing(tmp_path):
    os.chdir(tmp_path)
    for i in (1, 2):
        os.makedirs(f"bam_in/{i}"); os.makedirs(f"bai_in/{i}")
        open(f"bam_in/{i}/IN.bam", "w").write(str(i)); open(f"bai_in/{i}/IN.bam.bai", "w").write("i")
    r = run([sys.executable, os.path.join(REPO, "bin", "stage_bams.py"), "--out", "bams", "--names", "IN__a", "IN__b",
             "--bams", "bam_in/1/IN.bam", "bam_in/2/IN.bam", "--bais", "bai_in/1/IN.bam.bai", "bai_in/2/IN.bam.bai"])
    assert r.returncode == 0, r.stderr
    assert open("bams/IN__a.bam").read() == "1" and open("bams/IN__b.bam").read() == "2"
    assert os.path.exists("bams/IN__b.bam.bai")
    r = run([sys.executable, os.path.join(REPO, "bin", "stage_bams.py"), "--out", "b2", "--names", "A",
             "--bams", "bam_in/1/IN.bam", "--bais", "bai_in/1/OTHER.bam.bai"])
    assert r.returncode != 0 and "not the index of" in r.stderr


def test_task_config_staged_libs_matches_by_library_not_file_name(tmp_path):
    os.chdir(tmp_path)
    os.makedirs("bams")
    for n in ("S1", "S2", "IN__a", "IN__b"):
        open(f"bams/{n}.bam", "w").write(n)
    yaml.safe_dump({}, open("cfg.yaml", "w"))
    with open("ss.tsv", "w") as fh:
        fh.write("sample_id\tbam_file\tcontrol_bam\tpeaks_file\tbam_library\tcontrol_library\n")
        fh.write("S1\t/r/a/S1.bam\t/r/a/IN.bam\tp1\tS1\tIN__a\n")
        fh.write("S2\t/r/b/S2.bam\t/r/b/IN.bam\tp2\tS2\tIN__b\n")
    base = [sys.executable, os.path.join(REPO, "bin", "task_config.py"), "--config", "cfg.yaml", "--samplesheet", "ss.tsv",
            "--staged-libs", "bams", "--out-config", "t.yaml", "--out-samplesheet", "t.tsv"]
    r = run(base)
    assert r.returncode == 0, r.stderr
    rows = {x["sample_id"]: x for x in csv.DictReader(open("t.tsv"), delimiter="\t")}
    assert rows["S1"]["control_bam"].endswith("bams/IN__a.bam") and rows["S2"]["control_bam"].endswith("bams/IN__b.bam")
    os.remove("bams/IN__b.bam")
    r = run(base)
    assert r.returncode != 0 and "not staged" in r.stderr
