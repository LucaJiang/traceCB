"""Shared figure paths exported by ``source scripts/config.sh``.

Repository-relative fallbacks allow imports without access to the full datasets.
Input loaders validate the files they actually need, with configuration guidance.
"""

import os
from pathlib import Path


def configured_path(variable, default):
    return Path(os.environ.get(variable) or default).expanduser().resolve()


REPO_ROOT = configured_path("TRACECB_REPO_ROOT", Path(__file__).resolve().parents[2])
DATA_ROOT = configured_path("TRACECB_DATA_ROOT", REPO_ROOT / "data")
OUTPUT_ROOT = configured_path("TRACECB_OUTPUT_ROOT", REPO_ROOT / "results")
STUDY_ROOT = configured_path("TRACECB_STUDY_ROOT", DATA_ROOT / "traceCB")
POPULATION = os.environ.get("TARGET_POPULATION", "EAS")
TISSUE_SOURCE = os.environ.get("TISSUE_SOURCE", "eQTLGen")
STUDY_DIR = configured_path(
    "TRACECB_STUDY_DIR",
    STUDY_ROOT / f"{POPULATION}_{TISSUE_SOURCE}",
)
FIGURE_DIR = configured_path(
    "TRACECB_FIGURE_DIR", OUTPUT_ROOT / "figures" / f"{POPULATION}_{TISSUE_SOURCE}"
)
METADATA_FILE = configured_path(
    "TRACECB_FIGURE_METADATA",
    REPO_ROOT / "src/figures/metadata.json",
)
GENE_ANNOTATION = configured_path(
    "TRACECB_GTEX_GENE_ANNOTATION",
    DATA_ROOT / "GTEx/gencode.v26.GRCh38.genes.gtf",
)
GTEX_LOOKUP = configured_path(
    "TRACECB_GTEX_LOOKUP",
    DATA_ROOT / "GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table2017.48.22.txt.gz",
)
ONEK1K_FILE = configured_path(
    "TRACECB_ONEK1K_FILE",
    STUDY_ROOT / "onek1k_supp/onek1k_esnp.csv",
)
OASIS_DIR = configured_path(
    "TRACECB_OASIS_DIR",
    DATA_ROOT / "hum0197/eQTL_summary_statistics",
)
CIMA_DIR = configured_path("TRACECB_CIMA_DIR", DATA_ROOT / "CIMA")
CIMA_LEAD_EQTL = configured_path(
    "TRACECB_CIMA_LEAD_EQTL",
    CIMA_DIR / "xQTL/CIMA_Lead_cis-xQTL.csv",
)
CIMA_CELL_TYPES = configured_path(
    "TRACECB_CIMA_CELL_TYPES",
    CIMA_DIR / "Cell_Atlas/CIMA_Cell_Type_Level_and_Marker.xlsx",
)
REPLICATION_EGENES = configured_path(
    "TRACECB_REPLICATION_EGENES",
    DATA_ROOT / "hum0343/hum0343_eGene.csv",
)
REPLICATION_ESNPS = configured_path(
    "TRACECB_REPLICATION_ESNPS",
    DATA_ROOT / "hum0343/hum0343_eSNP.csv",
)
CELL_PROPORTIONS = configured_path(
    "TRACECB_CELL_PROPORTIONS",
    STUDY_ROOT / "cell_type_proportion/ind_celltype_proportion.csv",
)
AFR_STUDY_DIR = configured_path(
    "TRACECB_AFR_STUDY_DIR",
    STUDY_ROOT / f"AFR_{TISSUE_SOURCE}",
)
AFR_FIGURE_DIR = configured_path("TRACECB_AFR_FIGURE_DIR", FIGURE_DIR / "afr")
ESNP_REPLICATION_DIR = configured_path(
    "TRACECB_ESNP_REPLICATION_DIR",
    FIGURE_DIR / "esnp_replication",
)
TIMING_FILE = configured_path(
    "TRACECB_TIMING_FILE",
    REPO_ROOT / "tmp/timing/summary_timing.csv",
)
COLOC_INPUT_DIR = configured_path("TRACECB_COLOC_INPUT_DIR", STUDY_ROOT / "coloc")
COLOC_DIR = configured_path(
    "TRACECB_COLOC_DIR",
    OUTPUT_ROOT / f"{POPULATION}_{TISSUE_SOURCE}/coloc",
)
COLOC_GENES = configured_path(
    "TRACECB_COLOC_GENES",
    COLOC_INPUT_DIR / "bcx/bcx_mon.closest.protein_coding.bed",
)
COLOC_REPLICATION = configured_path(
    "TRACECB_COLOC_REPLICATION",
    COLOC_DIR / "replication.csv",
)
COLOC_FIGURE_DIR = configured_path("TRACECB_COLOC_FIGURE_DIR", FIGURE_DIR / "coloc")


def require_files(paths, variable):
    """Reject incomplete datasets before treating absent records as negatives."""
    missing = [str(path) for path in paths if not Path(path).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing input file(s) for {variable}:\n  " + "\n  ".join(missing)
            + "\nRun 'source scripts/config.sh' from the repository root, then rerun "
            "this Python script in the same shell. If files are still missing, "
            f"check {variable} in scripts/config.sh."
        )


def require_file(path, variable):
    require_files([path], variable)
    return path


def configure(cohort, *, data_root, result_root, output_dir):
    """Set every cohort-dependent path before importing experiment modules.

    Use a fresh notebook kernel for each cohort. Corrected inputs and presentation
    outputs have separate roots so generating figures never replaces fit results.
    """
    if cohort not in {"EAS_eQTLGen", "EAS_GTEx", "AFR_eQTLGen"}:
        raise ValueError(f"Unsupported manuscript cohort: {cohort}")
    import importlib
    import sys
    if "figures.utils" in sys.modules:
        raise RuntimeError("Configure paths before importing experiments; restart the kernel.")
    data_root, result_root, output_dir = map(Path, (data_root, result_root, output_dir))
    population, tissue = cohort.split("_", 1)
    values = {
        "TARGET_POPULATION": population, "TISSUE_SOURCE": tissue,
        "TRACECB_DATA_ROOT": data_root, "TRACECB_OUTPUT_ROOT": output_dir,
        "TRACECB_STUDY_ROOT": result_root / "results/real_data",
        "TRACECB_STUDY_DIR": result_root / "results/real_data" / cohort,
        "TRACECB_FIGURE_DIR": output_dir,
        "TRACECB_ONEK1K_FILE": data_root / "traceCB/onek1k_supp/onek1k_esnp.csv",
        "TRACECB_CELL_PROPORTIONS": data_root / "traceCB/cell_type_proportion/ind_celltype_proportion.csv",
        "TRACECB_AFR_STUDY_DIR": result_root / "results/real_data/AFR_eQTLGen",
        "TRACECB_AFR_FIGURE_DIR": output_dir,
        "TRACECB_COLOC_INPUT_DIR": data_root / "traceCB/coloc",
        "TRACECB_COLOC_DIR": result_root / "results/real_data" / cohort / "coloc",
        "TRACECB_COLOC_REPLICATION": result_root / "results/downstream/replication.csv",
        "TRACECB_COLOC_FIGURE_DIR": output_dir / "coloc",
        "TRACECB_ESNP_REPLICATION_DIR": result_root / "results/figures" / cohort / "esnp_replication",
        "TRACECB_TIMING_FILE": result_root / "results/figures" / cohort / "summary_timing.csv",
    }
    for key, value in values.items():
        os.environ[key] = str(value)
    output_dir.mkdir(parents=True, exist_ok=True)
    importlib.reload(sys.modules[__name__])
    return output_dir


def check_cohort(cohort):
    """Reject a call whose cohort differs from the configured notebook inputs."""
    actual = f"{POPULATION}_{TISSUE_SOURCE}"
    if cohort != actual or STUDY_DIR.name != cohort:
        raise ValueError(f"Requested {cohort}, configured {actual} at {STUDY_DIR}")


def run_original_r(script, *, output_dir, expected, variables=None):
    """Run an original manuscript R script and return only freshly made PDFs.

    Rscript and private compatible libraries are configured by the caller via
    TRACECB_RSCRIPT and R_LIBS. Logs and provenance stay with external outputs.
    """
    import hashlib
    import json
    import subprocess
    import time
    repo = Path(__file__).resolve().parents[2]
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update({str(k): str(v) for k, v in (variables or {}).items()})
    env["TRACECB_REPO_ROOT"] = str(repo)
    source = repo / "src/figures" / script
    command = [env.get("TRACECB_RSCRIPT", "Rscript"), "--vanilla", str(source)]
    paths = [output_dir / name for name in expected]
    before = {p: p.stat().st_mtime_ns if p.exists() else None for p in paths}
    log = output_dir / (Path(script).stem + ".log")
    started = time.time_ns()
    with log.open("w") as stream:
        result = subprocess.run(command, env=env, cwd=output_dir,
                                stdout=stream, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        raise RuntimeError(f"Original R figure failed ({result.returncode}); see {log}")
    for path in paths:
        if not path.is_file() or path.stat().st_mtime_ns == before[path]:
            raise RuntimeError(f"R script did not freshly generate {path}; see {log}")
    evidence = dict(script=str(source), source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                    command=command, r_libraries=env.get("R_LIBS", ""), started_ns=started,
                    artifacts=[str(p) for p in paths])
    (output_dir / (Path(script).stem + ".json")).write_text(json.dumps(evidence, indent=2))
    return paths
