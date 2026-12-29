import importlib.util
from pathlib import Path


MODULE_PATH = Path(__file__).parents[1] / "3_Complete_batch_docking.py"
SPEC = importlib.util.spec_from_file_location("complete_batch_docking", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


def test_completed_trace_jobs_reads_successes_only(tmp_path):
    trace = tmp_path / "vina_memory_trace.tsv"
    trace.write_text(
        "ligand\treceptor\tseed\tpeak_rss_mb\telapsed_seconds\tstatus\treason\n"
        "lig_a.pdbqt\tframe_a.pdbqt\t11\t100\t2\tsuccess\t\n"
        "lig_b.pdbqt\tframe_a.pdbqt\t12\t100\t2\tfailed\ttimeout\n",
        encoding="utf-8",
    )

    assert MODULE._completed_trace_jobs(trace) == {
        ("frame_a.pdbqt", "lig_a.pdbqt", "11")
    }


def test_completed_trace_jobs_missing_file_is_empty(tmp_path):
    assert MODULE._completed_trace_jobs(tmp_path / "missing.tsv") == set()
