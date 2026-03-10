"""Tests for the post-cofolding refinement pipeline.

Fetches 1UBQ from RCSB and runs the full pipeline.
"""

import json
import os
import tempfile
from pathlib import Path
from urllib.request import urlretrieve

import pytest


@pytest.fixture(scope="session")
def ubq_pdb(tmp_path_factory):
    """Download 1UBQ PDB from RCSB."""
    tmpdir = tmp_path_factory.mktemp("structures")
    pdb_path = tmpdir / "1ubq.pdb"
    url = "https://files.rcsb.org/download/1UBQ.pdb"
    urlretrieve(url, str(pdb_path))
    assert pdb_path.exists(), "Failed to download 1UBQ"
    return str(pdb_path)


@pytest.fixture(scope="session")
def work_dir(tmp_path_factory):
    return str(tmp_path_factory.mktemp("workdir"))


class TestPDBFixer:
    def test_fix_structure(self, ubq_pdb, work_dir):
        from pipeline.fix import fix_structure

        output = os.path.join(work_dir, "fixed.pdb")
        result = fix_structure(ubq_pdb, output, ph=7.4)

        assert os.path.exists(output)
        assert result["stage"] == "pdbfixer"
        assert result["ph"] == 7.4
        assert os.path.getsize(output) > 0


class TestMinimize:
    def test_minimize_structure(self, work_dir):
        from pipeline.minimize import minimize_structure

        input_pdb = os.path.join(work_dir, "fixed.pdb")
        if not os.path.exists(input_pdb):
            pytest.skip("fixed.pdb not available (run fix test first)")

        output = os.path.join(work_dir, "minimized.pdb")
        result = minimize_structure(input_pdb, output, max_steps=500)

        assert os.path.exists(output)
        assert result["stage"] == "minimize"
        assert result["energy_after_kj_mol"] <= result["energy_before_kj_mol"]


class TestRelax:
    def test_relax_structure(self, work_dir):
        from pipeline.relax import relax_structure

        input_pdb = os.path.join(work_dir, "minimized.pdb")
        if not os.path.exists(input_pdb):
            pytest.skip("minimized.pdb not available (run minimize test first)")

        output = os.path.join(work_dir, "relaxed.pdb")
        result = relax_structure(input_pdb, output, cycles=1)

        assert os.path.exists(output)
        assert result["stage"] == "fastrelax"
        assert "score_before" in result
        assert "score_after" in result


class TestValidation:
    def test_validate_structure(self, work_dir):
        from pipeline.validate import validate_structure

        # Use whatever final structure is available
        for name in ("relaxed.pdb", "minimized.pdb", "fixed.pdb"):
            pdb = os.path.join(work_dir, name)
            if os.path.exists(pdb):
                break
        else:
            pytest.skip("No refined PDB available")

        result = validate_structure(pdb)

        assert result["stage"] == "validation"
        assert "total_score_REU" in result
        assert "fa_rep" in result
        assert "fa_rep_per_residue" in result
        assert result["n_residues"] > 0


class TestFullPipeline:
    def test_full_pipeline(self, ubq_pdb, tmp_path):
        """Run the full pipeline end-to-end on 1UBQ."""
        import subprocess
        import sys

        output_pdb = str(tmp_path / "refined.pdb")
        report_json = str(tmp_path / "refinement_report.json")

        env = os.environ.copy()
        env["PYTHONIOENCODING"] = "utf-8"
        result = subprocess.run(
            [
                sys.executable, "refine.py",
                ubq_pdb,
                "--output", output_pdb,
                "--ph", "7.4",
                "--relax-cycles", "1",
                "--validate",
                "--report", report_json,
            ],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=600,
            env=env,
            cwd=str(Path(__file__).parent.parent),
        )

        print(result.stdout)
        if result.returncode != 0:
            print(result.stderr)

        assert result.returncode == 0, f"Pipeline failed: {result.stderr}"
        assert os.path.exists(output_pdb), "refined.pdb not created"
        assert os.path.getsize(output_pdb) > 0, "refined.pdb is empty"

        assert os.path.exists(report_json), "report not created"
        with open(report_json) as f:
            report = json.load(f)

        assert "stages" in report
        assert "input" in report
        assert "output" in report

        stage_names = [s["stage"] for s in report["stages"]]
        assert "pdbfixer" in stage_names
        assert "minimize" in stage_names
        assert "fastrelax" in stage_names
        assert "validation" in stage_names
