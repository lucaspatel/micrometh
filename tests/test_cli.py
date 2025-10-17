import pytest
import subprocess
import json
from pathlib import Path
import pandas as pd


TEST_BAM = Path(__file__).parent.parent / "data" / "test.bam"


@pytest.fixture
def temp_output_dir(tmp_path):
    return tmp_path / "output"


def test_cli_single_file_parquet(temp_output_dir):
    result = subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-f", "parquet"],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert result.returncode == 0
    assert "Done!" in result.stderr
    assert (temp_output_dir / "test_methylation.parquet").exists()
    assert (temp_output_dir / "test_summary.json").exists()


def test_cli_single_file_csv(temp_output_dir):
    result = subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-f", "csv"],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert result.returncode == 0
    assert "Done!" in result.stderr
    assert (temp_output_dir / "test_methylation.csv").exists()
    assert (temp_output_dir / "test_summary.json").exists()


def test_cli_output_files_created(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert temp_output_dir.exists()
    assert (temp_output_dir / "test_methylation.parquet").exists()
    assert (temp_output_dir / "test_summary.json").exists()


def test_cli_summary_json_structure(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    summary_path = temp_output_dir / "test_summary.json"
    with open(summary_path) as f:
        summary = json.load(f)
    
    assert "input_file" in summary
    assert "output_file" in summary
    assert "statistics" in summary
    
    stats = summary["statistics"]
    assert "total_reads" in stats
    assert "reads_with_methylation" in stats
    assert "total_methylation_sites" in stats
    assert "total_sites_reported" in stats
    assert "min_probability_threshold" in stats
    assert "modification_types" in stats
    
    assert "overall_call_rate" not in stats


def test_cli_invalid_probability(temp_output_dir):
    result = subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-m", "1.5"],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert result.returncode == 1
    assert "min-probability must be between 0.0 and 1.0" in result.stderr


def test_cli_invalid_probability_negative(temp_output_dir):
    result = subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-m", "-0.1"],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert result.returncode == 1
    assert "min-probability must be between 0.0 and 1.0" in result.stderr


def test_cli_custom_probability(temp_output_dir):
    result = subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-m", "0.8"],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert result.returncode == 0
    
    summary_path = temp_output_dir / "test_summary.json"
    with open(summary_path) as f:
        summary = json.load(f)
    
    assert summary["statistics"]["min_probability_threshold"] == 0.8


def test_cli_multiple_bam_files(temp_output_dir):
    result = subprocess.run(
        ["python", "main.py", str(TEST_BAM), str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert result.returncode == 0
    assert "Processing 2 BAM file(s)" in result.stderr


def test_cli_stderr_output(temp_output_dir):
    result = subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert "Processing: " in result.stderr
    assert "Reads: " in result.stderr
    assert "Total methylation sites: " in result.stderr
    assert "Sites reported" in result.stderr
    assert "Modification types:" in result.stderr
    assert "A+a." in result.stderr
    assert "C+m?" in result.stderr
    assert "T+a." in result.stderr


def test_cli_creates_output_directory(tmp_path):
    output_dir = tmp_path / "new_directory" / "nested"
    
    result = subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(output_dir)],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert result.returncode == 0
    assert output_dir.exists()
    assert (output_dir / "test_methylation.parquet").exists()
