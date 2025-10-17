import pytest
import subprocess
import json
from pathlib import Path
import pandas as pd


TEST_BAM = Path(__file__).parent.parent / "data" / "test.bam"


@pytest.fixture
def temp_output_dir(tmp_path):
    return tmp_path / "output"


def test_csv_output_format(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-f", "csv"],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    csv_path = temp_output_dir / "test_methylation.csv"
    df = pd.read_csv(csv_path)
    
    expected_columns = [
        "read_name", "contig", "read_start", "read_end", "strand",
        "base_position", "reference_position", "modified_base",
        "modification_type", "probability"
    ]
    
    assert list(df.columns) == expected_columns
    assert len(df) > 0


def test_parquet_output_format(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-f", "parquet"],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    parquet_path = temp_output_dir / "test_methylation.parquet"
    df = pd.read_parquet(parquet_path)
    
    expected_columns = [
        "read_name", "contig", "read_start", "read_end", "strand",
        "base_position", "reference_position", "modified_base",
        "modification_type", "probability"
    ]
    
    assert list(df.columns) == expected_columns
    assert len(df) > 0


def test_summary_json_schema(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    summary_path = temp_output_dir / "test_summary.json"
    with open(summary_path) as f:
        summary = json.load(f)
    
    assert isinstance(summary["input_file"], str)
    assert isinstance(summary["output_file"], str)
    assert isinstance(summary["statistics"], dict)
    
    stats = summary["statistics"]
    assert isinstance(stats["total_reads"], int)
    assert isinstance(stats["reads_with_methylation"], int)
    assert isinstance(stats["total_methylation_sites"], int)
    assert isinstance(stats["total_sites_reported"], int)
    assert isinstance(stats["min_probability_threshold"], float)
    assert isinstance(stats["modification_types"], dict)


def test_call_rate_per_modification(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    summary_path = temp_output_dir / "test_summary.json"
    with open(summary_path) as f:
        summary = json.load(f)
    
    mod_types = summary["statistics"]["modification_types"]
    
    assert "A+a." in mod_types
    assert "C+m?" in mod_types
    assert "T+a." in mod_types
    
    for mod_key, mod_stats in mod_types.items():
        assert "total_sites" in mod_stats
        assert "sites_reported" in mod_stats
        assert "call_rate" in mod_stats
        
        assert isinstance(mod_stats["total_sites"], int)
        assert isinstance(mod_stats["sites_reported"], int)
        assert isinstance(mod_stats["call_rate"], float)
        
        assert 0.0 <= mod_stats["call_rate"] <= 1.0


def test_no_overall_call_rate(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    summary_path = temp_output_dir / "test_summary.json"
    with open(summary_path) as f:
        summary = json.load(f)
    
    assert "overall_call_rate" not in summary["statistics"]


def test_csv_data_integrity(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-f", "csv", "-m", "0.5"],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    csv_path = temp_output_dir / "test_methylation.csv"
    df = pd.read_csv(csv_path)
    
    assert all(df['probability'] >= 0.5)
    assert df['modified_base'].isin(['A', 'C', 'G', 'T']).all()
    assert df['strand'].isin(['+', '-']).all()
    assert (df['base_position'] >= 0).all()


def test_parquet_compression(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-f", "parquet"],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    parquet_path = temp_output_dir / "test_methylation.parquet"
    
    assert parquet_path.exists()
    
    file_size = parquet_path.stat().st_size
    assert file_size > 0


def test_csv_and_parquet_equivalence(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir / "csv"), "-f", "csv"],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir / "parquet"), "-f", "parquet"],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    df_csv = pd.read_csv(temp_output_dir / "csv" / "test_methylation.csv")
    df_parquet = pd.read_parquet(temp_output_dir / "parquet" / "test_methylation.parquet")
    
    assert len(df_csv) == len(df_parquet)
    assert list(df_csv.columns) == list(df_parquet.columns)


def test_summary_matches_data(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir), "-f", "csv"],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    df = pd.read_csv(temp_output_dir / "test_methylation.csv")
    
    with open(temp_output_dir / "test_summary.json") as f:
        summary = json.load(f)
    
    stats = summary["statistics"]
    
    assert len(df) == stats["total_sites_reported"]
    
    for mod_key, mod_stats in stats["modification_types"].items():
        base, mod_type = mod_key.split("+", 1)
        df_subset = df[(df['modified_base'] == base) & (df['modification_type'] == mod_type)]
        assert len(df_subset) == mod_stats["sites_reported"]


def test_output_file_names(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    expected_files = ["test_methylation.parquet", "test_summary.json"]
    actual_files = [f.name for f in temp_output_dir.iterdir()]
    
    assert set(expected_files) == set(actual_files)


def test_json_valid_format(temp_output_dir):
    subprocess.run(
        ["python", "main.py", str(TEST_BAM), "-o", str(temp_output_dir)],
        capture_output=True,
        cwd=Path(__file__).parent.parent
    )
    
    summary_path = temp_output_dir / "test_summary.json"
    
    with open(summary_path) as f:
        content = f.read()
    
    json_obj = json.loads(content)
    assert json_obj is not None
