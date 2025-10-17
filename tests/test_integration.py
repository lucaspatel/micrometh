import pytest
from pathlib import Path
import pandas as pd
from main import process_single_bam


TEST_BAM = Path(__file__).parent.parent / "data" / "test.bam"


def test_process_single_bam():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    assert isinstance(df, pd.DataFrame)
    assert stats.total_reads == 1000
    assert stats.reads_with_methylation == 986
    assert stats.total_sites == 638768


def test_process_single_bam_correct_columns():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    expected_columns = [
        "read_name", "contig", "read_start", "read_end", "strand",
        "base_position", "reference_position", "modified_base",
        "modification_type", "probability"
    ]
    
    assert list(df.columns) == expected_columns


def test_min_probability_filter_low():
    df_low, stats_low = process_single_bam(str(TEST_BAM), min_probability=0.3)
    df_high, stats_high = process_single_bam(str(TEST_BAM), min_probability=0.8)
    
    assert len(df_low) > len(df_high)
    assert stats_low.total_sites_reported > stats_high.total_sites_reported


def test_min_probability_filter_threshold():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.7)
    
    assert all(df['probability'] >= 0.7)


def test_min_probability_extreme_values():
    df_zero, stats_zero = process_single_bam(str(TEST_BAM), min_probability=0.0)
    df_one, stats_one = process_single_bam(str(TEST_BAM), min_probability=1.0)
    
    assert stats_zero.total_sites_reported == stats_zero.total_sites
    assert len(df_one) == 0 or all(df_one['probability'] == 1.0)


def test_modification_type_statistics():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    assert "A+a." in stats.mod_type_stats
    assert "C+m?" in stats.mod_type_stats
    assert "T+a." in stats.mod_type_stats
    
    assert len(stats.mod_type_stats) == 3


def test_modification_type_call_rates():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    a_stats = stats.mod_type_stats["A+a."]
    c_stats = stats.mod_type_stats["C+m?"]
    t_stats = stats.mod_type_stats["T+a."]
    
    assert a_stats.total_sites == 24601
    assert a_stats.sites_reported == 24601
    assert a_stats.call_rate == 1.0
    
    assert c_stats.total_sites == 597647
    assert c_stats.sites_reported == 44782
    assert c_stats.call_rate == pytest.approx(0.0749, abs=0.0001)
    
    assert t_stats.total_sites == 16520
    assert t_stats.sites_reported == 16520
    assert t_stats.call_rate == 1.0


def test_modification_type_totals_sum():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    manual_total = sum(mod_stats.total_sites for mod_stats in stats.mod_type_stats.values())
    assert stats.total_sites == manual_total
    
    manual_reported = sum(mod_stats.sites_reported for mod_stats in stats.mod_type_stats.values())
    assert stats.total_sites_reported == manual_reported


def test_dataframe_matches_stats():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    assert len(df) == stats.total_sites_reported
    
    for mod_key, mod_stats in stats.mod_type_stats.items():
        base, mod_type = mod_key.split("+", 1)
        df_subset = df[(df['modified_base'] == base) & (df['modification_type'] == mod_type)]
        assert len(df_subset) == mod_stats.sites_reported


def test_strand_information():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    assert set(df['strand'].unique()).issubset({'+', '-'})


def test_file_not_found():
    with pytest.raises(FileNotFoundError):
        process_single_bam("nonexistent.bam", min_probability=0.5)
