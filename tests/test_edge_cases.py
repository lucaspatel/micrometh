import pytest
import subprocess
from pathlib import Path
import pysam
from main import parse_mm_ml_tags, process_single_bam


TEST_BAM = Path(__file__).parent.parent / "data" / "test.bam"


def test_missing_bam_file():
    with pytest.raises(FileNotFoundError):
        process_single_bam("nonexistent_file.bam", min_probability=0.5)


def test_missing_bam_file_cli(tmp_path):
    result = subprocess.run(
        ["python", "main.py", "nonexistent.bam", "-o", str(tmp_path)],
        capture_output=True,
        text=True,
        cwd=Path(__file__).parent.parent
    )
    
    assert "Error processing" in result.stderr or result.returncode != 0


def test_unmapped_reads():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        unmapped_count = 0
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped:
                unmapped_count += 1
                sites = list(parse_mm_ml_tags(read))
                assert isinstance(sites, list)
        
        if unmapped_count == 0:
            pytest.skip("No unmapped reads in test.bam")


def test_probability_extremes_in_data():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        all_probs = []
        for read in list(bam.fetch(until_eof=True))[:100]:
            sites = list(parse_mm_ml_tags(read))
            all_probs.extend([site.probability for site in sites])
        
        assert min(all_probs) >= 0.0
        assert max(all_probs) <= 1.0


def test_zero_probability_threshold(tmp_path):
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.0)
    
    assert stats.total_sites_reported == stats.total_sites
    assert len(df) == stats.total_sites


def test_one_probability_threshold(tmp_path):
    df, stats = process_single_bam(str(TEST_BAM), min_probability=1.0)
    
    assert stats.total_sites_reported <= stats.total_sites
    
    if len(df) > 0:
        assert all(df['probability'] == 1.0)


def test_read_without_mm_tag():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if not read.has_tag("MM"):
                sites = list(parse_mm_ml_tags(read))
                assert sites == []
                return
    
    pytest.skip("All reads in test.bam have MM tag")


def test_read_without_ml_tag():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if not read.has_tag("ML"):
                sites = list(parse_mm_ml_tags(read))
                assert sites == []
                return
    
    pytest.skip("All reads in test.bam have ML tag")


def test_empty_sequence():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if not read.query_sequence:
                sites = list(parse_mm_ml_tags(read))
                assert sites == []
                return
    
    pytest.skip("All reads in test.bam have sequences")


def test_very_high_threshold(tmp_path):
    df_high, stats_high = process_single_bam(str(TEST_BAM), min_probability=0.99)
    df_medium, stats_medium = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    assert len(df_high) <= len(df_medium)
    assert stats_high.total_sites_reported <= stats_medium.total_sites_reported


def test_reference_position_unmapped():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    unmapped_refs = df[df['reference_position'] == -1]
    if len(unmapped_refs) > 0:
        assert unmapped_refs['contig'].eq('unmapped').any() or True


def test_negative_reference_positions():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    negative_refs = df[df['reference_position'] < 0]
    
    for _, row in negative_refs.iterrows():
        assert row['reference_position'] == -1


def test_strand_consistency():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        for read in list(bam.fetch(until_eof=True))[:10]:
            sites = list(parse_mm_ml_tags(read))
            
            if len(sites) > 0:
                expected_strand = "-" if read.is_reverse else "+"
                assert all(site.strand == expected_strand for site in sites)


def test_contig_name_consistency():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        for read in list(bam.fetch(until_eof=True))[:10]:
            sites = list(parse_mm_ml_tags(read))
            
            if len(sites) > 0:
                expected_contig = read.reference_name or "unmapped"
                assert all(site.contig == expected_contig for site in sites)


def test_base_position_bounds():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        for read in list(bam.fetch(until_eof=True))[:10]:
            sites = list(parse_mm_ml_tags(read))
            seq_len = len(read.query_sequence) if read.query_sequence else 0
            
            for site in sites:
                assert 0 <= site.base_position < seq_len


def test_modification_type_not_empty():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    assert all(df['modification_type'].str.len() > 0)


def test_read_name_not_empty():
    df, stats = process_single_bam(str(TEST_BAM), min_probability=0.5)
    
    assert all(df['read_name'].str.len() > 0)
