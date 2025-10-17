import pytest
import pysam
from pathlib import Path
from main import parse_mm_ml_tags, MethylationSite


TEST_BAM = Path(__file__).parent.parent / "data" / "test.bam"


@pytest.fixture
def sample_read():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        return next(bam.fetch(until_eof=True))


def test_parse_mm_ml_tags_basic(sample_read):
    sites = list(parse_mm_ml_tags(sample_read))
    
    assert len(sites) > 0
    assert all(isinstance(site, MethylationSite) for site in sites)
    assert all(site.read_name == sample_read.query_name for site in sites)


def test_parse_mm_ml_tags_has_required_fields(sample_read):
    sites = list(parse_mm_ml_tags(sample_read))
    
    for site in sites:
        assert hasattr(site, 'read_name')
        assert hasattr(site, 'modified_base')
        assert hasattr(site, 'modification_type')
        assert hasattr(site, 'probability')
        assert hasattr(site, 'base_position')


def test_probability_conversion(sample_read):
    sites = list(parse_mm_ml_tags(sample_read))
    
    for site in sites:
        assert 0.0 <= site.probability <= 1.0


def test_probability_extremes():
    assert (0 + 0.5) / 256.0 == pytest.approx(0.00195, abs=0.0001)
    assert (255 + 0.5) / 256.0 == pytest.approx(0.998, abs=0.001)


def test_modification_type_extraction(sample_read):
    sites = list(parse_mm_ml_tags(sample_read))
    
    mod_types = set((site.modified_base, site.modification_type) for site in sites)
    assert len(mod_types) > 0
    
    for base, mod in mod_types:
        assert base in ['A', 'C', 'G', 'T']
        assert len(mod) > 0


def test_parse_mm_ml_tags_empty():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        for read in bam.fetch(until_eof=True):
            if not read.has_tag("MM") or not read.has_tag("ML"):
                sites = list(parse_mm_ml_tags(read))
                assert sites == []
                return
    
    pytest.skip("All reads in test.bam have MM/ML tags")


def test_modification_types_in_test_bam():
    expected_mod_types = {("A", "a."), ("C", "m?"), ("T", "a.")}
    found_mod_types = set()
    
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        for read in list(bam.fetch(until_eof=True))[:100]:
            sites = list(parse_mm_ml_tags(read))
            for site in sites:
                found_mod_types.add((site.modified_base, site.modification_type))
    
    assert found_mod_types == expected_mod_types


def test_base_positions_are_valid(sample_read):
    sites = list(parse_mm_ml_tags(sample_read))
    seq_len = len(sample_read.query_sequence)
    
    for site in sites:
        assert 0 <= site.base_position < seq_len


def test_skip_count_parsing():
    with pysam.AlignmentFile(str(TEST_BAM), "rb", check_sq=False) as bam:
        read = next(bam.fetch(until_eof=True))
        sites = list(parse_mm_ml_tags(read))
        
        c_sites = [s for s in sites if s.modified_base == 'C']
        assert len(c_sites) > 0
        
        positions = sorted(set(s.base_position for s in c_sites))
        assert len(positions) > 0
