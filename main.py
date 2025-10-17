import argparse
import json
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Generator, NamedTuple

import pandas as pd
import pysam


class MethylationSite(NamedTuple):
    read_name: str
    contig: str
    read_start: int
    read_end: int
    strand: str
    base_position: int
    reference_position: int
    modified_base: str
    modification_type: str
    probability: float


@dataclass
class ModificationTypeStats:
    total_sites: int = 0
    sites_reported: int = 0
    
    @property
    def call_rate(self) -> float:
        if self.total_sites == 0:
            return 0.0
        return self.sites_reported / self.total_sites


@dataclass
class BamStatistics:
    total_reads: int = 0
    reads_with_methylation: int = 0
    mod_type_stats: dict[str, ModificationTypeStats] = field(default_factory=dict)
    
    @property
    def total_sites(self) -> int:
        return sum(stats.total_sites for stats in self.mod_type_stats.values())
    
    @property
    def total_sites_reported(self) -> int:
        return sum(stats.sites_reported for stats in self.mod_type_stats.values())
    
    @property
    def overall_call_rate(self) -> float:
        if self.total_sites == 0:
            return 0.0
        return self.total_sites_reported / self.total_sites


def parse_mm_ml_tags(read: pysam.AlignedSegment) -> Generator[MethylationSite, None, None]:
    if not read.has_tag("MM") or not read.has_tag("ML"):
        return
    
    mm_tag = read.get_tag("MM")
    ml_tag = read.get_tag("ML")
    
    sequence = read.query_sequence
    if not sequence:
        return
    
    strand = "-" if read.is_reverse else "+"
    contig = read.reference_name or "unmapped"
    read_start = read.reference_start if read.reference_start is not None else -1
    read_end = read.reference_end if read.reference_end is not None else -1
    
    mm_parts = mm_tag.split(";")
    prob_idx = 0
    
    for modification_spec in mm_parts:
        if not modification_spec:
            continue
            
        parts = modification_spec.split(",")
        if len(parts) < 2:
            continue
        
        base_and_mod = parts[0]
        skip_counts = [int(x) for x in parts[1:]]
        
        if len(base_and_mod) < 3:
            continue
        
        base = base_and_mod[0]
        strand_char = base_and_mod[1]
        mod_type = base_and_mod[2:]
        
        base_positions = [i for i, b in enumerate(sequence) if b == base]
        
        if not base_positions:
            prob_idx += len(skip_counts)
            continue
        
        current_base_idx = 0
        for skip in skip_counts:
            current_base_idx += skip + 1
            
            if current_base_idx - 1 >= len(base_positions):
                prob_idx += 1
                continue
            
            base_pos = base_positions[current_base_idx - 1]
            
            if prob_idx >= len(ml_tag):
                break
            
            prob_int = ml_tag[prob_idx]
            probability = (prob_int + 0.5) / 256.0
            prob_idx += 1
            
            ref_pos = -1
            if read.reference_start is not None and not read.is_unmapped:
                aligned_pairs = read.get_aligned_pairs()
                for query_pos, ref_pos_temp in aligned_pairs:
                    if query_pos == base_pos and ref_pos_temp is not None:
                        ref_pos = ref_pos_temp
                        break
            
            yield MethylationSite(
                read_name=read.query_name,
                contig=contig,
                read_start=read_start,
                read_end=read_end,
                strand=strand,
                base_position=base_pos,
                reference_position=ref_pos,
                modified_base=base,
                modification_type=mod_type,
                probability=probability
            )


def process_single_bam(
    bam_path: str,
    min_probability: float = 0.5
) -> tuple[pd.DataFrame, BamStatistics]:
    
    bam_file = Path(bam_path)
    if not bam_file.exists():
        raise FileNotFoundError(f"BAM file not found: {bam_path}")
    
    all_sites = []
    stats = BamStatistics()
    
    with pysam.AlignmentFile(str(bam_file), "rb", check_sq=False) as bam:
        for read in bam:
            stats.total_reads += 1
            has_methylation = False
            
            for site in parse_mm_ml_tags(read):
                has_methylation = True
                
                mod_key = f"{site.modified_base}+{site.modification_type}"
                if mod_key not in stats.mod_type_stats:
                    stats.mod_type_stats[mod_key] = ModificationTypeStats()
                
                stats.mod_type_stats[mod_key].total_sites += 1
                
                if site.probability >= min_probability:
                    stats.mod_type_stats[mod_key].sites_reported += 1
                    all_sites.append(site)
            
            if has_methylation:
                stats.reads_with_methylation += 1
    
    if not all_sites:
        df = pd.DataFrame(columns=[
            "read_name", "contig", "read_start", "read_end", "strand",
            "base_position", "reference_position", "modified_base",
            "modification_type", "probability"
        ])
    else:
        df = pd.DataFrame(all_sites)
    
    return df, stats


def write_output(df: pd.DataFrame, output_path: Path, output_format: str) -> None:
    if output_format == ".csv":
        df.to_csv(output_path, index=False)
    elif output_format == ".parquet":
        df.to_parquet(output_path, index=False, engine="pyarrow", compression="snappy")


def write_summary(
    stats: BamStatistics,
    bam_path: str,
    output_path: Path,
    min_probability: float,
    summary_path: Path
) -> None:
    mod_type_details = {}
    for mod_key, mod_stats in sorted(stats.mod_type_stats.items()):
        mod_type_details[mod_key] = {
            "total_sites": mod_stats.total_sites,
            "sites_reported": mod_stats.sites_reported,
            "call_rate": round(mod_stats.call_rate, 4)
        }
    
    summary = {
        "input_file": bam_path,
        "output_file": str(output_path),
        "statistics": {
            "total_reads": stats.total_reads,
            "reads_with_methylation": stats.reads_with_methylation,
            "total_methylation_sites": stats.total_sites,
            "total_sites_reported": stats.total_sites_reported,
            "min_probability_threshold": min_probability,
            "modification_types": mod_type_details
        }
    }
    
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)


def main():
    parser = argparse.ArgumentParser(
        description="Extract methylation information from HiFi PacBio BAM files",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument(
        "bam_files",
        nargs="+",
        help="Input BAM file(s) with MM/ML tags"
    )
    parser.add_argument(
        "-o", "--output-dir",
        required=True,
        help="Output directory for results"
    )
    parser.add_argument(
        "-f", "--format",
        choices=["csv", "parquet"],
        default="parquet",
        help="Output format"
    )
    parser.add_argument(
        "-m", "--min-probability",
        type=float,
        default=0.5,
        help="Minimum methylation probability threshold (0.0-1.0). Sites meeting this threshold are reported and used to calculate call rate."
    )
    
    args = parser.parse_args()
    
    if args.min_probability < 0.0 or args.min_probability > 1.0:
        print("Error: min-probability must be between 0.0 and 1.0", file=sys.stderr)
        sys.exit(1)
    
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    output_format = f".{args.format}"
    
    print(f"Processing {len(args.bam_files)} BAM file(s)...", file=sys.stderr)
    print(f"Output directory: {output_dir}", file=sys.stderr)
    print(f"Min probability threshold: {args.min_probability}", file=sys.stderr)
    print("", file=sys.stderr)
    
    for bam_path in args.bam_files:
        bam_file = Path(bam_path)
        base_name = bam_file.stem
        
        print(f"Processing: {bam_path}", file=sys.stderr)
        
        try:
            df, stats = process_single_bam(
                bam_path,
                min_probability=args.min_probability
            )
            
            output_path = output_dir / f"{base_name}_methylation{output_format}"
            summary_path = output_dir / f"{base_name}_summary.json"
            
            write_output(df, output_path, output_format)
            write_summary(stats, bam_path, output_path, args.min_probability, summary_path)
            
            print(f"  Reads: {stats.total_reads:,}", file=sys.stderr)
            print(f"  Total methylation sites: {stats.total_sites:,}", file=sys.stderr)
            print(f"  Sites reported (≥{args.min_probability}): {stats.total_sites_reported:,}", file=sys.stderr)
            print(f"  Modification types:", file=sys.stderr)
            for mod_key, mod_stats in sorted(stats.mod_type_stats.items()):
                print(f"    {mod_key}: {mod_stats.sites_reported:,}/{mod_stats.total_sites:,} ({mod_stats.call_rate:.2%})", file=sys.stderr)
            
            print(f"  Output: {output_path}", file=sys.stderr)
            print(f"  Summary: {summary_path}", file=sys.stderr)
            print("", file=sys.stderr)
            
        except Exception as e:
            print(f"  Error processing {bam_path}: {e}", file=sys.stderr)
            print("", file=sys.stderr)
            continue
    
    print("Done!", file=sys.stderr)


if __name__ == "__main__":
    main()
