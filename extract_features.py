#!/usr/bin/env python3
"""
GenBank Feature Extractor and Mutation Analyzer
Extracts feature locations from GenBank files and compares Sanger sequences
to find mutations (substitutions, insertions, deletions).
"""

import os
import sys
from typing import Dict, List, Tuple, Optional
from dataclasses import dataclass
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
import argparse


@dataclass
class Mutation:
    """Data class to store mutation information."""
    position: int  # 1-based position in reference sequence
    ref_base: str
    alt_base: str
    mutation_type: str  # 'substitution', 'insertion', 'deletion'
    feature_name: Optional[str] = None
    feature_type: Optional[str] = None
    
    def __str__(self):
        feature_info = f" (in {self.feature_type}: {self.feature_name})" if self.feature_name else ""
        if self.mutation_type == 'substitution':
            return f"Position {self.position}: {self.ref_base}→{self.alt_base} (substitution){feature_info}"
        elif self.mutation_type == 'insertion':
            return f"Position {self.position}: +{self.alt_base} (insertion){feature_info}"
        elif self.mutation_type == 'deletion':
            return f"Position {self.position}: -{self.ref_base} (deletion){feature_info}"


class GenBankAnalyzer:
    """Main class for analyzing GenBank files and comparing sequences."""
    
    def __init__(self, genbank_file: str):
        """
        Initialize the analyzer with a GenBank file.
        
        Args:
            genbank_file: Path to the .gb file
        """
        self.genbank_file = genbank_file
        self.record = None
        self.features = {}
        self._load_genbank_file()
        
    def _load_genbank_file(self):
        """Load and parse the GenBank file."""
        try:
            with open(self.genbank_file, 'r') as handle:
                records = list(SeqIO.parse(handle, "genbank"))
                if not records:
                    raise ValueError("No records found in GenBank file")
                self.record = records[0]  # Take the first record
                print(f"✓ Loaded GenBank file: {self.record.id}")
                print(f"  Description: {self.record.description[:100]}...")
                print(f"  Sequence length: {len(self.record.seq)} bp\n")
        except FileNotFoundError:
            print(f"Error: File '{self.genbank_file}' not found")
            sys.exit(1)
        except Exception as e:
            print(f"Error parsing GenBank file: {e}")
            sys.exit(1)
    
    def extract_features(self, feature_types: List[str] = None) -> Dict[str, List[Dict]]:
        """
        Extract features of specified types from the GenBank file.
        
        Args:
            feature_types: List of feature types to extract (e.g., ['CDS', 'promoter'])
                          If None, extract all features.
        
        Returns:
            Dictionary with feature locations and details
        """
        if feature_types is None:
            feature_types = ['CDS', 'promoter', 'gene', 'mRNA', 'exon']
        
        self.features = {}
        
        for feature in self.record.features:
            if feature.type in feature_types:
                if feature.type not in self.features:
                    self.features[feature.type] = []
                
                # Extract feature details
                feature_info = {
                    'location': str(feature.location),
                    'start': int(feature.location.start) if hasattr(feature.location, 'start') else None,
                    'end': int(feature.location.end) if hasattr(feature.location, 'end') else None,
                    'strand': feature.location.strand if hasattr(feature.location, 'strand') else None,
                    'sequence': self._extract_feature_sequence(feature),
                    'qualifiers': dict(feature.qualifiers)
                }
                
                # Add common qualifiers as top-level keys
                if 'gene' in feature.qualifiers:
                    feature_info['gene'] = feature.qualifiers['gene'][0]
                if 'product' in feature.qualifiers:
                    feature_info['product'] = feature.qualifiers['product'][0]
                if 'note' in feature.qualifiers:
                    feature_info['note'] = feature.qualifiers['note'][0]
                
                self.features[feature.type].append(feature_info)
        
        return self.features
    
    def _extract_feature_sequence(self, feature: SeqFeature) -> str:
        """Extract the DNA sequence for a given feature."""
        try:
            return str(feature.extract(self.record.seq))
        except:
            return ""
    
    def print_features(self, feature_type: str = None):
        """Print extracted features in a readable format."""
        if not self.features:
            print("No features extracted yet. Run extract_features() first.")
            return
        
        types_to_print = [feature_type] if feature_type else self.features.keys()
        
        for ftype in types_to_print:
            if ftype not in self.features:
                print(f"No features of type '{ftype}' found.\n")
                continue
            
            print(f"\n{'='*60}")
            print(f"Feature Type: {ftype} ({len(self.features[ftype])} found)")
            print('='*60)
            
            for i, feat in enumerate(self.features[ftype], 1):
                print(f"\n--- {ftype} #{i} ---")
                print(f"Location: {feat['location']}")
                print(f"Strand: {'+' if feat['strand'] == 1 else '-' if feat['strand'] == -1 else 'N/A'}")
                print(f"Length: {len(feat['sequence'])} bp")
                
                # Print qualifiers
                for key, value in feat['qualifiers'].items():
                    print(f"{key}: {', '.join(value)}")
                
                # Print sequence snippet
                seq = feat['sequence']
                if len(seq) <= 100:
                    print(f"Sequence: {seq}")
                else:
                    print(f"Sequence: {seq[:50]}...{seq[-50:]}")
    
    def get_sequence(self, start: int = None, end: int = None, strand: int = 1) -> str:
        """
        Get sequence from the GenBank record.
        
        Args:
            start: Start position (0-based, inclusive). If None, starts from beginning.
            end: End position (0-based, exclusive). If None, goes to end.
            strand: 1 for forward, -1 for reverse complement
        
        Returns:
            DNA sequence string
        """
        if start is None:
            start = 0
        if end is None:
            end = len(self.record.seq)
        
        seq = str(self.record.seq[start:end])
        
        if strand == -1:
            seq = str(Seq(seq).reverse_complement())
        
        return seq
    
    def compare_sequences(self, sanger_seq: str, feature_type: str = None,
                         feature_name: str = None, alignment_start: int = 0) -> List[Mutation]:
        """
        Compare a Sanger sequence against the GenBank reference sequence.
        
        Args:
            sanger_seq: The Sanger sequencing result as a string
            feature_type: Limit comparison to this feature type (e.g., 'CDS')
            feature_name: Limit comparison to this specific feature (gene name)
            alignment_start: Starting position in GenBank (0-based) where Sanger seq aligns
        
        Returns:
            List of Mutation objects
        """
        # Determine the reference sequence
        if feature_type and feature_name:
            ref_seq, ref_start = self._get_feature_reference(feature_type, feature_name)
            if ref_seq is None:
                raise ValueError(f"Feature '{feature_name}' of type '{feature_type}' not found")
            alignment_start = ref_start
            print(f"Comparing against feature: {feature_name} ({feature_type})")
            print(f"Feature starts at GenBank position: {ref_start + 1}")
        elif feature_type:
            # Use the first feature of the specified type
            if feature_type in self.features and self.features[feature_type]:
                feat = self.features[feature_type][0]
                ref_seq = feat['sequence']
                alignment_start = feat['start']
                print(f"Comparing against first {feature_type} feature")
            else:
                ref_seq = self.get_sequence()
                print("Comparing against full GenBank sequence")
        else:
            ref_seq = self.get_sequence()
            print("Comparing against full GenBank sequence")
        
        # Perform pairwise alignment
        mutations = self._find_mutations(ref_seq, sanger_seq, alignment_start)
        
        # Annotate mutations with feature information
        if self.features:
            mutations = self._annotate_mutations_with_features(mutations)
        
        return mutations
    
    def _get_feature_reference(self, feature_type: str, feature_name: str) -> Tuple[Optional[str], int]:
        """
        Get reference sequence for a specific named feature.
        
        Args:
            feature_type: Type of feature (e.g., 'CDS')
            feature_name: Name of the feature (gene name)
        
        Returns:
            Tuple of (sequence, start_position)
        """
        if feature_type not in self.features:
            return None, 0
        
        for feat in self.features[feature_type]:
            # Check if this is the requested feature
            if ('gene' in feat and feat['gene'] == feature_name) or \
               ('product' in feat and feature_name in feat['product']) or \
               ('label' in feat.get('qualifiers', {}) and feat['qualifiers']['label'][0] == feature_name):
                return feat['sequence'], feat['start']
        
        return None, 0
    
    def _find_mutations(self, ref_seq: str, query_seq: str, alignment_start: int) -> List[Mutation]:
        """
        Find mutations between reference and query sequences using simple alignment.
        
        Args:
            ref_seq: Reference sequence
            query_seq: Query (Sanger) sequence
            alignment_start: Starting position in the full GenBank sequence
        
        Returns:
            List of Mutation objects
        """
        mutations = []
        
        # Clean sequences
        ref_seq = ref_seq.upper().replace(' ', '').replace('\n', '')
        query_seq = query_seq.upper().replace(' ', '').replace('\n', '')
        
        print(f"\nAlignment Details:")
        print(f"  Reference length: {len(ref_seq)} bp")
        print(f"  Query length: {len(query_seq)} bp")
        print(f"  Alignment start: position {alignment_start + 1}")
        
        # Perform global alignment using Biopython's pairwise2
        from Bio import pairwise2
        from Bio.pairwise2 import format_alignment
        
        # Perform local alignment to find the best match
        alignments = pairwise2.align.globalms(
            ref_seq, query_seq,
            2, -1,  # match score, mismatch penalty
            -2, -1  # gap open penalty, gap extension penalty
        )
        
        if not alignments:
            print("Warning: Could not align sequences. Using simple comparison.")
            # Fall back to simple comparison for the overlapping region
            for i, (ref_base, query_base) in enumerate(zip(ref_seq, query_seq)):
                if ref_base != query_base:
                    position = alignment_start + i + 1
                    mutations.append(Mutation(
                        position=position,
                        ref_base=ref_base,
                        alt_base=query_base,
                        mutation_type='substitution'
                    ))
            
            # Handle length differences
            if len(ref_seq) > len(query_seq):
                for i in range(len(query_seq), len(ref_seq)):
                    position = alignment_start + i + 1
                    mutations.append(Mutation(
                        position=position,
                        ref_base=ref_seq[i],
                        alt_base='-',
                        mutation_type='deletion'
                    ))
            elif len(query_seq) > len(ref_seq):
                for i in range(len(ref_seq), len(query_seq)):
                    position = alignment_start + len(ref_seq) + 1
                    mutations.append(Mutation(
                        position=position,
                        ref_base='-',
                        alt_base=query_seq[i],
                        mutation_type='insertion'
                    ))
            return mutations
        
        # Take the best alignment
        best_alignment = alignments[0]
        aligned_ref, aligned_query, score, begin, end = best_alignment
        
        print(f"  Alignment score: {score}")
        
        # Parse the alignment to find mutations
        ref_pos = begin
        query_pos = 0
        
        for i in range(len(aligned_ref)):
            ref_base = aligned_ref[i]
            query_base = aligned_query[i]
            
            if ref_base == '-' and query_base != '-':
                # Insertion in query
                position = alignment_start + ref_pos + 1 if ref_pos < len(ref_seq) else alignment_start + ref_pos
                mutations.append(Mutation(
                    position=position,
                    ref_base='-',
                    alt_base=query_base,
                    mutation_type='insertion'
                ))
                query_pos += 1
            elif ref_base != '-' and query_base == '-':
                # Deletion in query
                position = alignment_start + ref_pos + 1
                mutations.append(Mutation(
                    position=position,
                    ref_base=ref_base,
                    alt_base='-',
                    mutation_type='deletion'
                ))
                ref_pos += 1
            elif ref_base != query_base:
                # Substitution
                position = alignment_start + ref_pos + 1
                mutations.append(Mutation(
                    position=position,
                    ref_base=ref_base,
                    alt_base=query_base,
                    mutation_type='substitution'
                ))
                ref_pos += 1
                query_pos += 1
            else:
                ref_pos += 1
                query_pos += 1
        
        return mutations
    
    def _annotate_mutations_with_features(self, mutations: List[Mutation]) -> List[Mutation]:
        """Annotate mutations with feature information."""
        for mutation in mutations:
            for feature_type, features in self.features.items():
                for feat in features:
                    if feat['start'] is not None and feat['end'] is not None:
                        if feat['start'] <= mutation.position - 1 < feat['end']:
                            mutation.feature_type = feature_type
                            mutation.feature_name = feat.get('gene') or feat.get('product') or 'unnamed'
                            break
        
        return mutations
    
    def print_mutations(self, mutations: List[Mutation]):
        """Print mutations in a formatted table."""
        if not mutations:
            print("\n✓ No mutations found! Sequence matches reference.")
            return
        
        print(f"\n{'='*80}")
        print(f"Found {len(mutations)} mutation(s):")
        print('='*80)
        
        # Group mutations by type
        subs = [m for m in mutations if m.mutation_type == 'substitution']
        ins = [m for m in mutations if m.mutation_type == 'insertion']
        dels = [m for m in mutations if m.mutation_type == 'deletion']
        
        if subs:
            print(f"\n--- Substitutions ({len(subs)}) ---")
            for mut in subs:
                print(f"  {mut}")
        
        if ins:
            print(f"\n--- Insertions ({len(ins)}) ---")
            for mut in ins:
                print(f"  {mut}")
        
        if dels:
            print(f"\n--- Deletions ({len(dels)}) ---")
            for mut in dels:
                print(f"  {mut}")
        
        # Feature-specific summary
        features_affected = set((m.feature_type, m.feature_name) for m in mutations if m.feature_name)
        if features_affected:
            print(f"\n--- Features Affected ---")
            for ftype, fname in features_affected:
                feat_muts = [m for m in mutations if m.feature_type == ftype and m.feature_name == fname]
                print(f"  {ftype}: {fname} - {len(feat_muts)} mutation(s)")


def create_sample_genbank_file(filename: str):
    """Create a sample GenBank file for testing."""
    sample_gb = """LOCUS       Sample_Seq              1000 bp    DNA     linear   UNK 01-JAN-2023
DEFINITION  Sample sequence for testing GenBank parser.
ACCESSION   TEST000000
VERSION     TEST000000.1
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
FEATURES             Location/Qualifiers
     promoter        1..100
                     /gene="promoter_1"
                     /note="T7 promoter"
     CDS             200..700
                     /gene="gene_X"
                     /product="hypothetical protein"
                     /translation="MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQGDA"
     terminator      800..900
                     /gene="terminator_1"
                     /note="T7 terminator"
ORIGIN
        1 atgcaagctt ctagaccatg gctagctagc tagctagcta gctagctagc tagctagcta
       61 gctagctagc tagctagcta gctagctagc tagctagcta gctagtctag aggatccccg
      121 ggtaccgagc tcgaattcgc ccttatagtg agtcgtatta cgcgcgctca ctggccgtcg
      181 ttttacaacg tcgtgactgg gaaaaccctg gcgttaccca acttaatcgc cttgcagcac
      241 atcccccttt cgccagctgg cgtaatagcg aagaggcccg caccgatcgc ccttcccaac
      301 agttgcgcag cctgaatggc gaatggcgcc tgatgcggta ttttctcctt acgcatctgt
      361 gcggtatttc acaccgcata tggtgcactc tcagtacaat ctgctctgat gccgcatagt
      421 taagccagcc ccgacacccg ccaacacccg ctgacgcgcc ctgacgggct tgtctgctcc
      481 cggcatccgc ttacagacaa gctgtgaccg tctccgggag ctgcatgtgt cagaggtttt
      541 caccgtcatc accgaaacgc gcgagacgaa agggcctcgt gatacgccta tttttatagg
      601 ttaatgtcat gataataatg gtttcttaga cgtcaggtgg cacttttcgg ggaaatgtgc
      661 gcggaacccc tatttgttta tttttctaaa tacattcaaa tatgtatccg ctcatgagac
      721 aataaccctg ataaatgctt caataatatt gaaaaaggaa gagtatgagt attcaacatt
      781 tccgtgtcgc ccttattccc ttttttgcgg cattttgcct tcctgttttt gctcacccag
      841 aaacgctggt gaaagtaaaa gatgctgaag atcagttggg tgcacgagtg ggttacatcg
      901 aactggatct caacagcggt aagatccttg agagttttcg ccccgaagaa cgttttccaa
      961 tgatgagcac ttttaaagtt ctgctatgtg gcgcggtatt
//
"""
    with open(filename, 'w') as f:
        f.write(sample_gb)
    print(f"Created sample GenBank file: {filename}")


def main():
    """Main function with command-line interface."""
    parser = argparse.ArgumentParser(
        description='Extract features from GenBank files and compare Sanger sequences',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Extract and display features
  python genbank_analyzer.py sequence.gb --features CDS,promoter
  
  # Compare Sanger sequence against full reference
  python genbank_analyzer.py sequence.gb --sanger ATGCGTACGTAGCTAGCTAGC
  
  # Compare against specific feature
  python genbank_analyzer.py sequence.gb --sanger ATGCGTACGTAGCTAGCTAGC --feature-type CDS --feature-name gene_X
  
  # Create a sample GenBank file for testing
  python genbank_analyzer.py --create-sample
        """
    )
    
    parser.add_argument('genbank_file', nargs='?', help='Path to GenBank (.gb) file')
    parser.add_argument('--features', '-f', help='Feature types to extract (comma-separated, e.g., CDS,promoter)')
    parser.add_argument('--sanger', '-s', help='Sanger sequence string for mutation analysis')
    parser.add_argument('--feature-type', '-t', help='Feature type for targeted comparison')
    parser.add_argument('--feature-name', '-n', help='Feature name for targeted comparison')
    parser.add_argument('--create-sample', action='store_true', help='Create a sample GenBank file for testing')
    parser.add_argument('--output', '-o', help='Output file for mutations (optional)')
    
    args = parser.parse_args()
    
    # Create sample file if requested
    if args.create_sample:
        sample_file = "sample_sequence.gb"
        create_sample_genbank_file(sample_file)
        print("\nYou can now run:")
        print(f"  python {sys.argv[0]} {sample_file} --features CDS,promoter")
        print(f"  python {sys.argv[0]} {sample_file} --sanger ATGCGTACGTAGCTAGCTAGC")
        return
    
    # Check if GenBank file is provided
    if not args.genbank_file:
        parser.print_help()
        return
    
    # Initialize analyzer
    analyzer = GenBankAnalyzer(args.genbank_file)
    
    # Extract features if requested
    if args.features:
        feature_types = [f.strip() for f in args.features.split(',')]
        analyzer.extract_features(feature_types)
        analyzer.print_features()
    
    # Always extract all features for mutation annotation
    if not analyzer.features:
        analyzer.extract_features()
    
    # Compare sequences if Sanger sequence provided
    if args.sanger:
        print(f"\n{'='*80}")
        print("MUTATION ANALYSIS")
        print('='*80)
        
        mutations = analyzer.compare_sequences(
            sanger_seq=args.sanger,
            feature_type=args.feature_type,
            feature_name=args.feature_name
        )
        
        analyzer.print_mutations(mutations)
        
        # Save to file if output specified
        if args.output:
            with open(args.output, 'w') as f:
                f.write("Mutation Analysis Report\n")
                f.write("="*50 + "\n")
                f.write(f"Reference: {args.genbank_file}\n")
                f.write(f"Total mutations: {len(mutations)}\n\n")
                
                for mut in mutations:
                    f.write(f"{mut}\n")
            
            print(f"\n✓ Mutations saved to: {args.output}")


if __name__ == "__main__":
    main()