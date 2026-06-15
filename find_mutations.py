#!/usr/bin/env python3
"""
pUC19 Sanger Sequencing Mutation Simulator
Uses your actual pUC19.gb file to simulate a Sanger read 
with a point mutation in the Ampicillin resistance gene (bla)
and locates it using Bio.Align.
Exports results to CSV for R analysis.
"""

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
import random
import csv
import os
from datetime import datetime


def load_pUC19(filename='pUC19.gb'):
    """
    Load your pUC19 GenBank file.
    
    Args:
        filename: Path to the GenBank file
        
    Returns:
        SeqRecord object
    """
    try:
        record = SeqIO.read(filename, "genbank")
        print(f"✓ Loaded: {record.id}")
        print(f"  Description: {record.description}")
        print(f"  Total length: {len(record.seq)} bp\n")
        return record
    except FileNotFoundError:
        print(f"ERROR: File '{filename}' not found.")
        print("Please make sure 'pUC19.gb' is in the current directory.")
        exit(1)
    except Exception as e:
        print(f"ERROR loading file: {e}")
        exit(1)


def find_ampicillin_gene(record):
    """
    Find the Ampicillin resistance gene (bla/AmpR) in the GenBank record.
    
    Args:
        record: SeqRecord object
        
    Returns:
        Dictionary with feature information or None
    """
    print("Searching for Ampicillin resistance gene (bla)...")
    
    for feature in record.features:
        if feature.type == 'CDS':
            qualifiers = feature.qualifiers
            
            # Check for AmpR/bla gene
            gene_name = str(qualifiers.get('gene', [''])[0]).lower()
            product = str(qualifiers.get('product', [''])[0]).lower()
            label = str(qualifiers.get('label', [''])[0]).lower()
            
            # Look for ampicillin resistance indicators
            is_ampr = any([
                'bla' in gene_name,
                'amp' in label.lower(),
                'ampicillin' in product.lower(),
                'beta-lactamase' in product.lower(),
                'amp' in str(qualifiers.get('note', [''])[0]).lower()
            ])
            
            if is_ampr:
                # Extract the full sequence of this feature
                feature_seq = str(feature.extract(record.seq))
                
                # Handle location (might be a join)
                location = feature.location
                if hasattr(location, 'parts'):
                    # Compound location (like join)
                    start = int(location.parts[0].start)
                    end = int(location.parts[-1].end)
                else:
                    # Simple location
                    start = int(location.start)
                    end = int(location.end)
                
                feature_info = {
                    'type': feature.type,
                    'location': str(feature.location),
                    'start': start,
                    'end': end,
                    'strand': feature.location.strand if hasattr(feature.location, 'strand') else 1,
                    'sequence': feature_seq,
                    'length': len(feature_seq),
                    'gene': qualifiers.get('gene', ['bla'])[0],
                    'product': qualifiers.get('product', ['Unknown'])[0],
                    'label': qualifiers.get('label', ['AmpR'])[0]
                }
                
                print(f"✓ Found AmpR gene:")
                print(f"  Gene: {feature_info['gene']}")
                print(f"  Product: {feature_info['product']}")
                print(f"  Location: {feature_info['location']}")
                print(f"  Span: {start+1}..{end} (1-based)")
                print(f"  Sequence length: {len(feature_seq)} bp\n")
                
                return feature_info
    
    print("⚠ No AmpR gene found!\n")
    return None


def extract_500bp_from_amp(record, amp_feature):
    """
    Extract a 500bp segment, preferably from within the AmpR gene.
    
    Args:
        record: SeqRecord object
        amp_feature: Dictionary with feature information
        
    Returns:
        Tuple of (segment, segment_start, segment_end)
    """
    full_sequence = str(record.seq)
    
    if amp_feature is None:
        # Fallback: use middle of plasmid
        print("⚠ No AmpR gene found. Using middle section of plasmid.")
        mid = len(full_sequence) // 2
        segment_start = mid - 250
        segment_end = mid + 250
        segment = full_sequence[segment_start:segment_end]
        in_ampr = False
        
    elif amp_feature['length'] < 500:
        # AmpR gene is shorter than 500bp
        print(f"⚠ AmpR gene is only {amp_feature['length']} bp. Using full gene with flanking regions.")
        gene_start = amp_feature['start']
        gene_end = amp_feature['end']
        
        # Take the full gene plus some flanking sequence
        segment_start = max(0, gene_start - 50)
        segment_end = min(len(full_sequence), gene_end + 50)
        segment = full_sequence[segment_start:segment_end]
        in_ampr = True
        
    else:
        # AmpR is long enough - extract 500bp from within it
        gene_start = amp_feature['start']
        gene_end = amp_feature['end']
        
        # Take a 500bp segment from the middle of the gene
        offset = (amp_feature['length'] - 500) // 2
        segment_start = gene_start + offset
        segment_end = segment_start + 500
        segment = full_sequence[segment_start:segment_end]
        in_ampr = True
    
    print(f"✓ Extracted 500bp segment:")
    print(f"  Genomic positions: {segment_start+1}..{segment_end} (1-based)")
    print(f"  Length: {len(segment)} bp")
    
    if in_ampr and amp_feature:
        rel_start = segment_start - amp_feature['start'] + 1
        rel_end = segment_end - amp_feature['start']
        print(f"  Within AmpR gene: YES (positions {rel_start}..{rel_end} of {amp_feature['gene']})")
    else:
        print(f"  Within AmpR gene: NO")
    
    print(f"  First 60 bp: {segment[:60].lower()}")
    print(f"  Last 60 bp:  {segment[-60:].lower()}\n")
    
    return segment, segment_start, segment_end


def introduce_point_mutation(segment):
    """
    Introduce a single A→G point mutation in the segment.
    
    Args:
        segment: DNA sequence string
        
    Returns:
        Tuple of (mutated_segment, mutation_position_in_segment)
    """
    # Find all 'A' positions
    a_positions = [i for i, base in enumerate(segment) if base.upper() == 'A']
    
    if not a_positions:
        print("⚠ No 'A' bases found in segment! Cannot create A→G mutation.")
        return segment, None
    
    # Prefer positions in the middle 60% of the segment (more realistic for Sanger)
    middle_start = int(len(segment) * 0.2)
    middle_end = int(len(segment) * 0.8)
    good_positions = [p for p in a_positions if middle_start <= p <= middle_end]
    
    if good_positions:
        mut_pos = random.choice(good_positions)
    else:
        mut_pos = random.choice(a_positions)
    
    # Create the mutation
    mutated = list(segment)
    original_base = mutated[mut_pos]
    mutated[mut_pos] = 'G'
    mutated_segment = ''.join(mutated)
    
    # Show the mutation with context
    ctx_start = max(0, mut_pos - 25)
    ctx_end = min(len(segment), mut_pos + 26)
    
    print(f"✓ Introduced point mutation:")
    print(f"  Segment position: {mut_pos} (0-based)")
    print(f"  Mutation: {original_base} → G")
    
    # Show the sequence context
    before = segment[ctx_start:mut_pos].lower()
    after = segment[mut_pos+1:ctx_end].lower()
    print(f"  Context: 5'-...{before}[{original_base}→G]{after}...-3'")
    
    # Verify the mutation
    assert segment[mut_pos] == 'A', f"Expected 'A' at position {mut_pos}, got '{segment[mut_pos]}'"
    assert mutated_segment[mut_pos] == 'G', f"Expected 'G' at position {mut_pos}, got '{mutated_segment[mut_pos]}'"
    print(f"  ✓ Mutation verified\n")
    
    return mutated_segment, mut_pos


def find_mutation_by_alignment(original_segment, mutated_segment, segment_start, amp_feature=None):
    """
    Use Bio.Align.PairwiseAligner to find the exact mutation position.
    
    Args:
        original_segment: Original DNA sequence
        mutated_segment: Mutated DNA sequence
        segment_start: Starting position in the genome (0-based)
        amp_feature: AmpR feature information (optional)
        
    Returns:
        Dictionary with mutation details
    """
    print("="*70)
    print("FINDING MUTATION BY PAIRWISE ALIGNMENT")
    print("="*70)
    
    # Set up the aligner
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -2
    
    print(f"Aligning sequences...")
    print(f"  Reference: {len(original_segment)} bp")
    print(f"  Query:     {len(mutated_segment)} bp")
    
    # Perform the alignment
    alignments = aligner.align(original_segment, mutated_segment)
    best_alignment = next(alignments)
    
    # Get aligned sequences
    aligned_ref = best_alignment[0]
    aligned_query = best_alignment[1]
    
    print(f"  Score: {best_alignment.score}")
    
    # Find where the sequences differ
    ref_pos = 0  # Position in original segment (0-based)
    mutation_found = False
    mutation_info = None
    
    for i, (ref_base, query_base) in enumerate(zip(aligned_ref, aligned_query)):
        if ref_base != '-' and query_base != '-':  # Not a gap
            if ref_base != query_base:  # This is a mutation!
                genome_pos = segment_start + ref_pos + 1  # 1-based genome position
                
                mutation_info = {
                    'segment_pos': ref_pos,  # 0-based in segment
                    'genome_pos': genome_pos,  # 1-based in genome
                    'ref_base': ref_base,
                    'query_base': query_base,
                    'align_pos': i,  # Position in alignment string
                    'mutation_type': 'substitution'  # Type of mutation
                }
                
                # Calculate position relative to AmpR gene
                if amp_feature:
                    rel_pos = genome_pos - amp_feature['start']
                    if 0 < rel_pos <= amp_feature['length']:
                        mutation_info['in_ampr'] = True
                        mutation_info['ampr_pos'] = rel_pos
                    else:
                        mutation_info['in_ampr'] = False
                
                mutation_found = True
                break
            ref_pos += 1
    
    if not mutation_found:
        print("ERROR: No mutation found in alignment!")
        return None
    
    # Display the alignment around the mutation
    i = mutation_info['align_pos']
    display_start = max(0, i - 35)
    display_end = min(len(aligned_ref), i + 36)
    
    print(f"\nAlignment around mutation site:")
    print(f"  Reference: {aligned_ref[display_start:display_end]}")
    print(f"             {' ' * (i - display_start)}↑")
    print(f"  Sanger:    {aligned_query[display_start:display_end]}")
    
    # Print detailed results
    print(f"\n{'='*70}")
    print(f"RESULTS")
    print(f"{'='*70}")
    print(f"  Mutation type:    {mutation_info['ref_base']} → {mutation_info['query_base']} (substitution)")
    print(f"  Segment position: {mutation_info['segment_pos']} (0-based in 500bp read)")
    print(f"  Genome position:  {mutation_info['genome_pos']} (1-based in pUC19)")
    
    if mutation_info.get('in_ampr'):
        print(f"  In AmpR gene:     YES")
        print(f"  AmpR position:    {mutation_info['ampr_pos']} of {amp_feature['length']} bp")
        print(f"  Gene:             {amp_feature['gene']} ({amp_feature['product']})")
    elif amp_feature:
        print(f"  In AmpR gene:     NO (outside gene boundaries)")
    
    # Show genomic context
    ctx_start = max(0, mutation_info['segment_pos'] - 30)
    ctx_end = min(len(original_segment), mutation_info['segment_pos'] + 31)
    
    before = original_segment[ctx_start:mutation_info['segment_pos']].lower()
    base = original_segment[mutation_info['segment_pos']]
    after = original_segment[mutation_info['segment_pos']+1:ctx_end].lower()
    
    print(f"\n  Genomic context:")
    print(f"  5'-...{before}[{base}]{after}...-3'")
    print(f"      {' ' * (len(before) + 3)}↑ mutation site")
    
    # Show the effect on protein if in coding region
    if mutation_info.get('in_ampr') and amp_feature:
        # Calculate codon position
        codon_pos = (mutation_info['ampr_pos'] - 1) // 3
        codon_start = (mutation_info['ampr_pos'] - 1) % 3
        
        print(f"\n  Potential effect on protein:")
        print(f"  Located in codon {codon_pos + 1} (position {codon_start + 1} of codon)")
        
        # Get the affected codon
        gene_seq = amp_feature['sequence']
        if mutation_info['ampr_pos'] <= len(gene_seq):
            codon = gene_seq[(codon_pos*3):((codon_pos+1)*3)]
            mutated_codon = list(codon)
            mutated_codon[codon_start] = 'G'
            mutated_codon = ''.join(mutated_codon)
            
            # Translate codons
            from Bio.Seq import Seq
            original_aa = str(Seq(codon).translate())
            mutated_aa = str(Seq(mutated_codon).translate())
            
            # Store protein information
            mutation_info['codon_number'] = codon_pos + 1
            mutation_info['codon_position'] = codon_start + 1
            mutation_info['original_codon'] = codon
            mutation_info['mutated_codon'] = mutated_codon
            mutation_info['original_aa'] = original_aa
            mutation_info['mutated_aa'] = mutated_aa
            
            # Determine mutation effect
            if original_aa != mutated_aa:
                if mutated_aa == '*':
                    mutation_info['mutation_effect'] = 'nonsense'
                else:
                    mutation_info['mutation_effect'] = 'missense'
            else:
                mutation_info['mutation_effect'] = 'synonymous'
            
            print(f"  Original codon: {codon} → {original_aa}")
            print(f"  Mutated codon:  {mutated_codon} → {mutated_aa}")
            print(f"  Effect: {mutation_info['mutation_effect']}")
            
            if original_aa != mutated_aa:
                print(f"  ⚠ This is a {'nonsynonymous' if mutated_aa != '*' else 'nonsense'} mutation!")
            else:
                print(f"  This is a synonymous (silent) mutation")
    
    print(f"{'='*70}\n")
    
    return mutation_info


def save_mutations_to_csv(mutations_list, amp_feature=None, filename='mutations.csv'):
    """
    Save detected mutations to a CSV file for R analysis.
    
    Args:
        mutations_list: List of mutation dictionaries
        amp_feature: AmpR feature information (optional)
        filename: Name of the CSV file to save
    """
    if not mutations_list:
        print("No mutations to save.")
        return
    
    # Define CSV columns
    fieldnames = [
        'mutation_id',
        'genome_position',
        'segment_position',
        'reference_base',
        'mutated_base',
        'mutation_type',
        'in_ampr_gene',
        'ampr_gene_position',
        'gene_name',
        'gene_product',
        'codon_number',
        'codon_position',
        'original_codon',
        'mutated_codon',
        'original_amino_acid',
        'mutated_amino_acid',
        'mutation_effect',
        'sequence_context',
        'alignment_score',
        'analysis_date'
    ]
    
    print(f"\n{'='*70}")
    print(f"SAVING MUTATIONS TO CSV")
    print(f"{'='*70}")
    
    with open(filename, 'w', newline='') as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        
        for i, mutation in enumerate(mutations_list, 1):
            # Prepare row data
            row = {
                'mutation_id': f"MUT_{i:03d}",
                'genome_position': mutation.get('genome_pos', ''),
                'segment_position': mutation.get('segment_pos', ''),
                'reference_base': mutation.get('ref_base', ''),
                'mutated_base': mutation.get('query_base', ''),
                'mutation_type': mutation.get('mutation_type', 'substitution'),
                'in_ampr_gene': mutation.get('in_ampr', False),
                'ampr_gene_position': mutation.get('ampr_pos', ''),
                'gene_name': amp_feature.get('gene', '') if amp_feature else '',
                'gene_product': amp_feature.get('product', '') if amp_feature else '',
                'codon_number': mutation.get('codon_number', ''),
                'codon_position': mutation.get('codon_position', ''),
                'original_codon': mutation.get('original_codon', ''),
                'mutated_codon': mutation.get('mutated_codon', ''),
                'original_amino_acid': mutation.get('original_aa', ''),
                'mutated_amino_acid': mutation.get('mutated_aa', ''),
                'mutation_effect': mutation.get('mutation_effect', ''),
                'sequence_context': f"{mutation.get('ref_base', '')}>{mutation.get('query_base', '')}",
                'alignment_score': mutation.get('alignment_score', ''),
                'analysis_date': datetime.now().strftime('%Y-%m-%d %H:%M:%S')
            }
            
            writer.writerow(row)
    
    print(f"✓ Saved {len(mutations_list)} mutation(s) to: {filename}")
    print(f"  File location: {os.path.abspath(filename)}")
    print(f"  Columns: {', '.join(fieldnames[:8])}...")
    
    # Print a preview of the CSV content
    print(f"\n  CSV Preview:")
    with open(filename, 'r') as f:
        lines = f.readlines()
        for line in lines[:3]:  # Show header + first 2 data rows
            print(f"    {line.rstrip()}")
    
    print(f"{'='*70}\n")
    
    # Also create a simplified version for easy R import
    save_simplified_csv(mutations_list, amp_feature)


def save_simplified_csv(mutations_list, amp_feature=None, filename='mutations_simple.csv'):
    """
    Save a simplified version of mutations for easier R import.
    
    Args:
        mutations_list: List of mutation dictionaries
        amp_feature: AmpR feature information (optional)
        filename: Name of the simplified CSV file
    """
    fieldnames = [
        'position', 'ref_base', 'alt_base', 'type', 
        'gene', 'effect', 'aa_change'
    ]
    
    with open(filename, 'w', newline='') as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        
        for mutation in mutations_list:
            # Create amino acid change string
            aa_change = ''
            if mutation.get('original_aa') and mutation.get('mutated_aa'):
                aa_change = f"{mutation['original_aa']}{mutation.get('codon_number', '')}{mutation['mutated_aa']}"
            
            row = {
                'position': mutation.get('genome_pos', ''),
                'ref_base': mutation.get('ref_base', ''),
                'alt_base': mutation.get('query_base', ''),
                'type': mutation.get('mutation_type', ''),
                'gene': amp_feature.get('gene', '') if amp_feature and mutation.get('in_ampr') else 'intergenic',
                'effect': mutation.get('mutation_effect', ''),
                'aa_change': aa_change
            }
            writer.writerow(row)
    
    print(f"✓ Saved simplified mutations to: {filename}")
    print(f"  This file is optimized for easy R import with read.csv()")
    print(f"  Example R code:")
    print(f"    mutations <- read.csv('{filename}')")
    print(f"    head(mutations)")
    print()


def verify_results(actual_mut_pos, alignment_result, segment_start):
    """
    Verify that the alignment correctly found the mutation we introduced.
    
    Args:
        actual_mut_pos: The position where we introduced the mutation (0-based in segment)
        alignment_result: The result from alignment
        segment_start: Start position of segment in genome
    """
    expected_genome_pos = segment_start + actual_mut_pos + 1
    
    print("VERIFICATION")
    print("-"*70)
    print(f"  Introduced mutation at segment position: {actual_mut_pos}")
    print(f"  Expected genome position: {expected_genome_pos}")
    print(f"  Found genome position:    {alignment_result['genome_pos']}")
    
    if alignment_result['genome_pos'] == expected_genome_pos:
        print(f"\n  ✓ SUCCESS: Alignment correctly identified the mutation position!")
    else:
        print(f"\n  ⚠ WARNING: Position mismatch detected!")
        print(f"  Difference: {alignment_result['genome_pos'] - expected_genome_pos} positions")
    print()


def save_sequences(segment, mutated_segment, segment_start, segment_end, mutation_result):
    """
    Save the original and mutated reads to FASTA files.
    
    Args:
        segment: Original segment sequence
        mutated_segment: Mutated segment sequence
        segment_start: Start position in genome
        segment_end: End position in genome
        mutation_result: Mutation information from alignment
    """
    # Create SeqRecord objects
    original_read = SeqRecord(
        Seq(segment),
        id="pUC19_original_read",
        description=f"Original 500bp read from pUC19 positions {segment_start+1}-{segment_end}"
    )
    
    mutated_read = SeqRecord(
        Seq(mutated_segment),
        id="pUC19_mutated_read",
        description=f"Sanger read with A->G at genome position {mutation_result['genome_pos']}"
    )
    
    # Save to files
    SeqIO.write(original_read, "pUC19_original_read.fasta", "fasta")
    SeqIO.write(mutated_read, "pUC19_mutated_read.fasta", "fasta")
    
    print(f"✓ Saved FASTA files:")
    print(f"  - pUC19_original_read.fasta")
    print(f"  - pUC19_mutated_read.fasta\n")


def main():
    """Main function to run the simulation."""
    print("="*70)
    print("pUC19 Sanger Sequencing Mutation Simulator")
    print("="*70)
    print()
    
    # Set random seed for reproducibility
    random.seed(42)
    
    # Step 1: Load the pUC19 GenBank file
    record = load_pUC19('pUC19.gb')
    reference_dna = str(record.seq)
    
    # Step 2: Find the Ampicillin resistance gene
    amp_feature = find_ampicillin_gene(record)
    
    # Step 3: Extract a 500bp segment (preferably from within AmpR)
    segment, segment_start, segment_end = extract_500bp_from_amp(record, amp_feature)
    
    # Step 4: Introduce a point mutation (change one A to G)
    mutated_segment, mut_pos_in_segment = introduce_point_mutation(segment)
    
    if mut_pos_in_segment is None:
        print("Cannot proceed without a mutation. Exiting.")
        return
    
    # Step 5: Use Bio.Align to find the mutation by comparing sequences
    mutation_result = find_mutation_by_alignment(
        segment, 
        mutated_segment, 
        segment_start, 
        amp_feature
    )
    
    if mutation_result is None:
        print("Failed to find mutation. Exiting.")
        return
    
    # Step 6: Verify the results
    verify_results(mut_pos_in_segment, mutation_result, segment_start)
    
    # Step 7: Save mutations to CSV files
    mutations_list = [mutation_result]  # In this case, just one mutation
    save_mutations_to_csv(mutations_list, amp_feature, 'mutations.csv')
    
    # Step 8: Save the sequences
    save_sequences(segment, mutated_segment, segment_start, segment_end, mutation_result)
    
    # Final summary
    print("="*70)
    print("SUMMARY")
    print("="*70)
    print(f"""
Successfully simulated a Sanger sequencing read from pUC19
with a single A→G point mutation and precisely located it
using pairwise alignment.

The mutation is at position {mutation_result['genome_pos']} in pUC19""")
    
    if mutation_result.get('in_ampr'):
        print(f"within the {amp_feature['gene']} gene ({amp_feature['product']})")
        print(f"at position {mutation_result['ampr_pos']} of the {amp_feature['length']} bp gene.")
    
    print(f"\nOutput files:")
    print(f"  - mutations.csv (detailed mutation data for R)")
    print(f"  - mutations_simple.csv (simplified for easy R import)")
    print(f"  - pUC19_original_read.fasta")
    print(f"  - pUC19_mutated_read.fasta")
    
    print(f"\nTo use in R:")
    print(f"  mutations <- read.csv('mutations.csv')")
    print(f"  head(mutations)")
    print(f"  View(mutations)")
    print("="*70)


if __name__ == "__main__":
    main()