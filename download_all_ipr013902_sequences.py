#!/usr/bin/env python3
"""
Download IPR013902-containing protein sequences from all fungal reference proteomes.
Creates two FASTA files:
1. all_fungal_ipr013902_sequences.fasta - All 478 IPR013902 sequences
2. non_schizosaccharomyces_ipr013902_sequences.fasta - 442 sequences excluding Schizosaccharomyces species

Based on add_interpro_counts.py and taxonomy_tree.py for data processing.
"""

import csv
import requests
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import List, Tuple, Dict
import sys
from pathlib import Path

# Schizosaccharomyces species to exclude for the second file
SCHIZOSACCHAROMYCES_SPECIES = {
    'Schizosaccharomyces pombe',
    'Schizosaccharomyces japonicus', 
    'Schizosaccharomyces cryophilus',
    'Schizosaccharomyces octosporus',
    'Schizosaccharomyces osmophilus'
}

def extract_genus_species_from_organism(organism_name: str) -> str:
    """
    Extract genus and species from organism name, similar to taxonomy_tree.py approach.
    
    Args:
        organism_name: Full organism name from the TSV file
        
    Returns:
        Genus and species name (e.g., "Schizosaccharomyces pombe")
    """
    if not organism_name:
        return ""
    
    # Split by spaces and take first two words (genus + species)
    parts = organism_name.strip().split()
    if len(parts) >= 2:
        return f"{parts[0]} {parts[1]}"
    return parts[0] if parts else ""

def is_schizosaccharomyces_species(organism_name: str) -> bool:
    """
    Check if the organism is a Schizosaccharomyces species.
    
    Args:
        organism_name: Full organism name from the TSV file
        
    Returns:
        True if it's a Schizosaccharomyces species, False otherwise
    """
    genus_species = extract_genus_species_from_organism(organism_name)
    return genus_species in SCHIZOSACCHAROMYCES_SPECIES

def download_proteome_sequences(proteome_id: str, organism_name: str, interpro_count: int) -> Tuple[str, str, bool]:
    """
    Download IPR013902-containing protein sequences for a given proteome.
    
    Args:
        proteome_id: UniProt proteome ID
        organism_name: Organism name
        interpro_count: Number of IPR013902 proteins expected
        
    Returns:
        Tuple of (proteome_id, fasta_sequences, success_flag)
    """
    if interpro_count == 0:
        return proteome_id, "", True
    
    # UniProt API URL for downloading sequences in FASTA format
    # Query for proteins with IPR013902 domain in the specific proteome
    url = "https://rest.uniprot.org/uniprotkb/stream"
    params = {
        'query': f'(proteome:{proteome_id}) AND (xref:interpro-IPR013902)',
        'format': 'fasta'
    }
    
    max_retries = 3
    retry_delay = 2
    
    for attempt in range(max_retries):
        try:
            print(f"Downloading sequences for {organism_name} (proteome: {proteome_id}, expected: {interpro_count} proteins)...")
            
            response = requests.get(url, params=params, timeout=30)
            response.raise_for_status()
            
            fasta_content = response.text.strip()
            
            if fasta_content:
                # Count sequences by counting FASTA headers
                sequence_count = fasta_content.count('>')
                print(f"✓ Downloaded {sequence_count} sequences for {organism_name}")
                
                if sequence_count != interpro_count:
                    print(f"⚠ Warning: Expected {interpro_count} sequences but got {sequence_count} for {organism_name}")
                
                return proteome_id, fasta_content, True
            else:
                print(f"⚠ No sequences found for {organism_name}")
                return proteome_id, "", True
                
        except requests.exceptions.RequestException as e:
            print(f"✗ Error downloading {organism_name} (attempt {attempt + 1}/{max_retries}): {e}")
            if attempt < max_retries - 1:
                time.sleep(retry_delay)
                retry_delay *= 2
            else:
                return proteome_id, "", False
        
        # Rate limiting
        time.sleep(0.5)
    
    return proteome_id, "", False

def read_proteome_data(input_file: str) -> List[Tuple[str, str, int]]:
    """
    Read proteome data from the TSV file.
    
    Args:
        input_file: Path to the fungal_ref_proteomes_with_interpro.tsv file
        
    Returns:
        List of tuples (proteome_id, organism_name, interpro_count)
    """
    proteome_data = []
    
    with open(input_file, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        
        for row in reader:
            proteome_id = row['Proteome Id']
            organism_name = row['Organism']
            interpro_count = int(row['interpro_IPR013902_count'])
            
            proteome_data.append((proteome_id, organism_name, interpro_count))
    
    return proteome_data

def main():
    """Main function to download all IPR013902 sequences and create filtered files."""
    input_file = "fungal_ref_proteomes_with_interpro.tsv"
    all_sequences_file = "all_fungal_ipr013902_sequences.fasta"
    non_schizo_sequences_file = "non_schizosaccharomyces_ipr013902_sequences.fasta"
    
    # Check if input file exists
    if not Path(input_file).exists():
        print(f"Error: Input file '{input_file}' not found!")
        sys.exit(1)
    
    print("Reading proteome data...")
    proteome_data = read_proteome_data(input_file)
    
    # Filter proteomes with IPR013902 proteins
    proteomes_with_proteins = [(pid, org, count) for pid, org, count in proteome_data if count > 0]
    
    total_expected_proteins = sum(count for _, _, count in proteomes_with_proteins)
    print(f"Found {len(proteomes_with_proteins)} proteomes with IPR013902 proteins")
    print(f"Expected total proteins: {total_expected_proteins}")
    
    # Download sequences using concurrent processing
    print("\nDownloading sequences...")
    all_sequences = []
    non_schizo_sequences = []
    failed_downloads = []
    
    with ThreadPoolExecutor(max_workers=5) as executor:
        # Submit all download tasks
        future_to_data = {
            executor.submit(download_proteome_sequences, proteome_id, organism_name, interpro_count): 
            (proteome_id, organism_name, interpro_count)
            for proteome_id, organism_name, interpro_count in proteomes_with_proteins
        }
        
        # Process completed downloads
        for future in as_completed(future_to_data):
            proteome_id, organism_name, interpro_count = future_to_data[future]
            
            try:
                result_proteome_id, fasta_sequences, success = future.result()
                
                if success and fasta_sequences:
                    # Add to all sequences
                    all_sequences.append(fasta_sequences)
                    
                    # Add to non-Schizosaccharomyces sequences if not a Schizosaccharomyces species
                    if not is_schizosaccharomyces_species(organism_name):
                        non_schizo_sequences.append(fasta_sequences)
                        print(f"  → Added to non-Schizosaccharomyces file: {organism_name}")
                    else:
                        print(f"  → Excluded from non-Schizosaccharomyces file: {organism_name}")
                        
                elif not success:
                    failed_downloads.append((proteome_id, organism_name))
                    
            except Exception as e:
                print(f"✗ Error processing {organism_name}: {e}")
                failed_downloads.append((proteome_id, organism_name))
    
    # Write all sequences to file
    print(f"\nWriting all sequences to {all_sequences_file}...")
    with open(all_sequences_file, 'w') as f:
        for sequences in all_sequences:
            f.write(sequences)
            if not sequences.endswith('\n'):
                f.write('\n')
    
    # Write non-Schizosaccharomyces sequences to file
    print(f"Writing non-Schizosaccharomyces sequences to {non_schizo_sequences_file}...")
    with open(non_schizo_sequences_file, 'w') as f:
        for sequences in non_schizo_sequences:
            f.write(sequences)
            if not sequences.endswith('\n'):
                f.write('\n')
    
    # Validate downloads
    print("\n" + "="*60)
    print("DOWNLOAD SUMMARY")
    print("="*60)
    
    # Count sequences in all sequences file
    if Path(all_sequences_file).exists():
        with open(all_sequences_file, 'r') as f:
            all_count = f.read().count('>')
        print(f"All fungal sequences: {all_count} proteins")
        
        # Calculate file size
        file_size = Path(all_sequences_file).stat().st_size
        print(f"File size: {file_size:,} bytes ({file_size/1024/1024:.1f} MB)")
    
    # Count sequences in non-Schizosaccharomyces file
    if Path(non_schizo_sequences_file).exists():
        with open(non_schizo_sequences_file, 'r') as f:
            non_schizo_count = f.read().count('>')
        print(f"Non-Schizosaccharomyces sequences: {non_schizo_count} proteins")
        
        # Calculate file size
        file_size = Path(non_schizo_sequences_file).stat().st_size
        print(f"File size: {file_size:,} bytes ({file_size/1024/1024:.1f} MB)")
    
    if failed_downloads:
        print(f"\n⚠ Failed downloads ({len(failed_downloads)}):")
        for proteome_id, organism_name in failed_downloads:
            print(f"  - {organism_name} ({proteome_id})")
    else:
        print("\n✓ All downloads completed successfully!")
    
    print(f"\nExpected total: {total_expected_proteins} proteins")
    print(f"Expected non-Schizosaccharomyces: {total_expected_proteins - 36} proteins")

if __name__ == "__main__":
    main()