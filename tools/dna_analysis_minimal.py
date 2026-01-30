import math
import csv
import os
from typing import Dict, Any, Tuple
from shared_mcp_object import mcp

from .deep_research import VariantInfo

DNA_FILE_PATH = os.path.join(os.path.dirname(os.path.dirname(__file__)), "dna_sample", "randomdna.csv")


def load_patient_dna_from_csv(file_path: str = DNA_FILE_PATH) -> Dict[str, Tuple[str, str]]:
    """
    Loads patient DNA data from a CSV file using core Python csv module.
    Expected columns: rsid, allele1, allele2
    Returns a dictionary mapping rsID to (allele1, allele2).
    """
    print(f"Loading patient DNA data from: {file_path}")
    patient_genotypes: Dict[str, Tuple[str, str]] = {}
    skipped_rows = 0
    error_rows = 0
    
    try:
        with open(file_path, 'r', encoding='utf-8-sig') as csvfile:
            lines = [line for line in csvfile if not line.startswith('#')]
            reader = csv.DictReader(lines)
            reader.fieldnames = [col.lower().strip() if col else col for col in reader.fieldnames]
            
            required_cols = ['rsid', 'allele1', 'allele2']
            if not all(col in reader.fieldnames for col in required_cols):
                if 'rs id' in reader.fieldnames:
                    reader.fieldnames = [col.replace('rs id', 'rsid') for col in reader.fieldnames]
                elif 'snp id' in reader.fieldnames:
                    reader.fieldnames = [col.replace('snp id', 'rsid') for col in reader.fieldnames]
                elif 'marker' in reader.fieldnames:
                    reader.fieldnames = [col.replace('marker', 'rsid') for col in reader.fieldnames]
            
            if not all(col in reader.fieldnames for col in required_cols):
                missing = [col for col in required_cols if col not in reader.fieldnames]
                raise ValueError(f"Missing required columns: {missing}. Found: {reader.fieldnames}")
            
            for row_num, row in enumerate(reader, start=2):
                try:
                    rsid_val = row.get('rsid', '').strip().lower()
                    allele1_val = row.get('allele1', '').strip().upper()
                    allele2_val = row.get('allele2', '').strip().upper()
                    
                    if not rsid_val or rsid_val in ['', 'nan', 'na', 'null']:
                        if skipped_rows < 5:
                            print(f"Warning: Skipping row {row_num} - missing rsID")
                        skipped_rows += 1
                        continue
                    
                    allele1 = allele1_val if allele1_val and allele1_val not in ['', 'NA', '0', '-'] else '?'
                    allele2 = allele2_val if allele2_val and allele2_val not in ['', 'NA', '0', '-'] else '?'
                    
                    valid_chars = set('AGCTDI0-?')
                    if not all(c in valid_chars for c in allele1) or not all(c in valid_chars for c in allele2):
                        if error_rows < 5:
                            print(f"Warning: Skipping row {row_num} - invalid alleles: {allele1}/{allele2}")
                        error_rows += 1
                        continue
                    
                    patient_genotypes[rsid_val] = (allele1, allele2)
                    
                except Exception as e:
                    if error_rows < 5:
                        print(f"Error processing row {row_num}: {e}")
                    error_rows += 1
                    continue
        
        if skipped_rows > 0:
            print(f"Total skipped rows: {skipped_rows}")
        if error_rows > 0:
            print(f"Total error rows: {error_rows}")
        
        print(f"Successfully loaded {len(patient_genotypes)} genotypes")
        return patient_genotypes
        
    except FileNotFoundError:
        print(f"Error: File not found at {file_path}")
        raise
    except Exception as e:
        print(f"Error loading patient DNA data: {e}")
        raise


@mcp.tool()
def assess_patient_genetic_risk(
    condition_risk_profiles: Dict[str, Dict[str, VariantInfo]]
) -> Dict[str, Any]:
    """
    Assesses patient's genetic data against pre-compiled risk profiles for specified conditions.
    Uses hardcoded DNA file path for Sarah Watson's AncestryDNA data.
    
    NEVER use FAKE RSIDs. If unsure, use the deep_genetic_research tool first.

    Args:
        condition_risk_profiles: Dictionary where keys are condition names (e.g., "autism")
                                 and values are dictionaries of variant details.
                                 Example: {"autism": {"rs123": {"risk_allele": "A", "odds_ratio": 1.5, ...}}}

    Returns:
        Dictionary where keys are condition names. Each value contains:
        - polygenic_risk_score: Calculated PRS for the condition
        - risk_variants_found_count: Number of risk variants present
        - protective_variants_found_count: Number of protective variants present
        - risk_variants_details: List of specific risk variants found
        - protective_variants_details: List of specific protective variants found
        - found_variants_details: List of ALL variants found in patient's DNA
        - missing_variants_details: List of variants NOT FOUND in patient's DNA
        - missing_variants_count: Count of variants NOT FOUND
        - total_variants_in_profile: Total variants in the risk profile
        - summary_notes: General notes on the analysis
    """
    print(f"=== Starting Patient Genetic Risk Assessment ===")
    print(f"Patient: Sarah Watson (AncestryDNA)")
    print(f"Conditions: {', '.join(condition_risk_profiles.keys())}")
    
    analysis_results: Dict[str, Any] = {}

    try:
        patient_genotypes = load_patient_dna_from_csv(DNA_FILE_PATH)
        if not patient_genotypes:
            error_msg = "Failed to load patient DNA data or no valid genotypes found"
            print(f"ERROR: {error_msg}")
            for condition_name in condition_risk_profiles.keys():
                analysis_results[condition_name] = {"error": error_msg, "status": "Patient DNA Load Failed"}
            return analysis_results
    except Exception as e:
        error_msg = f"Failed to load patient DNA: {str(e)}"
        print(f"ERROR: {error_msg}")
        for condition_name in condition_risk_profiles.keys():
            analysis_results[condition_name] = {"error": error_msg, "status": "Patient DNA Load Failed"}
        return analysis_results

    for condition_name, condition_variant_details in condition_risk_profiles.items():
        print(f"\n--- Assessing condition: {condition_name} ---")
        
        if not isinstance(condition_variant_details, dict):
            print(f"ERROR: Invalid risk profile format for '{condition_name}'")
            analysis_results[condition_name] = {
                'error': f"Invalid risk profile format for {condition_name}",
                'status': "Profile Error"
            }
            continue

        if not condition_variant_details:
            print(f"WARNING: No genetic risk factors provided for '{condition_name}'")
            analysis_results[condition_name] = {
                'polygenic_risk_score': 0.0,
                'risk_variants_found_count': 0,
                'protective_variants_found_count': 0,
                'risk_variants_details': [],
                'protective_variants_details': [],
                'found_variants_details': [],
                'missing_variants_details': [],
                'missing_variants_count': 0,
                'total_variants_in_profile': 0,
                'summary_notes': [f"No genetic risk factors provided for {condition_name}"],
                'status': "No Profile Variants"
            }
            continue

        current_condition_score = 0.0
        patient_risk_variants_details = []
        patient_protective_variants_details = []
        found_variants_details = []
        missing_variants_details = []
        condition_notes = []
        
        complement_map = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}

        for rsid_profile, variant_info in condition_variant_details.items():
            rsid_lookup = rsid_profile.lower().strip()

            if rsid_lookup in patient_genotypes:
                patient_allele1, patient_allele2 = patient_genotypes[rsid_lookup]
                
                found_variant_entry = {
                    'rsid': rsid_profile,
                    'patient_genotype': f"{patient_allele1}/{patient_allele2}",
                    'expected_risk_allele': variant_info.get('risk_allele'),
                    'odds_ratio': variant_info.get('odds_ratio'),
                    'reported_gene': variant_info.get('reported_gene'),
                    'p_value': variant_info.get('pvalue')
                }
                found_variants_details.append(found_variant_entry)
                
                effect_allele = None
                allele_type = None
                patient_has_effect_allele = False

                if 'risk_allele' in variant_info and variant_info['risk_allele']:
                    effect_allele = str(variant_info['risk_allele']).strip().upper()
                    allele_type = 'risk'
                    comp_allele = complement_map.get(effect_allele)
                    
                    if comp_allele:
                        patient_has_effect_allele = (
                            patient_allele1 == effect_allele or patient_allele2 == effect_allele or
                            patient_allele1 == comp_allele or patient_allele2 == comp_allele
                        )
                    else:
                        patient_has_effect_allele = (
                            patient_allele1 == effect_allele or patient_allele2 == effect_allele
                        )
                    
                elif 'protective_allele' in variant_info and variant_info['protective_allele']:
                    effect_allele = str(variant_info['protective_allele']).strip().upper()
                    allele_type = 'protective'
                    comp_allele = complement_map.get(effect_allele)
                    
                    if comp_allele:
                        patient_has_effect_allele = (
                            patient_allele1 == effect_allele or patient_allele2 == effect_allele or
                            patient_allele1 == comp_allele or patient_allele2 == comp_allele
                        )
                    else:
                        patient_has_effect_allele = (
                            patient_allele1 == effect_allele or patient_allele2 == effect_allele
                        )
                
                odds_ratio = variant_info.get('odds_ratio')
                if effect_allele and odds_ratio is not None and odds_ratio > 0 and patient_has_effect_allele:
                    try:
                        score_contribution = math.log(odds_ratio)
                        current_condition_score += score_contribution

                        variant_detail_entry = {
                            'rsid': rsid_profile,
                            'patient_genotype': f"{patient_allele1}/{patient_allele2}",
                            'effect_allele': effect_allele,
                            'allele_type_in_profile': allele_type,
                            'odds_ratio': odds_ratio,
                            'reported_gene': variant_info.get('reported_gene'),
                            'p_value': variant_info.get('pvalue'),
                            'profile_mention_count': variant_info.get('mention_count', 1)
                        }
                        
                        if odds_ratio > 1:
                            patient_risk_variants_details.append(variant_detail_entry)
                        elif odds_ratio < 1:
                            patient_protective_variants_details.append(variant_detail_entry)
                        
                    except ValueError:
                        condition_notes.append(f"Skipping rsID {rsid_profile} - invalid odds_ratio: {odds_ratio}")
                
            else:
                missing_variant_entry = {
                    'rsid': rsid_profile,
                    'risk_allele_in_profile': variant_info.get('risk_allele'),
                    'protective_allele_in_profile': variant_info.get('protective_allele'),
                    'odds_ratio_in_profile': variant_info.get('odds_ratio'),
                    'reported_gene_in_profile': variant_info.get('reported_gene'),
                    'p_value_in_profile': variant_info.get('pvalue')
                }
                missing_variants_details.append(missing_variant_entry)

        num_risk_variants_found = len(patient_risk_variants_details)
        num_protective_variants_found = len(patient_protective_variants_details)
        num_found_variants = len(found_variants_details)
        num_missing_variants = len(missing_variants_details)
        total_variants_in_profile = len(condition_variant_details)

        print(f"  Condition '{condition_name}': Analyzed {total_variants_in_profile} variants")
        print(f"    Found in DNA: {num_found_variants} variants")
        print(f"    Risk assessment: {num_risk_variants_found} risk, {num_protective_variants_found} protective")
        
        if num_missing_variants > 0:
            print(f"    Not found: {num_missing_variants} variants")
            condition_notes.append(
                f"WARNING: {num_missing_variants}/{total_variants_in_profile} variants NOT FOUND in patient DNA. Results may be incomplete."
            )

        analysis_results[condition_name] = {
            'polygenic_risk_score': round(current_condition_score, 4),
            'risk_variants_found_count': num_risk_variants_found,
            'protective_variants_found_count': num_protective_variants_found,
            'risk_variants_details': patient_risk_variants_details,
            'protective_variants_details': patient_protective_variants_details,
            'found_variants_details': found_variants_details,
            'found_variants_count': num_found_variants,
            'missing_variants_details': missing_variants_details,
            'missing_variants_count': num_missing_variants,
            'total_variants_in_profile': total_variants_in_profile,
            'summary_notes': condition_notes,
            'status': "Analysis Complete"
        }
        
        print(f"  PRS: {current_condition_score:.4f}")
    
    print(f"\n=== Patient Genetic Risk Assessment Complete ===")
    return analysis_results


@mcp.tool()
def get_patient_info() -> Dict[str, str]:
    """
    Returns information about the patient whose DNA is being analyzed.
    
    Returns:
        Dictionary with patient information including name and DNA file details.
    """
    return {
        "patient_name": "Sarah Watson",
        "dna_source": "AncestryDNA",
        "file_path": DNA_FILE_PATH,
        "file_exists": os.path.exists(DNA_FILE_PATH)
    }