#!/usr/bin/env python3
"""
gnomAD Filtering Script (Step 2)
Queries the gnomAD GraphQL API for variant population allele frequencies
and filters out common variants based on a user-specified threshold.
"""

import sys
import os
import time
import argparse
import requests

# Import VCF parser and VEP API query functions from step 1
from vep_query import parse_vcf, query_vep_variant, parse_vep_response

GNOMAD_API_URL = "https://gnomad.broadinstitute.org/api"

# GraphQL query to retrieve allele counts and allele frequencies from gnomAD v4
GNOMAD_QUERY = """
query VariantQuery($variantId: String!, $dataset: DatasetId!) {
  variant(variantId: $variantId, dataset: $dataset) {
    variant_id
    exome { ac an af }
    genome { ac an af }
    joint { ac an }
  }
}
"""

GNOMAD_GENE_QUERY = """
query GetGeneConstraint($geneSymbol: String!, $referenceGenome: ReferenceGenomeId!) {
  gene(gene_symbol: $geneSymbol, reference_genome: $referenceGenome) {
    symbol
    name
    gnomad_constraint {
      pLI
      oe_lof_upper
    }
  }
}
"""

def query_gnomad_gene_constraint(gene_symbol, max_retries=3, backoff_factor=1):
    """
    Queries the gnomAD GraphQL API for gene constraint metrics (pLI and LOEUF).
    """
    if not gene_symbol or gene_symbol in ["Error", "N/A", "Unknown", "unknown"]:
        return None
        
    variables = {
        "geneSymbol": gene_symbol,
        "referenceGenome": "GRCh38"
    }
    
    headers = {
        "Content-Type": "application/json"
    }
    payload = {
        "query": GNOMAD_GENE_QUERY,
        "variables": variables
    }
    
    for attempt in range(max_retries):
        try:
            response = requests.post(
                GNOMAD_API_URL,
                headers=headers,
                json=payload,
                timeout=15
            )
            
            # Handle rate limiting (HTTP 429)
            if response.status_code == 429:
                retry_after = response.headers.get("Retry-After")
                wait_time = float(retry_after) if retry_after else (backoff_factor * (attempt + 1))
                print(f"gnomAD Rate limited (HTTP 429). Retrying in {wait_time:.2f} seconds...", file=sys.stderr)
                time.sleep(wait_time)
                continue
                
            response.raise_for_status()
            
            res_json = response.json()
            if "errors" in res_json:
                print(f"GraphQL Errors for gene constraint query {gene_symbol}: {res_json['errors']}", file=sys.stderr)
                return None
                
            gene_data = res_json.get("data", {}).get("gene")
            if gene_data:
                constraint = gene_data.get("gnomad_constraint")
                if constraint:
                    return {
                        "pLI": constraint.get("pLI"),
                        "oe_lof_upper": constraint.get("oe_lof_upper")
                    }
            return None
            
        except requests.exceptions.HTTPError as http_err:
            status_code = response.status_code if response is not None else "Unknown"
            print(f"HTTP Error querying gnomAD constraints for {gene_symbol} (Status: {status_code}): {http_err}", file=sys.stderr)
            if response is not None and response.status_code in [400, 404, 422]:
                return None
                
        except requests.exceptions.RequestException as req_err:
            print(f"Network error querying gnomAD constraints for {gene_symbol}: {req_err}", file=sys.stderr)
            
        if attempt < max_retries - 1:
            sleep_time = backoff_factor * (2 ** attempt)
            time.sleep(sleep_time)
            
    return None

def query_gnomad_variant(chrom, pos, ref, alt, max_retries=3, backoff_factor=1):
    """
    Queries the gnomAD GraphQL API for a single variant's population frequency.
    Handles rate limiting (HTTP 429) and network issues gracefully.
    """
    # Normalize chromosome for gnomAD variant ID (remove 'chr' prefix)
    clean_chrom = chrom.replace("chr", "")
    
    # gnomAD variant ID format: chrom-pos-ref-alt
    gnomad_id = f"{clean_chrom}-{pos}-{ref}-{alt}"
    
    variables = {
        "variantId": gnomad_id,
        "dataset": "gnomad_r4"
    }
    
    headers = {
        "Content-Type": "application/json"
    }
    payload = {
        "query": GNOMAD_QUERY,
        "variables": variables
    }
    
    for attempt in range(max_retries):
        try:
            response = requests.post(
                GNOMAD_API_URL,
                headers=headers,
                json=payload,
                timeout=15
            )
            
            # Handle rate limiting (HTTP 429)
            if response.status_code == 429:
                retry_after = response.headers.get("Retry-After")
                wait_time = float(retry_after) if retry_after else (backoff_factor * (attempt + 1))
                print(f"gnomAD Rate limited (HTTP 429). Retrying in {wait_time:.2f} seconds...", file=sys.stderr)
                time.sleep(wait_time)
                continue
                
            response.raise_for_status()
            
            # Check for GraphQL errors
            res_json = response.json()
            if "errors" in res_json:
                print(f"GraphQL Errors for variant {gnomad_id}: {res_json['errors']}", file=sys.stderr)
                return None
                
            return res_json.get("data", {}).get("variant")
            
        except requests.exceptions.HTTPError as http_err:
            status_code = response.status_code if response is not None else "Unknown"
            print(f"HTTP Error querying gnomAD for {gnomad_id} (Status: {status_code}): {http_err}", file=sys.stderr)
            if response is not None and response.status_code in [400, 404, 422]:
                return None
                
        except requests.exceptions.RequestException as req_err:
            print(f"Network error querying gnomAD for {gnomad_id}: {req_err}", file=sys.stderr)
            
        # Exponential backoff delay for retries
        if attempt < max_retries - 1:
            sleep_time = backoff_factor * (2 ** attempt)
            print(f"Retrying gnomAD query for {gnomad_id} in {sleep_time}s...", file=sys.stderr)
            time.sleep(sleep_time)
            
    print(f"Failed to query gnomAD for {gnomad_id} after {max_retries} attempts.", file=sys.stderr)
    return None

def extract_allele_frequency(variant_data):
    """
    Extracts the population frequency from the gnomAD API response.
    Returns:
        float: Allele frequency if variant is found,
        None: If variant is not found in gnomAD.
    """
    if not variant_data:
        return None
        
    joint = variant_data.get("joint")
    genome = variant_data.get("genome")
    exome = variant_data.get("exome")
    
    # 1. Preferred calculation: joint allele frequency (harmonized exomes + genomes in v4)
    if joint and joint.get("an", 0) > 0:
        return joint["ac"] / joint["an"]
        
    # 2. Fallback to genome frequency
    if genome and genome.get("af") is not None:
        return genome["af"]
        
    # 3. Fallback to exome frequency
    if exome and exome.get("af") is not None:
        return exome["af"]
        
    # Default to 0.0 if the variant entry exists in gnomAD but has no allele counts
    return 0.0

def main():
    parser = argparse.ArgumentParser(description="Query gnomAD and VEP APIs to annotate and filter variants.")
    parser.add_argument(
        "--vcf",
        type=str,
        default=os.path.join("sample_data", "variants.vcf"),
        help="Path to the input VCF file (default: sample_data/variants.vcf)"
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=0.01,
        help="Max population allele frequency threshold for keeping variants (default: 0.01, or 1%%)"
    )
    args = parser.parse_args()
    
    print(f"Running pipeline step 2 (gnomAD filter) with threshold: {args.threshold} ({args.threshold*100:.2f}%)")
    print(f"Input VCF: {args.vcf}")
    
    variants = list(parse_vcf(args.vcf))
    if not variants:
        print("No variants found in VCF file.")
        return
        
    print(f"Loaded {len(variants)} variants. Starting VEP and gnomAD lookups...")
    
    combined_results = []
    
    for idx, var in enumerate(variants, 1):
        print(f"[{idx}/{len(variants)}] Processing variant {var['id']} ({var['chrom']}:{var['pos']} {var['ref']}->{var['alt']})...")
        
        # 1. Query VEP (consequences)
        vep_consequences = []
        try:
            time.sleep(0.1) # Proactive query delay
            vep_res = query_vep_variant(var['chrom'], var['pos'], var['ref'], var['alt'])
            if vep_res:
                vep_consequences = parse_vep_response(vep_res)
            else:
                vep_consequences = [{"gene": "Error", "consequence": "Failed to fetch VEP annotation"}]
        except Exception as e:
            print(f"VEP error for variant {var['id']}: {e}", file=sys.stderr)
            vep_consequences = [{"gene": "Error", "consequence": f"Unexpected VEP error: {str(e)}"}]
            
        # 2. Query gnomAD (frequencies)
        gnomad_af = None
        try:
            time.sleep(0.1) # Proactive query delay
            gnomad_res = query_gnomad_variant(var['chrom'], var['pos'], var['ref'], var['alt'])
            gnomad_af = extract_allele_frequency(gnomad_res)
        except Exception as e:
            print(f"gnomAD error for variant {var['id']}: {e}", file=sys.stderr)
            
        # 3. Apply filter threshold
        # AMBIGUITY NOTE: If a variant is not found in gnomAD (gnomad_af is None), it represents a
        # novel or extremely rare variant in reference germline populations, but could also be
        # a somatic driver or sequencing/assembly artifact. Because we want to retain rare candidates,
        # we treat absence as PASS by default.
        if gnomad_af is None:
            status = "PASS"
        elif gnomad_af > args.threshold:
            status = "FILTERED"
        else:
            status = "PASS"
            
        # Merge annotation consequences and gnomAD results
        for vc in vep_consequences:
            combined_results.append({
                "variant_id": var['id'],
                "gene": vc['gene'],
                "vep_consequence": vc['consequence'],
                "gnomad_af": gnomad_af,
                "status": status
            })
            
    if not combined_results:
        print("No results to display.")
        return

    # Formatted print of the consolidated results table
    print("\n" + "="*95)
    print("                       CONSOLIDATED VEP & gnomAD FILTER RESULTS")
    print(f"                         (FILTER THRESHOLD: {args.threshold} / {args.threshold*100:.2f}%)")
    print("="*95)
    
    # Column width determination
    var_width = max(len(r['variant_id']) for r in combined_results)
    gene_width = max(len(r['gene']) for r in combined_results)
    vep_width = max(len(r['vep_consequence']) for r in combined_results)
    af_width = 22 # Standard width for showing float / scientific / "not in gnomAD"
    status_width = 8
    
    var_width = max(var_width, 15)
    gene_width = max(gene_width, 8)
    vep_width = max(vep_width, 25)
    
    header_fmt = f"| {{:<{var_width}}} | {{:<{gene_width}}} | {{:<{vep_width}}} | {{:<{af_width}}} | {{:<{status_width}}} |"
    divider = f"+-{'-'*var_width}-+-{'-'*gene_width}-+-{'-'*vep_width}-+-{'-'*af_width}-+-{'-'*status_width}-+"
    
    print(divider)
    print(header_fmt.format("Variant ID", "Gene", "VEP Consequence", "gnomAD Allele Freq", "Status"))
    print(divider)
    for r in combined_results:
        af_val = r['gnomad_af']
        if af_val is None:
            af_str = "not in gnomAD"
        elif af_val == 0.0:
            af_str = "0.00000 (0.0%)"
        else:
            # Display scientific notation if very small, else float + percentage
            if af_val < 0.0001:
                af_str = f"{af_val:.4e} ({af_val*100:.5f}%)"
            else:
                af_str = f"{af_val:.5f} ({af_val*100:.2f}%)"
                
        status_str = r['status']
        print(header_fmt.format(r['variant_id'], r['gene'], r['vep_consequence'], af_str, status_str))
    print(divider)
    print(f"Total entries processed: {len(variants)} variants.\n")

if __name__ == "__main__":
    main()
