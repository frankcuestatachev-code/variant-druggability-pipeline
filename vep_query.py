#!/usr/bin/env python3
"""
Variant Annotation Script (Step 1)
Queries the Ensembl VEP REST API to retrieve consequence and gene information
for genetic variants listed in a VCF file.
"""

import sys
import os
import time
import requests

VEP_API_URL = "https://rest.ensembl.org/vep/human/region"

def parse_vcf(vcf_path):
    """
    Parses a VCF file and yields variants as dictionaries.
    """
    if not os.path.exists(vcf_path):
        print(f"Error: VCF file not found at '{vcf_path}'", file=sys.stderr)
        return

    with open(vcf_path, 'r') as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            parts = line.split('\t')
            if len(parts) < 5:
                print(f"Warning: Line {line_num} has fewer than 5 columns. Skipping.", file=sys.stderr)
                continue
            
            chrom, pos, var_id, ref, alt = parts[:5]
            yield {
                "chrom": chrom,
                "pos": pos,
                "id": var_id if var_id != "." else f"{chrom}:{pos}_{ref}/{alt}",
                "ref": ref,
                "alt": alt
            }

def query_vep_variant(chrom, pos, ref, alt, max_retries=3, backoff_factor=1):
    """
    Queries the Ensembl VEP REST API for a single variant.
    Handles rate limiting (HTTP 429) and temporary network issues.
    """
    # Normalize chromosome name for Ensembl (remove 'chr' prefix if present)
    clean_chrom = chrom.replace("chr", "")
    
    # Construct the region variant format for VEP: [chr]:[start]-[end]:[strand]/[allele]
    # For SNVs, start and end coordinates are the same
    # We query the positive strand (1) with the alternate allele
    region_str = f"{clean_chrom}:{pos}-{pos}:1/{alt}"
    
    headers = {
        "Content-Type": "application/json",
        "Accept": "application/json"
    }
    payload = {"variants": [region_str]}
    
    for attempt in range(max_retries):
        try:
            response = requests.post(
                VEP_API_URL,
                headers=headers,
                json=payload,
                timeout=15
            )
            
            # Handle rate limiting
            if response.status_code == 429:
                retry_after = response.headers.get("Retry-After")
                # Wait time is either the header's value or backoff-based
                wait_time = float(retry_after) if retry_after else (backoff_factor * (attempt + 1))
                print(f"Rate limited (HTTP 429). Retrying in {wait_time:.2f} seconds...", file=sys.stderr)
                time.sleep(wait_time)
                continue
                
            response.raise_for_status()
            return response.json()
            
        except requests.exceptions.HTTPError as http_err:
            # Handle client/server errors
            status_code = response.status_code if response is not None else "Unknown"
            print(f"HTTP Error querying variant {chrom}:{pos} {ref}->{alt} (Status: {status_code}): {http_err}", file=sys.stderr)
            # Don't retry on 400 Bad Request or other non-transient errors
            if response is not None and response.status_code in [400, 404, 422]:
                try:
                    error_json = response.json()
                    error_msg = error_json.get("error", "No detailed error message.")
                    print(f"API Error Details: {error_msg}", file=sys.stderr)
                except Exception:
                    pass
                return None
            
        except requests.exceptions.RequestException as req_err:
            # Handle connection/timeout errors
            print(f"Network error querying variant {chrom}:{pos} {ref}->{alt}: {req_err}", file=sys.stderr)
            
        # Exponential backoff delay for retries
        if attempt < max_retries - 1:
            sleep_time = backoff_factor * (2 ** attempt)
            print(f"Retrying variant {chrom}:{pos} in {sleep_time}s...", file=sys.stderr)
            time.sleep(sleep_time)
            
    print(f"Failed to query variant {chrom}:{pos} {ref}->{alt} after {max_retries} attempts.", file=sys.stderr)
    return None

def parse_vep_response(response_data):
    """
    Parses VEP API response and returns unique (gene, consequence) pairs.
    """
    if not response_data or not isinstance(response_data, list):
        return []
    
    parsed_consequences = []
    seen_pairs = set()
    
    for item in response_data:
        # Check transcript consequences (coding/non-coding transcript impacts)
        transcript_consequences = item.get("transcript_consequences", [])
        if transcript_consequences:
            for tc in transcript_consequences:
                # Use gene symbol if available, fallback to gene ID
                gene = tc.get("gene_symbol", tc.get("gene_id", "Unknown"))
                conseq_terms = tc.get("consequence_terms", ["unknown_consequence"])
                conseq_str = ", ".join(conseq_terms)
                
                pair = (gene, conseq_str)
                if pair not in seen_pairs:
                    seen_pairs.add(pair)
                    parsed_consequences.append({
                        "gene": gene,
                        "consequence": conseq_str
                    })
        else:
            # If no transcript consequences, look for other consequences (e.g. intergenic)
            consequences_found = False
            for key in ["intergenic_consequences", "regulatory_feature_consequences"]:
                conseqs = item.get(key, [])
                for c in conseqs:
                    conseq_terms = c.get("consequence_terms", [])
                    if conseq_terms:
                        pair = ("N/A", ", ".join(conseq_terms))
                        if pair not in seen_pairs:
                            seen_pairs.add(pair)
                            parsed_consequences.append({
                                "gene": "N/A",
                                "consequence": ", ".join(conseq_terms)
                            })
                        consequences_found = True
                        
            if not consequences_found:
                parsed_consequences.append({
                    "gene": "N/A",
                    "consequence": "intergenic / unknown"
                })
                
    return parsed_consequences

def main():
    vcf_file = os.path.join("sample_data", "variants.vcf")
    print(f"Reading VCF file: {vcf_file}")
    
    variants = list(parse_vcf(vcf_file))
    if not variants:
        print("No variants found to annotate.")
        return
        
    print(f"Loaded {len(variants)} variants from VCF. Querying Ensembl VEP API...")
    
    annotated_results = []
    
    for idx, var in enumerate(variants, 1):
        print(f"[{idx}/{len(variants)}] Querying VEP for variant {var['id']} ({var['chrom']}:{var['pos']} {var['ref']}->{var['alt']})...")
        
        # Ensembl REST API suggests keeping GET/POST requests per second below 15.
        # Since we query one by one, adding a tiny delay respects the rate limit proactively.
        time.sleep(0.1) 
        
        try:
            response = query_vep_variant(var['chrom'], var['pos'], var['ref'], var['alt'])
            if response:
                consequences = parse_vep_response(response)
                for con in consequences:
                    annotated_results.append({
                        "variant_id": var['id'],
                        "gene": con['gene'],
                        "consequence": con['consequence']
                    })
            else:
                annotated_results.append({
                    "variant_id": var['id'],
                    "gene": "Error",
                    "consequence": "Failed to fetch annotations"
                })
        except Exception as e:
            print(f"Unexpected error processing variant {var['id']}: {e}", file=sys.stderr)
            annotated_results.append({
                "variant_id": var['id'],
                "gene": "Error",
                "consequence": f"Unexpected error: {str(e)}"
            })
            
    if not annotated_results:
        print("No annotation results to display.")
        return

    # Print the clean formatted table
    print("\n" + "="*80)
    print("                        VEP ANNOTATION RESULTS")
    print("="*80)
    
    # Determine column widths
    var_width = max(len(r['variant_id']) for r in annotated_results)
    gene_width = max(len(r['gene']) for r in annotated_results)
    conseq_width = max(len(r['consequence']) for r in annotated_results)
    
    # Ensure minimum widths
    var_width = max(var_width, 15)
    gene_width = max(gene_width, 8)
    conseq_width = max(conseq_width, 25)
    
    header_fmt = f"| {{:<{var_width}}} | {{:<{gene_width}}} | {{:<{conseq_width}}} |"
    divider = f"+-{'-'*var_width}-+-{'-'*gene_width}-+-{'-'*conseq_width}-+"
    
    print(divider)
    print(header_fmt.format("Variant ID", "Gene", "Consequence Type"))
    print(divider)
    for r in annotated_results:
        print(header_fmt.format(r['variant_id'], r['gene'], r['consequence']))
    print(divider)
    print(f"Total processed: {len(variants)} variants.\n")

if __name__ == "__main__":
    main()
