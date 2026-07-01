#!/usr/bin/env python3
"""
Master Bioinformatics Pipeline Entrypoint (run_pipeline.py)
Executes VEP annotation, gnomAD rare-variant filtering, and DGIdb druggability lookup.
Writes the final consolidated report to CSV and prints a clean summary table.
"""

import os
import sys
import time
import argparse
import csv

# Import modular components from steps 1, 2, and 3
from vep_query import parse_vcf, query_vep_variant, parse_vep_response
from gnomad_filter import query_gnomad_variant, extract_allele_frequency
from dgidb_lookup import query_dgidb_gene, parse_dgidb_response

def execute_pipeline(input_vcf=None, threshold=0.01, progress_callback=None, variants=None):
    """
    Core pipeline query loop. Runs VEP, gnomAD, and DGIdb querying.
    Returns:
        list of dicts containing consolidated results.
    """
    # 1. Parse VCF variants
    if variants is None:
        variants = list(parse_vcf(input_vcf))
    if not variants:
        return []

    variant_annotations = []
    passing_genes = set()
    total = len(variants)

    # 2. Run VEP annotation and gnomAD querying in sequence for each variant
    for idx, var in enumerate(variants, 1):
        msg = f"variant {var['id']} ({var['chrom']}:{var['pos']} {var['ref']}->{var['alt']})"
        if progress_callback:
            progress_callback(idx, total, f"Querying VEP & gnomAD for {msg}...")
        else:
            print(f"[{idx}/{total}] Processing {msg}...")
        
        # Query VEP
        if not progress_callback:
            print(f"  -> Querying VEP for variant {idx}/{total}...")
        time.sleep(0.1)  # Proactive API rate limit delay
        vep_consequences = []
        try:
            vep_res = query_vep_variant(var['chrom'], var['pos'], var['ref'], var['alt'])
            if vep_res:
                vep_consequences = parse_vep_response(vep_res)
            else:
                vep_consequences = [{"gene": "Error", "consequence": "Failed to fetch VEP annotation"}]
        except Exception as e:
            vep_consequences = [{"gene": "Error", "consequence": f"Unexpected VEP error: {str(e)}"}]

        # Query gnomAD
        if not progress_callback:
            print(f"  -> Querying gnomAD for variant {idx}/{total}...")
        time.sleep(0.1)  # Proactive API rate limit delay
        gnomad_af = None
        try:
            gnomad_res = query_gnomad_variant(var['chrom'], var['pos'], var['ref'], var['alt'])
            gnomad_af = extract_allele_frequency(gnomad_res)
        except Exception as e:
            pass

        # Apply rarity filtering
        if gnomad_af is None:
            # AMBIGUITY NOTE: If a variant is not present in gnomAD, it represents a novel
            # variant, a somatic mutation, or a sequencing artifact. We assume PASS by default.
            status = "PASS"
        elif gnomad_af > threshold:
            status = "FILTERED"
        else:
            status = "PASS"

        # Record annotations and track genes that passed the filter
        for vc in vep_consequences:
            gene = vc["gene"]
            variant_annotations.append({
                "variant_id": var["id"],
                "gene": gene,
                "vep_consequence": vc["consequence"],
                "gnomad_af": gnomad_af,
                "status": status
            })
            if status == "PASS" and gene not in ["Error", "N/A", "Unknown", "unknown"]:
                passing_genes.add(gene)

    # 3. Batch lookup drug targeting for unique genes that PASSED the gnomAD filter
    dgidb_cache = {}
    if passing_genes:
        total_genes = len(passing_genes)
        if not progress_callback:
            print(f"Annotation steps complete. {total_genes} genes passed gnomAD filtering.")
            print("Querying DGIdb database for drug targets...")
        for g_idx, gene in enumerate(passing_genes, 1):
            msg = f"Querying DGIdb for gene {gene}..."
            if progress_callback:
                progress_callback(total, total, f"[{g_idx}/{total_genes}] {msg}")
            else:
                print(f"[{g_idx}/{total_genes}] {msg}")
            time.sleep(0.1)  # Proactive API rate limit delay
            try:
                res = query_dgidb_gene(gene)
                info = parse_dgidb_response(res)
                dgidb_cache[gene] = info
            except Exception as e:
                dgidb_cache[gene] = {"druggable": "No", "drugs": f"Error querying DGIdb: {str(e)}"}
    else:
        if not progress_callback:
            print("No genes passed the gnomAD frequency filter; skipping DGIdb targeting checks.")

    # 4. Consolidate and merge all results
    final_results = []
    for ann in variant_annotations:
        gene = ann["gene"]
        status = ann["status"]
        
        # Populate druggability fields based on filter status
        if status == "FILTERED":
            druggable = "No"
            drugs = "N/A (filtered)"
        else:
            dgidb_info = dgidb_cache.get(gene)
            if dgidb_info:
                druggable = dgidb_info["druggable"]
                drugs = dgidb_info["drugs"]
            else:
                druggable = "No"
                drugs = "no known drug interactions"

        final_results.append({
            "variant_id": ann["variant_id"],
            "gene": gene,
            "vep_consequence": ann["vep_consequence"],
            "gnomad_af": ann["gnomad_af"],
            "status": status,
            "druggable": druggable,
            "drugs": drugs
        })
        
    return final_results

def write_and_print_results(final_results, threshold, output_csv):
    # 5. Write results to CSV file
    try:
        with open(output_csv, "w", newline="") as csvfile:
            fieldnames = [
                "Variant ID", "Gene", "VEP Consequence", 
                "gnomAD Frequency", "Filter Status", "Druggable", "Known Drugs"
            ]
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            
            for row in final_results:
                af = row["gnomad_af"]
                af_str = "not in gnomAD" if af is None else f"{af:.8f}"
                writer.writerow({
                    "Variant ID": row["variant_id"],
                    "Gene": row["gene"],
                    "VEP Consequence": row["vep_consequence"],
                    "gnomAD Frequency": af_str,
                    "Filter Status": row["status"],
                    "Druggable": row["druggable"],
                    "Known Drugs": row["drugs"]
                })
        print(f"Successfully wrote final report to: {output_csv}")
    except Exception as e:
        print(f"Error writing to CSV: {e}", file=sys.stderr)

    # 6. Print consolidated table to console
    print("\n" + "="*125)
    print("                                              CONSOLIDATED ANNOTATION & DRUGGABILITY REPORT")
    print(f"                                                (FREQ FILTER THRESHOLD: {threshold})")
    print("="*125)

    # Column width determinations for nice spacing
    var_width = max(len(r['variant_id']) for r in final_results) if final_results else 15
    gene_width = max(len(r['gene']) for r in final_results) if final_results else 8
    vep_width = max(len(r['vep_consequence']) for r in final_results) if final_results else 25
    af_width = 18
    status_width = 13
    drug_status_width = 9
    drugs_width = max(len(r['drugs']) for r in final_results) if final_results else 25
    
    # Ensure minimum widths
    var_width = max(var_width, 15)
    gene_width = max(gene_width, 8)
    vep_width = max(vep_width, 25)
    drugs_width = max(drugs_width, 25)
    
    # Limit max column width for drugs to prevent excessive wrapping on screen
    drugs_width = min(drugs_width, 35)

    header_fmt = f"| {{:<{var_width}}} | {{:<{gene_width}}} | {{:<{vep_width}}} | {{:<{af_width}}} | {{:<{status_width}}} | {{:<{drug_status_width}}} | {{:<{drugs_width}}} |"
    divider = f"+-{'-'*var_width}-+-{'-'*gene_width}-+-{'-'*vep_width}-+-{'-'*af_width}-+-{'-'*status_width}-+-{'-'*drug_status_width}-+-{'-'*drugs_width}-+"

    print(divider)
    print(header_fmt.format("Variant ID", "Gene", "VEP Consequence", "gnomAD Freq", "Filter Status", "Druggable", "Known Drugs"))
    print(divider)
    for r in final_results:
        af_val = r['gnomad_af']
        if af_val is None:
            af_str = "not in gnomAD"
        elif af_val == 0.0:
            af_str = "0.00%"
        elif af_val < 0.0001:
            af_str = f"{af_val:.4e}"
        else:
            af_str = f"{af_val*100:.2f}%"

        # Truncate drugs display string if it exceeds width limit to keep console neat
        drugs_display = r['drugs']
        if len(drugs_display) > drugs_width:
            drugs_display = drugs_display[:drugs_width-3] + "..."

        print(header_fmt.format(
            r['variant_id'], 
            r['gene'], 
            r['vep_consequence'], 
            af_str, 
            r['status'], 
            r['druggable'], 
            drugs_display
        ))
    print(divider)
    print(f"Pipeline processing complete. Total variants queried: {len(final_results)}.\n")

def write_single_gene_csv(gene_symbol, dgidb_info, output_csv):
    try:
        with open(output_csv, "w", newline="") as csvfile:
            fieldnames = [
                "Variant ID", "Gene", "VEP Consequence", 
                "gnomAD Frequency", "Filter Status", "Druggable", "Known Drugs"
            ]
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerow({
                "Variant ID": "N/A",
                "Gene": gene_symbol,
                "VEP Consequence": "N/A (gene search)",
                "gnomAD Frequency": "N/A (gene search)",
                "Filter Status": "PASS",
                "Druggable": dgidb_info["druggable"],
                "Known Drugs": dgidb_info["drugs"]
            })
        print(f"Successfully wrote single gene report to: {output_csv}")
    except Exception as e:
        print(f"Error writing to CSV: {e}", file=sys.stderr)

def main():
    parser = argparse.ArgumentParser(description="Run the genomic variant annotation & druggability pipeline.")
    
    group = parser.add_mutually_exclusive_group(required=False)
    group.add_argument(
        "--input",
        type=str,
        help="Path to the input VCF file (default: sample_data/variants.vcf)"
    )
    group.add_argument(
        "--location",
        type=str,
        help="Single coordinate location (e.g., '17:43045712' or '17:43045712:A:T')"
    )
    group.add_argument(
        "--gene",
        type=str,
        help="Single gene name (e.g., 'BRCA1')"
    )
    
    parser.add_argument(
        "--threshold",
        type=float,
        default=0.01,
        help="Max population allele frequency threshold for keeping variants (default: 0.01, or 1%%)"
    )
    parser.add_argument(
        "--output",
        type=str,
        default="results.csv",
        help="Path to output CSV file (default: results.csv)"
    )
    args = parser.parse_args()

    # Default to sample VCF if no option is provided
    if not args.input and not args.location and not args.gene:
        args.input = os.path.join("sample_data", "variants.vcf")

    print("="*80)
    print("                    STARTING BIOINFORMATICS PIPELINE RUN")
    print("="*80)
    
    if args.input:
        print(f"Input VCF:  {args.input}")
        print(f"Threshold:  {args.threshold} ({args.threshold*100:.2f}%)")
        print(f"Output CSV: {args.output}")
        print("-"*80)
        
        final_results = execute_pipeline(args.input, args.threshold)
        if not final_results:
            print("No variants to process or error occurred. Exiting.", file=sys.stderr)
            sys.exit(1)
        write_and_print_results(final_results, args.threshold, args.output)

    elif args.location:
        print(f"Input Coordinate Location: {args.location}")
        print(f"Threshold:  {args.threshold} ({args.threshold*100:.2f}%)")
        print(f"Output CSV: {args.output}")
        print("-"*80)
        
        # Parse location: "chr:pos" or "chr:pos:ref:alt"
        parts = args.location.split(":")
        if len(parts) >= 4:
            chrom, pos, ref, alt = parts[:4]
        elif len(parts) == 2:
            chrom, pos = parts
            ref, alt = "A", "T"  # Default mock alleles
        else:
            print("Error: Invalid location format. Use 'chr:pos' or 'chr:pos:ref:alt'.", file=sys.stderr)
            sys.exit(1)
            
        mocked_variants = [{
            "chrom": chrom,
            "pos": pos,
            "id": f"{chrom}:{pos}_{ref}/{alt}",
            "ref": ref,
            "alt": alt
        }]
        
        final_results = execute_pipeline(threshold=args.threshold, variants=mocked_variants)
        if not final_results:
            print("No variants processed or VEP/gnomAD errors occurred. Exiting.", file=sys.stderr)
            sys.exit(1)
        write_and_print_results(final_results, args.threshold, args.output)

    elif args.gene:
        print(f"Input Gene: {args.gene}")
        print("-"*80)
        print(f"Querying DGIdb database for gene {args.gene}...")
        time.sleep(0.1)
        res = query_dgidb_gene(args.gene)
        dgidb_info = parse_dgidb_response(res)
        
        print("\n" + "="*80)
        print(f"                        DGIdb DRUGGABILITY REPORT")
        print("="*80)
        print(f"Gene:         {args.gene}")
        print(f"Druggable:    {dgidb_info['druggable']}")
        print(f"Known Drugs:  {dgidb_info['drugs']}")
        print("="*80)
        
        # Write single-row report to results.csv
        write_single_gene_csv(args.gene, dgidb_info, args.output)

if __name__ == "__main__":
    main()
