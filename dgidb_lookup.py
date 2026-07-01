#!/usr/bin/env python3
"""
DGIdb Lookup Script (Step 3)
Queries the DGIdb GraphQL API for drug-gene interactions for candidate genes.
"""

import sys
import time
import requests

DGIDB_API_URL = "https://dgidb.org/api/graphql"

DGIDB_QUERY = """
query GetGeneInteractions($names: [String!]!) {
  genes(names: $names) {
    nodes {
      name
      longName
      interactions {
        drug {
          name
        }
        interactionTypes {
          type
        }
      }
    }
  }
}
"""

def query_dgidb_gene(gene_symbol, max_retries=3, backoff_factor=1):
    """
    Queries the DGIdb GraphQL API for a single gene.
    Handles rate limiting (HTTP 429) and network issues gracefully.
    """
    # Defensive checks for placeholders or non-genes
    if not gene_symbol or gene_symbol in ["Error", "N/A", "Unknown", "unknown"]:
        return None
        
    variables = {
        "names": [gene_symbol]
    }
    
    headers = {
        "Content-Type": "application/json"
    }
    payload = {
        "query": DGIDB_QUERY,
        "variables": variables
    }
    
    for attempt in range(max_retries):
        try:
            response = requests.post(
                DGIDB_API_URL,
                headers=headers,
                json=payload,
                timeout=15
            )
            
            # Handle rate limiting (HTTP 429)
            if response.status_code == 429:
                retry_after = response.headers.get("Retry-After")
                wait_time = float(retry_after) if retry_after else (backoff_factor * (attempt + 1))
                print(f"DGIdb Rate limited (HTTP 429). Retrying in {wait_time:.2f} seconds...", file=sys.stderr)
                time.sleep(wait_time)
                continue
                
            response.raise_for_status()
            
            # Check for GraphQL errors
            res_json = response.json()
            if "errors" in res_json:
                print(f"GraphQL Errors for gene {gene_symbol}: {res_json['errors']}", file=sys.stderr)
                return None
                
            nodes = res_json.get("data", {}).get("genes", {}).get("nodes", [])
            if nodes:
                return nodes[0]
            return None
            
        except requests.exceptions.HTTPError as http_err:
            status_code = response.status_code if response is not None else "Unknown"
            print(f"HTTP Error querying DGIdb for {gene_symbol} (Status: {status_code}): {http_err}", file=sys.stderr)
            if response is not None and response.status_code in [400, 404, 422]:
                return None
                
        except requests.exceptions.RequestException as req_err:
            print(f"Network error querying DGIdb for {gene_symbol}: {req_err}", file=sys.stderr)
            
        # Exponential backoff delay for retries
        if attempt < max_retries - 1:
            sleep_time = backoff_factor * (2 ** attempt)
            print(f"Retrying DGIdb query for {gene_symbol} in {sleep_time}s...", file=sys.stderr)
            time.sleep(sleep_time)
            
    print(f"Failed to query DGIdb for {gene_symbol} after {max_retries} attempts.", file=sys.stderr)
    return None

def parse_dgidb_response(gene_data):
    """
    Parses the gene details returned by DGIdb and returns druggability details.
    Returns:
        dict: {
            "druggable": "Yes" or "No",
            "drugs": "Drug1 (type1); Drug2 (type2)..." or "no known drug interactions"
        }
    """
    if not gene_data:
        return {
            "druggable": "No",
            "drugs": "no known drug interactions"
        }
        
    interactions = gene_data.get("interactions", [])
    if not interactions:
        return {
            "druggable": "No",
            "drugs": "no known drug interactions"
        }
        
    # Extract details for the first 3 interactions
    drugs_list = []
    for inter in interactions[:3]:
        drug = inter.get("drug")
        if not drug:
            continue
        drug_name = drug.get("name", "Unknown Drug")
        
        # Get types
        types = [it.get("type") for it in inter.get("interactionTypes", []) if it.get("type")]
        type_str = ", ".join(types) if types else "unknown type"
        drugs_list.append(f"{drug_name} ({type_str})")
        
    if not drugs_list:
        return {
            "druggable": "No",
            "drugs": "no known drug interactions"
        }
        
    return {
        "druggable": "Yes",
        "drugs": "; ".join(drugs_list)
    }

def main():
    if len(sys.argv) < 2:
        print("Usage: dgidb_lookup.py <gene_symbol_1> [gene_symbol_2 ...]")
        sys.exit(1)
        
    genes = sys.argv[1:]
    print(f"Querying DGIdb for genes: {genes}")
    for gene in genes:
        res = query_dgidb_gene(gene)
        info = parse_dgidb_response(res)
        print(f"Gene: {gene} | Druggable: {info['druggable']} | Drugs: {info['drugs']}")

if __name__ == "__main__":
    main()
