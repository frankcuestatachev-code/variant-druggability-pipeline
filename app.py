import streamlit as st
import pandas as pd
import tempfile
import time
import os

# Import pipeline modular functions
from run_pipeline import execute_pipeline
from dgidb_lookup import query_dgidb_gene, parse_dgidb_response
from gnomad_filter import query_gnomad_gene_constraint

# Configure Streamlit page
st.set_page_config(
    page_title="Variant Annotation & Druggability Pipeline",
    layout="wide"
)

st.title("🧬 Variant Annotation & Druggability Pipeline")
st.markdown("Annotate genetic variants with VEP, filter by population rarity in gnomAD, and check known drug interactions in DGIdb.")

# Reorganize into visual tabs to prevent input conflicts
tab1, tab2, tab3 = st.tabs([
    "📂 Upload VCF File", 
    "📍 Query by Genomic Location", 
    "🧬 Query by Gene Name"
])

def render_results(results, download_key):
    # Formats display dataframe
    display_df = pd.DataFrame()
    display_df['Variant ID'] = [r['variant_id'] for r in results]
    display_df['Gene'] = [r['gene'] for r in results]
    display_df['VEP Consequence'] = [r['vep_consequence'] for r in results]
    display_df['gnomAD Frequency'] = ['not in gnomAD' if r['gnomad_af'] is None else f"{r['gnomad_af']:.8f}" for r in results]
    display_df['Filter Status'] = [r['status'] for r in results]
    display_df['Druggable (Yes/No)'] = [r['druggable'] for r in results]
    display_df['Known Drugs'] = [r['drugs'] for r in results]
    
    # Metrics
    total_variants = len(set(r["variant_id"] for r in results))
    pass_variants = len(set(r["variant_id"] for r in results if r["status"] == "PASS"))
    druggable_genes = len(set(r["gene"] for r in results if r["druggable"] == "Yes" and r["gene"] not in ["Error", "N/A"]))
    
    col1, col2, col3 = st.columns(3)
    col1.metric("Total Variants", total_variants)
    col2.metric("Rare Variants (PASS)", pass_variants)
    col3.metric("Druggable Target Genes", druggable_genes)
    
    # Show Table
    st.markdown("### 📊 Pipeline Results")
    st.dataframe(display_df, use_container_width=True)
    
    # Download Button
    csv_data = display_df.to_csv(index=False).encode('utf-8')
    st.download_button(
        label="📥 Download results as CSV",
        data=csv_data,
        file_name="variant_pipeline_results.csv",
        mime="text/csv",
        key=download_key
    )

# ==================== TAB 1: VCF FILE UPLOAD ====================
with tab1:
    st.header("Upload VCF File")
    st.markdown("Select an input VCF file to run the VEP and gnomAD pipelines on all containing records.")
    
    uploaded_file = st.file_uploader("Select VCF File", type=["vcf"], key="vcf_uploader")
    
    threshold_t1 = st.slider(
        "gnomAD Allele Frequency Threshold",
        min_value=0.0001,
        max_value=0.05,
        value=0.01,
        step=0.001,
        format="%.4f",
        key="threshold_t1"
    )
    
    col_run, col_demo = st.columns([1, 4])
    run_vcf = col_run.button("🚀 Run VCF Pipeline", type="primary", disabled=(uploaded_file is None), key="btn_run_vcf")
    run_demo = col_demo.button("🔍 Run Pipeline with Sample Demo VCF", key="btn_run_demo")
    
    vcf_input_path = None
    is_temp = False
    
    if run_vcf and uploaded_file:
        with tempfile.NamedTemporaryFile(delete=False, suffix=".vcf") as tmp:
            tmp.write(uploaded_file.getvalue())
            vcf_input_path = tmp.name
        is_temp = True
    elif run_demo:
        demo_path = os.path.join("sample_data", "variants.vcf")
        if os.path.exists(demo_path):
            vcf_input_path = demo_path
            
    if vcf_input_path:
        progress_bar = st.progress(0.0)
        status_text = st.empty()
        
        def ui_progress_callback(current, total, message):
            frac = current / total
            frac = max(0.0, min(1.0, frac))
            progress_bar.progress(frac)
            status_text.text(f"[{current}/{total}] {message}")
            
        try:
            with st.spinner("Processing VCF variants..."):
                results = execute_pipeline(vcf_input_path, threshold_t1, progress_callback=ui_progress_callback)
                
            if results:
                progress_bar.progress(1.0)
                status_text.success("🎉 Pipeline execution completed successfully!")
                render_results(results, "vcf_download")
            else:
                st.warning("No variants were parsed or successfully annotated from the input file.")
                
        except Exception as e:
            st.error(f"An unexpected error occurred during pipeline execution: {e}")
            
        finally:
            if is_temp and vcf_input_path and os.path.exists(vcf_input_path):
                try:
                    os.remove(vcf_input_path)
                except Exception:
                    pass

# ==================== TAB 2: GENOMIC LOCATION QUERY ====================
with tab2:
    st.header("Query by Genomic Location")
    st.markdown("Query the database directly using exact coordinates to evaluate a variant.")
    
    location_input = st.text_input(
        "Genomic Coordinate", 
        value="7:140753336:A:T", 
        help="Format: 'chr:pos' (defaults alleles to A->T) or 'chr:pos:ref:alt' (e.g. 7:140753336:A:T)",
        key="location_input_field"
    )
    
    threshold_t2 = st.slider(
        "gnomAD Allele Frequency Threshold",
        min_value=0.0001,
        max_value=0.05,
        value=0.01,
        step=0.001,
        format="%.4f",
        key="threshold_t2"
    )
    
    if st.button("🚀 Run Location Pipeline", type="primary", key="btn_run_location"):
        parts = location_input.split(":")
        chrom = None
        if len(parts) >= 4:
            chrom, pos, ref, alt = parts[:4]
        elif len(parts) == 2:
            chrom, pos = parts
            ref, alt = "A", "T"  # Default mock alleles
        else:
            st.error("Invalid coordinate format. Please use 'chr:pos' or 'chr:pos:ref:alt'.")
            
        if chrom:
            mocked_variants = [{
                "chrom": chrom,
                "pos": pos,
                "id": f"{chrom}:{pos}_{ref}/{alt}",
                "ref": ref,
                "alt": alt
            }]
            
            progress_bar = st.progress(0.0)
            status_text = st.empty()
            
            def loc_progress_callback(current, total, message):
                frac = current / total
                frac = max(0.0, min(1.0, frac))
                progress_bar.progress(frac)
                status_text.text(f"[{current}/{total}] {message}")
                
            try:
                with st.spinner("Processing coordinate..."):
                    results = execute_pipeline(threshold=threshold_t2, progress_callback=loc_progress_callback, variants=mocked_variants)
                    
                if results:
                    progress_bar.progress(1.0)
                    status_text.success("🎉 Coordinate queried successfully!")
                    render_results(results, "loc_download")
                else:
                    st.warning("Failed to obtain VEP/gnomAD annotations for this location.")
            except Exception as e:
                st.error(f"Error executing location pipeline: {e}")

# ==================== TAB 3: GENE TARGET LOOKUP ====================
with tab3:
    st.header("Query by Gene Name")
    st.markdown("Perform a direct drug target lookup on a gene. Bypasses variants and VEP/gnomAD pipelines entirely.")
    
    gene_input = st.text_input(
        "Gene Symbol", 
        value="BRCA1", 
        help="Enter a gene symbol (e.g. BRCA1, BRAF, EGFR)",
        key="gene_input_field"
    )
    
    if st.button("🔍 Check Gene Druggability", type="primary", key="btn_run_gene"):
        if not gene_input.strip():
            st.error("Please enter a valid gene symbol.")
        else:
            try:
                # Query gnomAD constraints
                with st.spinner(f"Querying gnomAD constraints for gene {gene_input.strip()}..."):
                    constraint_info = query_gnomad_gene_constraint(gene_input.strip())
                
                # Query DGIdb targeting
                with st.spinner(f"Querying DGIdb for gene {gene_input.strip()}..."):
                    res = query_dgidb_gene(gene_input.strip())
                    info = parse_dgidb_response(res)
                    
                st.success(f"Gene query complete!")
                
                # Render constraints
                st.markdown("### 📊 gnomAD Gene Constraint Metrics")
                if constraint_info:
                    c1, c2 = st.columns(2)
                    pli_val = constraint_info["pLI"]
                    loeuf_val = constraint_info["oe_lof_upper"]
                    
                    pli_str = f"{pli_val:.4e}" if (pli_val is not None and pli_val < 0.001 and pli_val > 0) else (f"{pli_val:.4f}" if pli_val is not None else "N/A")
                    loeuf_str = f"{loeuf_val:.4f}" if loeuf_val is not None else "N/A"
                    
                    c1.metric(label="pLI (Loss-of-Function Intolerance)", value=pli_str)
                    c2.metric(label="LOEUF (Obs/Exp Upper Bound Fraction)", value=loeuf_str)
                    
                    st.info(
                        "ℹ️ **What these scores mean:**\n\n"
                        "A high pLI score &ge; 0.9 or low LOEUF score < 0.6 indicates that mutations in this gene are heavily constrained and exceptionally rare in the healthy population."
                    )
                else:
                    st.warning("No gnomAD gene constraint metrics found for this gene symbol.")
                    
                # Format display dataframe
                df_gene = pd.DataFrame([{
                    "Gene": gene_input.strip(),
                    "Druggable (Yes/No)": info["druggable"],
                    "Known Drugs": info["drugs"]
                }])
                
                # Display results
                st.markdown("### 💊 Gene Druggability Results")
                st.dataframe(df_gene, use_container_width=True)
                
                csv_data = df_gene.to_csv(index=False).encode('utf-8')
                st.download_button(
                    label="📥 Download results as CSV",
                    data=csv_data,
                    file_name=f"{gene_input.strip()}_druggability_results.csv",
                    mime="text/csv",
                    key="gene_download"
                )
            except Exception as e:
                st.error(f"Error querying gene targets: {e}")
