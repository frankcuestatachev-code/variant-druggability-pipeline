#!/usr/bin/env python3
"""
HTML Report Compiler for Variant Druggability Pipeline
Converts results.csv into a styled HTML dashboard.
"""

import os
import csv
import json

def generate_report():
    csv_path = "results.csv"
    html_path = "report.html"
    
    if not os.path.exists(csv_path):
        print("Error: results.csv not found. Run the pipeline first.")
        return
        
    rows = []
    with open(csv_path, 'r') as f:
        reader = csv.DictReader(f)
        for r in reader:
            rows.append(r)
            
    # Compute metrics
    total_variants = len(set(r["Variant ID"] for r in rows))
    pass_variants = len(set(r["Variant ID"] for r in rows if r["Filter Status"] == "PASS"))
    druggable_variants = len(set(r["Gene"] for r in rows if r["Druggable"] == "Yes" and r["Gene"] not in ["Error", "N/A"]))
    
    # JSON dump for interactive JS table search/sorting
    data_json = json.dumps(rows)
    
    html_content = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Variant Annotation & Druggability Pipeline Report</title>
    <link href="https://fonts.googleapis.com/css2?family=Plus+Jakarta+Sans:wght@300;400;500;600;700&display=swap" rel="stylesheet">
    <style>
        :root {{
            --bg-color: #0b0f19;
            --card-bg: rgba(17, 24, 39, 0.7);
            --border-color: rgba(255, 255, 255, 0.08);
            --text-primary: #f3f4f6;
            --text-secondary: #9ca3af;
            --accent-green: #10b981;
            --accent-red: #ef4444;
            --accent-purple: #8b5cf6;
            --accent-blue: #3b82f6;
        }}
        
        * {{
            margin: 0;
            padding: 0;
            box-sizing: border-box;
        }}
        
        body {{
            background-color: var(--bg-color);
            color: var(--text-primary);
            font-family: 'Plus Jakarta Sans', sans-serif;
            padding: 2rem;
            min-height: 100vh;
            background-image: 
                radial-gradient(at 0% 0%, rgba(139, 92, 246, 0.15) 0px, transparent 50%),
                radial-gradient(at 100% 100%, rgba(16, 185, 129, 0.1) 0px, transparent 50%);
        }}
        
        header {{
            max-width: 1400px;
            margin: 0 auto 2.5rem auto;
            display: flex;
            justify-content: space-between;
            align-items: center;
        }}
        
        h1 {{
            font-size: 1.8rem;
            font-weight: 700;
            letter-spacing: -0.025em;
            background: linear-gradient(to right, #f3f4f6, #9ca3af);
            -webkit-background-clip: text;
            -webkit-text-fill-color: transparent;
        }}
        
        .pipeline-tag {{
            font-size: 0.75rem;
            font-weight: 600;
            background: rgba(139, 92, 246, 0.15);
            color: #c084fc;
            padding: 0.35rem 0.75rem;
            border-radius: 9999px;
            border: 1px solid var(--border-color);
        }}
        
        .metrics-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(280px, 1fr));
            gap: 1.5rem;
            max-width: 1400px;
            margin: 0 auto 2.5rem auto;
        }}
        
        .metric-card {{
            background: var(--card-bg);
            border: 1px solid var(--border-color);
            padding: 1.5rem;
            border-radius: 16px;
            backdrop-filter: blur(16px);
            display: flex;
            flex-direction: column;
            gap: 0.5rem;
            box-shadow: 0 4px 30px rgba(0, 0, 0, 0.2);
        }}
        
        .metric-label {{
            font-size: 0.85rem;
            color: var(--text-secondary);
            font-weight: 500;
        }}
        
        .metric-value {{
            font-size: 2.2rem;
            font-weight: 700;
            letter-spacing: -0.03em;
        }}
        
        .metric-desc {{
            font-size: 0.75rem;
            color: var(--text-secondary);
        }}
        
        .controls {{
            max-width: 1400px;
            margin: 0 auto 1.5rem auto;
            display: flex;
            gap: 1rem;
            flex-wrap: wrap;
            align-items: center;
        }}
        
        .search-bar {{
            background: var(--card-bg);
            border: 1px solid var(--border-color);
            padding: 0.75rem 1.25rem;
            border-radius: 12px;
            color: var(--text-primary);
            font-family: inherit;
            width: 320px;
            outline: none;
            transition: all 0.2s;
        }}
        
        .search-bar:focus {{
            border-color: var(--accent-purple);
            box-shadow: 0 0 0 3px rgba(139, 92, 246, 0.25);
        }}
        
        .filter-btn {{
            background: var(--card-bg);
            border: 1px solid var(--border-color);
            padding: 0.75rem 1.25rem;
            border-radius: 12px;
            color: var(--text-primary);
            cursor: pointer;
            font-family: inherit;
            font-weight: 500;
            transition: all 0.2s;
        }}
        
        .filter-btn:hover, .filter-btn.active {{
            background: rgba(139, 92, 246, 0.15);
            border-color: var(--accent-purple);
            color: #d8b4fe;
        }}
        
        .table-container {{
            max-width: 1400px;
            margin: 0 auto;
            background: var(--card-bg);
            border: 1px solid var(--border-color);
            border-radius: 16px;
            overflow: hidden;
            backdrop-filter: blur(16px);
            box-shadow: 0 4px 30px rgba(0, 0, 0, 0.2);
        }}
        
        table {{
            width: 100%;
            border-collapse: collapse;
            text-align: left;
        }}
        
        th {{
            background: rgba(255, 255, 255, 0.02);
            padding: 1.25rem 1.5rem;
            font-size: 0.85rem;
            font-weight: 600;
            color: var(--text-secondary);
            border-bottom: 1px solid var(--border-color);
        }}
        
        td {{
            padding: 1.25rem 1.5rem;
            font-size: 0.9rem;
            border-bottom: 1px solid rgba(255, 255, 255, 0.04);
            white-space: normal;
            word-break: break-word;
        }}
        
        tr:hover td {{
            background: rgba(255, 255, 255, 0.01);
        }}
        
        .status-badge {{
            display: inline-flex;
            align-items: center;
            padding: 0.25rem 0.75rem;
            border-radius: 9999px;
            font-size: 0.75rem;
            font-weight: 600;
        }}
        
        .status-badge.pass {{
            background: rgba(16, 185, 129, 0.1);
            color: #34d399;
            border: 1px solid rgba(16, 185, 129, 0.2);
        }}
        
        .status-badge.filtered {{
            background: rgba(239, 68, 68, 0.1);
            color: #f87171;
            border: 1px solid rgba(239, 68, 68, 0.2);
        }}
        
        .druggable-badge {{
            display: inline-flex;
            align-items: center;
            padding: 0.25rem 0.75rem;
            border-radius: 8px;
            font-size: 0.75rem;
            font-weight: 600;
        }}
        
        .druggable-badge.yes {{
            background: rgba(139, 92, 246, 0.1);
            color: #a78bfa;
            border: 1px solid rgba(139, 92, 246, 0.2);
        }}
        
        .druggable-badge.no {{
            background: rgba(255, 255, 255, 0.03);
            color: var(--text-secondary);
            border: 1px solid var(--border-color);
        }}
        
        .variant-id {{
            font-family: monospace;
            font-size: 0.85rem;
            color: var(--accent-blue);
        }}
        
        .gene-sym {{
            font-weight: 600;
            color: #fff;
        }}
        
        .consequence-tag {{
            font-size: 0.8rem;
            color: #d1d5db;
        }}
        
        .drug-list {{
            font-size: 0.8rem;
            color: var(--text-secondary);
            line-height: 1.4;
        }}
    </style>
</head>
<body>
    <header>
        <div>
            <h1>Variant Druggability Dashboard</h1>
            <p style="color: var(--text-secondary); font-size: 0.9rem; margin-top: 0.25rem;">Annotation, population filtering, and target lookup results</p>
        </div>
        <span class="pipeline-tag">Bioinformatics MVP</span>
    </header>

    <div class="metrics-grid">
        <div class="metric-card">
            <span class="metric-label">TOTAL VARIANTS</span>
            <span class="metric-value">{total_variants}</span>
            <span class="metric-desc">Unique variants loaded from VCF</span>
        </div>
        <div class="metric-card" style="border-color: rgba(16, 185, 129, 0.3);">
            <span class="metric-label" style="color: #34d399;">RARE VARIANTS (PASS)</span>
            <span class="metric-value" style="color: #34d399;">{pass_variants}</span>
            <span class="metric-desc">Allele frequency &le; 1.00% or novel</span>
        </div>
        <div class="metric-card" style="border-color: rgba(139, 92, 246, 0.3);">
            <span class="metric-label" style="color: #a78bfa;">DRUGGABLE TARGETS</span>
            <span class="metric-value" style="color: #a78bfa;">{druggable_variants}</span>
            <span class="metric-desc">Passing genes with known drug interactions</span>
        </div>
    </div>

    <div class="controls">
        <input type="text" id="searchInput" class="search-bar" placeholder="Search by variant, gene, or drug...">
        <button class="filter-btn active" onclick="filterTable('all', this)">All Results</button>
        <button class="filter-btn" onclick="filterTable('PASS', this)">Rare (PASS)</button>
        <button class="filter-btn" onclick="filterTable('FILTERED', this)">Common (FILTERED)</button>
        <button class="filter-btn" onclick="filterTable('Druggable', this)">Druggable Only</button>
    </div>

    <div class="table-container">
        <table>
            <thead>
                <tr>
                    <th>Variant ID</th>
                    <th>Gene</th>
                    <th>VEP Consequence</th>
                    <th>gnomAD Frequency</th>
                    <th>Filter Status</th>
                    <th>Druggable</th>
                    <th>Known Drugs</th>
                </tr>
            </thead>
            <tbody id="tableBody">
                <!-- Rows will be injected by JavaScript -->
            </tbody>
        </table>
    </div>

    <script>
        const data = {data_json};
        
        function populateTable(filteredData) {{
            const tbody = document.getElementById('tableBody');
            tbody.innerHTML = '';
            
            if (filteredData.length === 0) {{
                tbody.innerHTML = `<tr><td colspan="7" style="text-align: center; color: var(--text-secondary); padding: 3rem;">No results found.</td></tr>`;
                return;
            }}
            
            filteredData.forEach(row => {{
                const tr = document.createElement('tr');
                
                // Format Frequency
                let freqStr = row['gnomAD Frequency'];
                if (freqStr !== 'not in gnomAD') {{
                    const val = parseFloat(freqStr);
                    if (!isNaN(val)) {{
                        if (val === 0) {{
                            freqStr = '0.00%';
                        }} else if (val < 0.0001) {{
                            freqStr = val.toExponential(4);
                        }} else {{
                            freqStr = (val * 100).toFixed(2) + '%';
                        }}
                    }}
                }}
                
                // Badges
                const statusClass = row['Filter Status'] === 'PASS' ? 'pass' : 'filtered';
                const druggableClass = row['Druggable'] === 'Yes' ? 'yes' : 'no';
                
                tr.innerHTML = `
                    <td class="variant-id">${{row['Variant ID']}}</td>
                    <td class="gene-sym">${{row['Gene']}}</td>
                    <td class="consequence-tag">${{row['VEP Consequence']}}</td>
                    <td>${{freqStr}}</td>
                    <td><span class="status-badge ${{statusClass}}">${{row['Filter Status']}}</span></td>
                    <td><span class="druggable-badge ${{druggableClass}}">${{row['Druggable']}}</span></td>
                    <td class="drug-list">${{row['Known Drugs']}}</td>
                `;
                tbody.appendChild(tr);
            }});
        }}
        
        let currentFilter = 'all';
        
        function filterTable(filter, element) {{
            // Toggle active button styling
            const buttons = document.querySelectorAll('.filter-btn');
            buttons.forEach(btn => btn.classList.remove('active'));
            element.classList.add('active');
            
            currentFilter = filter;
            applyFilters();
        }}
        
        function applyFilters() {{
            const query = document.getElementById('searchInput').value.toLowerCase();
            let filtered = data;
            
            // Apply category filter
            if (currentFilter === 'PASS') {{
                filtered = filtered.filter(r => r['Filter Status'] === 'PASS');
            }} else if (currentFilter === 'FILTERED') {{
                filtered = filtered.filter(r => r['Filter Status'] === 'FILTERED');
            }} else if (currentFilter === 'Druggable') {{
                filtered = filtered.filter(r => r['Druggable'] === 'Yes');
            }}
            
            // Apply search query
            if (query) {{
                filtered = filtered.filter(r => 
                    r['Variant ID'].toLowerCase().includes(query) ||
                    r['Gene'].toLowerCase().includes(query) ||
                    r['VEP Consequence'].toLowerCase().includes(query) ||
                    r['Known Drugs'].toLowerCase().includes(query)
                );
            }}
            
            populateTable(filtered);
        }}
        
        document.getElementById('searchInput').addEventListener('input', applyFilters);
        
        // Initial load
        populateTable(data);
    </script>
</body>
</html>
"""
    with open(html_path, 'w') as f:
        f.write(html_content)
    print(f"Successfully generated HTML report at: {html_path}")

if __name__ == "__main__":
    generate_report()
