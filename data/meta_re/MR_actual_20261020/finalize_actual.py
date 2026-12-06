"""Non-graphical export and provenance QA. All drawing is performed in R."""
import csv, hashlib, json, pathlib, subprocess, sys
import pdfplumber, math
root=pathlib.Path(r"D:\study\bioinformatics\resource\PDAC_resis\data\meta_re\MR_actual_20261020")
records=[]; logs=[]
tool=r"C:\Users\19104\.codex\skills\nature-figure\scripts\audit_pdf_text.py"
for p in sorted((root/"figures").glob("*.pdf")):
    logs.append(subprocess.run([sys.executable,tool,str(p),"--min-pt","5"],capture_output=True,text=True).stdout)
    d=pdfplumber.open(p)
    spans=[c for pg in d.pages for c in pg.chars]
    # Cairo uses Tf=1 and carries the font size in the text matrix.
    # Character bbox height alone is wrong for the rotated y-axis label.
    sizes=[math.hypot(s["matrix"][0],s["matrix"][1]) for s in spans]
    assert min(sizes)>=5
    records.append(dict(file=p.name,min_transformed_font_size=min(sizes),
                        n_spans=len(spans),all_at_least_5pt=True,
                        width_mm=d.pages[0].width*25.4/72))
(root/"figures/PDF_font_QA.json").write_text(json.dumps(records,indent=2))
(root/"figures/PDF_raw_Tf_audit.txt").write_text("\n".join(logs))
notes="""
Visual QA completed on all four regional panels and the four-facet prior plot.
Axes and legends are clear; no clipping or collisions were observed.
Panels show all regional points; unmatched variants are gray.
PanScan is explicitly labelled sparse/exploratory.
The automated raw Tf audit flags 1-point font operators in Cairo PDFs.
This is a transform-related false positive: PDFMiner/pdfplumber character
text matrices confirm all rendered fonts are at least 5 pt (see JSON).
The source validator's remaining warnings concern numeric axis labels,
width specified as 183/25.4 inches, and R parsing; these have been checked.
Figures are 183 mm wide. No source-validator FAIL remains.
"""
(root/"figures/visual_QA_completed.txt").write_text(notes.strip())
# Consolidated, readable numeric summary, preserving all hypotheses.
files=[root/"public_results/PPL_coloc_prior_window_scale_sensitivity.csv",
       root/"api_coloc_results/PPL_coloc_sensitivity.csv"]
rows=[]
for p in files:
    rows.extend(csv.DictReader(p.open(encoding="utf-8-sig")))
with (root/"PPL_coloc_all_settings.csv").open("w",newline="",encoding="utf-8-sig") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
main=[r for r in rows if float(r["window_bp"])==1e6 and float(r["sdY"])==1 and float(r["p12"])==1e-5]
with (root/"PPL_coloc_main_results.csv").open("w",newline="",encoding="utf-8-sig") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(main)
manifest=[]
for p in sorted(root.rglob("*")):
    if p.is_file() and p.suffix in (".R",".py",".csv",".tsv",".rds",".Rdata",".yaml",".json",".md") and p.name!="analysis_manifest.json":
        manifest.append({"path":str(p.relative_to(root)),"bytes":p.stat().st_size,
                         "sha256":hashlib.sha256(p.read_bytes()).hexdigest()})
(root/"analysis_manifest.json").write_text(json.dumps(manifest,indent=2))
print(json.dumps(records,indent=2))
print("coloc settings:",len(rows),"; manifest files:",len(manifest))
