import base64
import csv
import io
import os
from flask import Flask, jsonify, request, send_file
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, Lipinski, rdMolDescriptors, Draw
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 2 * 1024 * 1024

EXAMPLES = {
    "Ethanol": "CCO",
    "Benzene": "c1ccccc1",
    "Phenol": "Oc1ccccc1",
    "Acetic Acid": "CC(=O)O",
    "Aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "Caffeine": "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
}

def parse_molecule(smiles):
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("Please enter a SMILES string.")
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        raise ValueError("Invalid SMILES notation. Please check the structure.")
    return mol

def bond_information(mol):
    kekule = Chem.Mol(mol)
    try:
        Chem.Kekulize(kekule, clearAromaticFlags=True)
    except Exception:
        pass
    pi = 0
    for bond in kekule.GetBonds():
        bt = bond.GetBondType()
        if bt == Chem.BondType.DOUBLE:
            pi += 1
        elif bt == Chem.BondType.TRIPLE:
            pi += 2
        elif bt == Chem.BondType.QUADRUPLE:
            pi += 3
        elif bond.GetIsAromatic():
            pi += 0.5
    with_h = Chem.AddHs(Chem.Mol(mol))
    sigma = with_h.GetNumBonds()
    return {
        "Heavy Atom Bonds": mol.GetNumBonds(),
        "Sigma (σ) Bonds": sigma,
        "Pi (π) Bonds": pi,
        "Total Bonds (σ + π)": sigma + pi,
        "Total Atoms Including H": with_h.GetNumAtoms()
    }

def calculate_properties(mol):
    bonds = bond_information(mol)
    return {
        "Molecular Formula": rdMolDescriptors.CalcMolFormula(mol),
        "Molecular Weight": round(Descriptors.MolWt(mol), 3),
        "Exact Molecular Weight": round(Descriptors.ExactMolWt(mol), 4),
        "LogP": round(Crippen.MolLogP(mol), 3),
        "TPSA": round(rdMolDescriptors.CalcTPSA(mol), 3),
        "Hydrogen Bond Donors": Lipinski.NumHDonors(mol),
        "Hydrogen Bond Acceptors": Lipinski.NumHAcceptors(mol),
        "Rotatable Bonds": Lipinski.NumRotatableBonds(mol),
        "Ring Count": Lipinski.RingCount(mol),
        "Aromatic Rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "Aliphatic Rings": rdMolDescriptors.CalcNumAliphaticRings(mol),
        "Number of Atoms": mol.GetNumAtoms(),
        "Heavy Atoms": mol.GetNumHeavyAtoms(),
        **bonds,
        "Fraction Csp3": round(rdMolDescriptors.CalcFractionCSP3(mol), 3),
        "Molar Refractivity": round(Crippen.MolMR(mol), 3)
    }

def molecule_image(mol):
    image = Draw.MolToImage(mol, size=(800, 560))
    buffer = io.BytesIO()
    image.save(buffer, format="PNG")
    return "data:image/png;base64," + base64.b64encode(buffer.getvalue()).decode("ascii")

def generate_3d(mol):
    mol3d = Chem.AddHs(Chem.Mol(mol))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    status = AllChem.EmbedMolecule(mol3d, params)
    if status != 0:
        raise ValueError("RDKit could not generate a 3D conformation for this molecule.")
    try:
        if AllChem.MMFFHasAllMoleculeParams(mol3d):
            AllChem.MMFFOptimizeMolecule(mol3d, maxIters=300)
        else:
            AllChem.UFFOptimizeMolecule(mol3d, maxIters=300)
    except Exception:
        pass
    return Chem.MolToMolBlock(mol3d)

def safe_error(exc):
    return jsonify({"error": str(exc)}), 400

@app.get("/api/health")
def health():
    return jsonify({"status": "ok", "service": "Cheminformatics Virtual Laboratory"})

@app.get("/api/examples")
def examples():
    return jsonify(EXAMPLES)

@app.post("/api/analyze")
def analyze():
    try:
        data = request.get_json(force=True) or {}
        smiles = data.get("smiles", "")
        mol = parse_molecule(smiles)
        props = calculate_properties(mol)
        return jsonify({
            "input_smiles": smiles.strip(),
            "canonical_smiles": Chem.MolToSmiles(mol),
            "properties": props,
            "structure_2d": molecule_image(mol)
        })
    except Exception as exc:
        return safe_error(exc)

@app.post("/api/3d")
def structure_3d():
    try:
        data = request.get_json(force=True) or {}
        mol = parse_molecule(data.get("smiles", ""))
        return jsonify({"mol_block": generate_3d(mol)})
    except Exception as exc:
        return safe_error(exc)

@app.post("/api/compare")
def compare():
    try:
        data = request.get_json(force=True) or {}
        raw = data.get("molecules", "")
        rows, errors = [], []
        for line_no, line in enumerate(raw.splitlines(), start=1):
            if not line.strip():
                continue
            if "," not in line:
                errors.append(f"Line {line_no}: expected Molecule Name, SMILES")
                continue
            name, smiles = line.split(",", 1)
            try:
                mol = parse_molecule(smiles)
                p = calculate_properties(mol)
                rows.append({
                    "Molecule": name.strip() or f"Molecule {line_no}",
                    "SMILES": smiles.strip(),
                    "MW": p["Molecular Weight"],
                    "LogP": p["LogP"],
                    "TPSA": p["TPSA"],
                    "HBD": p["Hydrogen Bond Donors"],
                    "HBA": p["Hydrogen Bond Acceptors"],
                    "Rotatable Bonds": p["Rotatable Bonds"],
                    "Ring Count": p["Ring Count"]
                })
            except Exception as exc:
                errors.append(f"Line {line_no}: {exc}")
        return jsonify({"rows": rows, "errors": errors})
    except Exception as exc:
        return safe_error(exc)

def pdf_report(smiles, mol, props, student_name="", registration_number="", personalized=False):
    buffer = io.BytesIO()
    doc = SimpleDocTemplate(buffer, pagesize=A4, rightMargin=38, leftMargin=38,
                            topMargin=40, bottomMargin=40)
    styles = getSampleStyleSheet()
    title = ParagraphStyle("ReportTitle", parent=styles["Title"], fontSize=18,
                           leading=23, alignment=TA_CENTER, textColor=colors.HexColor("#17365D"))
    heading = ParagraphStyle("ReportHeading", parent=styles["Heading2"],
                             textColor=colors.HexColor("#17365D"), spaceBefore=10)
    body = ParagraphStyle("ReportBody", parent=styles["BodyText"], fontSize=9,
                          leading=13, alignment=TA_JUSTIFY)
    story = [
        Paragraph("CHEMINFORMATICS VIRTUAL LABORATORY", title),
        Spacer(1, 0.18 * inch),
        Paragraph("FINAL STUDENT MOLECULAR ANALYSIS REPORT" if personalized
                  else "MOLECULAR PROPERTIES REPORT", heading)
    ]
    basic = [["Student Name", student_name or "Not provided"],
             ["Registration Number", registration_number or "Not provided"],
             ["Input SMILES", smiles],
             ["Canonical SMILES", Chem.MolToSmiles(mol)],
             ["Molecular Formula", props["Molecular Formula"]]]
    table = Table(basic, colWidths=[1.8*inch, 4.8*inch])
    table.setStyle(TableStyle([
        ("GRID", (0,0), (-1,-1), .4, colors.grey),
        ("BACKGROUND", (0,0), (0,-1), colors.HexColor("#EAF0F8")),
        ("VALIGN", (0,0), (-1,-1), "TOP"), ("PADDING", (0,0), (-1,-1), 6)
    ]))
    story += [table, Spacer(1, .18*inch), Paragraph("2D Molecular Structure", heading)]
    img = Draw.MolToImage(mol, size=(900, 620))
    img_buffer = io.BytesIO()
    img.save(img_buffer, format="PNG")
    img_buffer.seek(0)
    story += [Image(img_buffer, width=5.8*inch, height=4.0*inch),
              Paragraph("Molecular connectivity generated from the submitted SMILES notation.", body),
              Spacer(1, .12*inch), Paragraph("Molecular Properties", heading)]
    prop_rows = [["Property", "Value"]] + [[str(k), str(v)] for k, v in props.items()]
    prop_table = Table(prop_rows, colWidths=[3.2*inch, 3.2*inch], repeatRows=1)
    prop_table.setStyle(TableStyle([
        ("BACKGROUND", (0,0), (-1,0), colors.HexColor("#2F5597")),
        ("TEXTCOLOR", (0,0), (-1,0), colors.white),
        ("GRID", (0,0), (-1,-1), .35, colors.grey),
        ("VALIGN", (0,0), (-1,-1), "TOP"), ("PADDING", (0,0), (-1,-1), 5)
    ]))
    story += [prop_table, Spacer(1, .15*inch),
              Paragraph("Interpretation", heading),
              Paragraph("The descriptors in this report were calculated from the submitted molecular structure using RDKit. They support molecular comparison and cheminformatics learning; they should not be treated as experimental measurements.", body)]
    doc.build(story)
    buffer.seek(0)
    return buffer

@app.post("/api/report")
def report():
    try:
        data = request.get_json(force=True) or {}
        smiles = data.get("smiles", "")
        mol = parse_molecule(smiles)
        props = calculate_properties(mol)
        personalized = bool(data.get("personalized"))
        pdf = pdf_report(smiles.strip(), mol, props,
                         data.get("student_name", ""),
                         data.get("registration_number", ""),
                         personalized)
        filename = "Cheminformatics_Final_Molecular_Report.pdf" if personalized else "Molecular_Properties_Report.pdf"
        return send_file(pdf, mimetype="application/pdf", as_attachment=True, download_name=filename)
    except Exception as exc:
        return safe_error(exc)

# Vercel imports this WSGI application from api/index.py.
application = app
