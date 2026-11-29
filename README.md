# Cheminformatics Virtual Laboratory — Vercel version

## Project structure

- `api/index.py` — Flask API, RDKit calculations, 2D image generation and PDF reports
- `public/index.html` — responsive HTML/CSS/JavaScript user interface
- `requirements.txt` — Python dependencies
- `vercel.json` — Vercel routing and build configuration

## Deploy

1. Upload this project to a GitHub repository.
2. Import the repository in Vercel.
3. Keep the project root as the repository root.
4. Deploy. Vercel installs the Python packages from `requirements.txt`.
5. Open the deployed URL and test `/api/health`.

## Important deployment notes

- This is a conversion from Streamlit to a Flask API plus a static browser frontend. Do not run `streamlit run` on Vercel.
- RDKit is a native/binary dependency. Verify that the selected Vercel Python runtime and deployment size limits can accommodate the RDKit wheel and its dependencies. If the build fails due to binary package size or compatibility, deploy the RDKit API on a container-capable host (for example, Render or Railway) and keep the frontend on Vercel; set the frontend API base URL to that backend.
- The 3D viewer uses 3Dmol.js from its public CDN, so the browser needs internet access.
- The API is stateless. Student name/registration number are kept in the browser and are not stored in a database.
- This starter preserves the key features from the supplied Streamlit application. The PDF report includes the 2D structure and calculated descriptor table; the interactive 3D structure is displayed in the browser, not embedded in the PDF.
- The original Streamlit-only controls/session state have been replaced with browser controls and API requests.
\n\nThe student-facing interface is exam-oriented and does not include a theory page. Students are instructed to enter valid SMILES for drug molecules, biomolecules, flavonoids, natural products, or other supported molecules.\n