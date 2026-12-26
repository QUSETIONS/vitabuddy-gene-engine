# Trait Evidence Demo

This demo packages the existing trait evidence JSON outputs and per-trait knowledge-base bundles into a self-contained HTML page and a lightweight local server.

## Build the demo

```powershell
python .\wgs_phase1_pipeline\build_evidence_demo.py
```

This writes:

- `D:\project\wgs_phase1\outputs\demo\trait_evidence_demo_data.json`
- `D:\project\wgs_phase1\outputs\demo\trait_evidence_demo.html`

## Run the demo

```powershell
python .\wgs_phase1_pipeline\run_evidence_demo.py --open-browser
```

Default URL:

- `http://127.0.0.1:8765/trait_evidence_demo.html`

## What the demo shows

- Why a trait is currently labeled as elevated or moderate genetic evidence
- Which sample variants support that label
- Exact variant coordinates: `gene / rsid / chrom / pos / ref / alt`
- Which knowledge-base records were matched from `OMIM / OMIM MIM2GENE / OMIM TITLES / GWAS / HPO / CTD`
- What the boundary of the claim is, including evidence that does not independently raise the risk label

## Important boundary

The demo only renders fields that already exist in the generated evidence packets. It does not invent extra natural-language conclusions outside the stored source-backed evidence fields.
