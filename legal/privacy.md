# Privacy Policy

> **DRAFT — REQUIRES LEGAL REVIEW**
> This document is a template prepared for maintainer review and does not constitute legal advice. Replace all bracketed placeholders and obtain review from qualified legal counsel prior to publication or hosted deployment.

- **Controller / Operator:** `[ORGANIZATION_NAME]`
- **Registered Address:** `[REGISTERED_ADDRESS]`
- **Privacy Contact:** `[CONTACT_EMAIL]`
- **Data Protection Officer (if applicable):** `[DPO_EMAIL]`
- **Effective Date:** `[EFFECTIVE_DATE]`

---

## 1. Scope and System Architecture

This policy describes how `[ORGANIZATION_NAME]` handles data in connection with the `foldseek-structural-search` command-line pipeline, agent skill, and standalone HTML5 dashboard (`dashboard.html`).

By default, opening `dashboard.html` or running offline (`--mock`) workflows operates entirely on the user's local device with zero automatic third-party network connections, zero analytics trackers, and zero remote web fonts.

## 2. Categories of Data Processed

| Data Category | Source | Purpose | Storage / Retention |
|---|---|---|---|
| **3D Protein Coordinate Files (`.pdb`, `.cif`, `.mmcif`)** | Supplied explicitly by the user via CLI or local file loader | Structural homology search and local 3D visualization | Stored only in user-specified local workspace paths or browser memory; never persisted by `[ORGANIZATION_NAME]` unless separately hosted (`[RETENTION_POLICY]`). |
| **Client IP Address & HTTP Request Metadata** | Generated automatically by network transport | Transmitting user-initiated HTTPS API requests to external structural biology servers | Processed transiently by the selected third-party structural server listed in Section 3. |
| **Interface Theme Preference (`foldseek_dashboard_theme`)** | User selection in `dashboard.html` | Persisting Light, Dark, or System UI appearance | Stored locally in browser `localStorage` until cleared by the user. |

This software is not designed to store, process, or transmit Protected Health Information (PHI) or patient-identifiable clinical records. Users must not upload confidential, patient-derived, or unpublished structures to public external servers without authorization.

## 3. Third-Party Processors and External Services

No data is transmitted to third parties during initial page load or offline (`--mock`) execution. Outbound HTTPS transfers occur strictly when explicitly initiated by the user:

1. **Foldseek Public Web Server (`https://search.foldseek.com`)**
   - **Operator:** Steinegger Lab (Seoul National University / collaborators)
   - **Trigger:** Live CLI search (`scripts/search.py`, `scripts/run_pipeline.py`) or user-confirmed `Search Foldseek` action in `dashboard.html`.
   - **Data Transmitted:** Uploaded 3D coordinate file, requested target database identifiers, and client IP address.
   - **Upstream Terms:** `https://search.foldseek.com/search` and `https://github.com/steineggerlab/foldseek`
2. **RCSB Protein Data Bank (`https://files.rcsb.org`)**
   - **Operator:** Research Collaboratory for Structural Bioinformatics (wwPDB)
   - **Trigger:** User-confirmed `Overlay Target CIF` action for a PDB target hit in `dashboard.html` (when a local WebGL engine is active).
   - **Data Transmitted:** Requested PDB entry identifier and client IP address.
3. **AlphaFold Protein Structure Database (`https://alphafold.ebi.ac.uk`)**
   - **Operator:** EMBL-EBI / Google DeepMind
   - **Trigger:** User-confirmed `Overlay Target CIF` action for an AlphaFold DB target hit in `dashboard.html` (when a local WebGL engine is active).
   - **Data Transmitted:** Requested UniProt/AlphaFold model identifier and client IP address.

## 4. Cross-Border Data Transfers

`[CROSS_BORDER_TRANSFER_MECHANISM_PLACEHOLDER]`

When live searches or target overlays are executed by users located in the European Economic Area (EEA), the United Kingdom, or Switzerland, HTTPS requests to third-party academic servers listed in Section 3 may cross jurisdictional boundaries. Prior to deploying this software in a hosted service serving EEA users, `[ORGANIZATION_NAME]` must verify applicable legal transfer safeguards (adequacy decision, Standard Contractual Clauses, or self-hosted European regional endpoints).

## 5. Data Subject Rights (Access, Erasure, Portability)

Because the standard distribution executes locally without server-side user accounts or databases, users retain direct control to inspect, export (`.json`, `.md`, `.csv`), or delete all local output files and browser `localStorage` entries at any time.

If `[ORGANIZATION_NAME]` operates a hosted instance storing user records, individuals may exercise rights of access, rectification, erasure, restriction, objection, and data portability by contacting `[CONTACT_EMAIL]` or `[DPO_EMAIL]`. Requests must be fulfilled within `[SLA_RESPONSE_DAYS]` days (30 days under GDPR).

## 6. Changes to This Policy

`[ORGANIZATION_NAME]` may revise this policy to reflect architectural or regulatory updates. Material revisions will update the Effective Date above.
