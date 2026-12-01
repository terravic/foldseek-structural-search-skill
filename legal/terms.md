# Terms of Service

> **DRAFT — REQUIRES LEGAL REVIEW**
> This document is a template prepared for maintainer review and does not constitute legal advice. Replace all bracketed placeholders and obtain review from qualified legal counsel prior to publication or hosted deployment.

- **Provider:** `[ORGANIZATION_NAME]`
- **Contact:** `[CONTACT_EMAIL]`
- **Governing Jurisdiction:** `[GOVERNING_JURISDICTION]`
- **Effective Date:** `[EFFECTIVE_DATE]`

---

## 1. Acceptance and Licensing

Source code in this repository is licensed under the Apache License, Version 2.0 (`LICENSE`). By using the `foldseek-structural-search` scripts, agent skill, or generated HTML5 dashboard (`dashboard.html`), you agree to comply with both the Apache License 2.0 and these Terms of Service (`[SERVICE_URL]`).

## 2. Scientific Research Use Only

This software is provided solely for computational structural biology and bioinformatics research. Alignment metrics (`Prob`, `E-value`, `Q-Cov`, sequence identity) and automated functional annotation clusters are computational hypotheses and must be experimentally verified before clinical, diagnostic, or therapeutic use.

## 3. Third-Party Services and Attribution

Live structural homology searches and optional remote target coordinate overlays interact with independent external services:

- **Foldseek Web Server:** `https://search.foldseek.com/search` and `https://github.com/steineggerlab/foldseek`
- **RCSB PDB:** `https://www.rcsb.org/` (wwPDB, CC0 1.0)
- **AlphaFold Protein Structure Database:** `https://alphafold.ebi.ac.uk/` (CC-BY 4.0)

Users are solely responsible for complying with upstream terms of service, rate limits, data licenses, and academic citation obligations (van Kempen et al., *Nature Biotechnology*, 2023, `https://doi.org/10.1038/s41587-023-01773-0`).

## 4. Prohibited Conduct and Data Governance

Users must not:

1. Submit confidential, proprietary, export-controlled, or patient-identifiable data (PHI/PII) to public third-party APIs without institutional authorization.
2. Circumvent rate limits (`qps=1`) or automate abusive traffic against `https://search.foldseek.com`, `https://files.rcsb.org`, or `https://alphafold.ebi.ac.uk`.
3. Misrepresent automated homology classifications as clinical or regulatory validations.

## 5. Disclaimer of Warranties and Limitation of Liability

Consistent with Sections 7 and 8 of the Apache License 2.0, the software is provided "AS IS", without warranties or conditions of any kind, either express or implied. To the maximum extent permitted under `[GOVERNING_JURISDICTION]` law, `[ORGANIZATION_NAME]` shall not be liable for indirect, incidental, special, consequential, or scientific damages arising from use of the software or third-party API downtime.

## 6. Contact

Questions regarding these Terms should be directed to `[CONTACT_EMAIL]`.
